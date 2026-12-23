"""12-23 V 꼬리 강도 손 계산. python tools/vtail_strength.py [결과 json]
하중 = tail_socket.py 와 같은 가정 (100 km/h, 법선력 계수 1.2 가 판 전체에, 판 넓이 중심). 경우: 피치 (두 판 같은 쪽 = 위아래 힘), 요 (옆미끄럼 = 옆 힘 + 꼬리관 비틀림), 피치 + 3.8 g (꼬리 무게).
① 몸통 3·4 (꼬리관 자리, 꼬리관은 예전처럼 접착): tail_socket 의 단면법 그대로 + 비틀림 (얇은 벽 Bredt, 관이 하나도 안 나눠 받는다고 본 나쁜 쪽).
② 판 ↔ 블록 이음 (떼는 곳): 카본관 Ø10/8 굽힘, 블록 구멍 누름, 맞춤 봉, 나사. ③ 꼬리관 ↔ 블록 접착.
강도 (가정, 시험편 아님): PLA 층 사이 20 / 층 안 50 MPa, 허용 = / 2.5. 카본관 200 MPa (감은 관, 가정). 에폭시 접착 전단 5 MPa (가정, 표면 처리 잘 했을 때보다 낮게)."""
import sys, json, math, pathlib, numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import tail_socket as TS, make_v3 as M, v3_params, vtail as VT
from shapely.ops import unary_union
def loads(m_tail=0.33, x_tail=870.):
    V = VT.VT; q = TS.Q; Sp = V['c']*V['bv']/1e6; F = q*Sp; xq = V['TE']-.75*V['c']; arm = V['bv']/2      # 판 하나 법선력 (꼭짓점에서 판 길이 반)
    c, s = VT.CG_, VT.SG_; g38 = m_tail*9.81*3.8
    return {'피치': dict(FH=2*F*c, FV=0., T=0., x=xq), '요': dict(FH=0., FV=2*F*s, T=2*F*arm/1e3, x=xq), '피치+3.8g': dict(FH=2*F*c+g38, FV=0., T=0., x=(2*F*c*xq+g38*x_tail)/(2*F*c+g38)), 'F판N': F}
def socket(L):
    p = v3_params.read(); mr = p['L']; x0 = mr-p['tbIn']; FP, COL, _, _ = M.fuselage(p, M.SRC); out = {}
    for k, l in L.items():
        if not isinstance(l, dict): continue
        FH, FV, T, xq = l['FH'], l['FV'], l['T'], l['x']; o = dict(위아래힘N=FH, 옆힘N=FV, 비틀림Nm=T, 몸통끝_굽힘Nm=math.hypot(FH, FV)*(xq-mr)/1e3, 관앞끝_굽힘Nm=math.hypot(FH, FV)*(xq-x0)/1e3)
        M0 = o['몸통끝_굽힘Nm']; F0 = math.hypot(FH, FV); Ls = mr-M.X_SOLID; qq = 4*F0/Ls+6*M0*1e3/Ls**2; o.update(관누름MPa=qq/22, 입술고리당김MPa=qq/2/1.0, 입술고리당김_벽3줄MPa=qq/2/1.5)      # 고리 = 벽 2줄 x 0.5 / 3줄 1.5 mm (몸통 4 = 3줄)
        o = {a: round(b, 2) for a, b in o.items()}; o['단면'] = []
        for x in [284, 295, 310, 330, 360, 400, 440, 455, 463, 467, 480, 500, 520, 540, 549, 555, 570, 590, 610, 625]:
            g = TS.sec(FP[1] if x < M.BCUT[2] else FP[2] if x < M.BCUT[3] else FP[3], x); W = lambda w: unary_union([P.difference(P.buffer(-w)) for P in getattr(g, 'geoms', [g]) if P.area > 2])
            a, b = FH*(xq-x), FV*(xq-x); xr, xf = (mr+M.X_SOLID)/2, x0+3; tb = lambda F_, xq_: 0 if x < xf else F_*(xq_-xr)*(x-xf)/(xr-xf) if x < xr else .9*F_*(xq_-x); a2, b2 = a-tb(FH, xq), b-tb(FV, xq)
            big = max(getattr(g, 'geoms', [g]), key=lambda P: P.area); from shapely.geometry import Polygon as _Pg; Am = lambda t: _Pg(big.exterior).buffer(-t/2).area     # 바깥 껍질 가운데 선이 둘러싼 넓이
            tau = lambda t: T*1e3/(2*Am(t)*t) if T else 0.      # 관이 비틀림을 하나도 안 받는다고 본 껍질 전단 (Bredt)
            o['단면'].append([x, round(TS.stress(W(.5), a, b, g), 1), round(TS.stress(W(1.), a2, b2, g), 1), round(tau(1.), 2), round(TS.stress(W(1.5), a2, b2, g), 1)])
        o['최대'] = dict(벽2줄_층사이당김MPa=max(r[2] for r in o['단면']), 벽3줄_층사이당김MPa=max(r[4] for r in o['단면']), 관없이_벽1줄MPa=max(r[1] for r in o['단면']), 비틀림전단_벽2줄_관없이MPa=max(r[3] for r in o['단면']))
        out[k] = o
    return out
def joint(L, m_panel=0.11):
    V = VT.VT; F = L['F판N']; sJ = V['sJ']; Sx = V['c']*(V['bv']-sJ)/1e6; Fx = TS.Q*Sx; arm = (V['bv']-sJ)/2      # 뗀 판 (이음 면 밖) 의 힘과 팔
    g = m_panel*9.81*3.8; Mj = (Fx*arm+g*arm)/1e3      # 이음 면 굽힘 (공기 + 3.8 g 판 무게, 같은 쪽)
    D, d = V['rod'][0], V['rod'][1]; Z = math.pi*(D**4-d**4)/(32*D); s_rod = Mj*1e3/Z
    Le = sJ-V['rod'][4]; qmax = 6*Mj*1e3/Le**2+4*(Fx+g)/Le; p_b = qmax/D      # 블록 구멍 누름 (관이 구멍 속에서 짧은 보, 끝 집중)
    Cmd = 0.6*0.44*math.radians(20)/math.radians(20); Mt = TS.Q/1.2*Sx*V['c']/1e3*Cmd*math.radians(20)*0+TS.Q/1.2*Sx*V['c']/1e3*0.26      # 러더베이터 20도 때 단면 키놀이 모멘트 (Cm 0.26 가정) → 맞춤 봉이 받음
    xpin = VT.xR(1)-(VT.XL+V['pin'][2]); Fpin = Mt*1e3/xpin; tau_pin = Fpin/(math.pi*V['pin'][0]**2/4); p_pin = Fpin/(V['pin'][0]*(V['pin'][4]-1))
    Fs = g*VT.SG_; scr = 250.      # 판 길이 방향 (빠지는 쪽) 힘 = 3.8 g x 판 무게 x sin, 나사 인서트 뽑힘 250 N (가정, PLA 인서트 흔한 값보다 낮게)
    Rv = TS.Q/1.2*0.3*V['c']*(V['bv']-sJ-V['hgap'])/1e6; Hm = Rv*0.3*V['c']/1e3*0.2*100/9.81      # 힌지 모멘트 (Ch 0.2 가정) kgf·cm
    return {'뗀판_공기힘N': round(Fx, 1), '이음면_굽힘Nm': round(Mj, 2), '카본관_굽힘MPa': round(s_rod, 1), '카본관_안전율': round(200/s_rod, 2), '블록구멍_누름MPa': round(p_b, 2), '블록구멍_안전율(층 안 50/2.5=20)': round(20/p_b, 1),
            '맞춤봉_힘N': round(Fpin, 1), '맞춤봉_전단MPa': round(tau_pin, 2), '맞춤봉_PLA누름MPa': round(p_pin, 2), '판길이방향힘N_3.8g': round(Fs, 2), '나사_안전율': round(scr/max(Fs, .1), 1),
            '러더베이터_힌지모멘트_kgfcm_100kmh_20도': round(Hm, 2), '가정': f'판 무게 {m_panel*1000:.0f} g, Cm 0.26 · Ch 0.2 (러더베이터 30 %, 20도), 인서트 뽑힘 250 N'}
def open_box(L):
    """뒤 뚜껑 자리 (x 201~379, 윗면이 열린 U 단면) 의 비틀림: 닫힌 단면 (x 380~) 에서 클램프 핀 (x 308.9) 까지를 옆벽 2장이 위아래 반대 힘으로 받는다고 봄 (옆벽 = 깊은 보, 손 계산, 추정)."""
    T = max(l['T'] for l in L.values() if isinstance(l, dict)); b, h, Lw = 98.0, 62.0, 379.3-308.9; V = T*1e3/b; Mw = V*Lw/2
    return {'비틀림Nm': round(T, 2), '옆벽_힘N': round(V, 1), '옆벽_굽힘Nm': round(Mw/1e3, 2), **{f'벽{n}줄_층사이당김MPa': round(6*Mw/(.5*n*h*h), 1) for n in (1, 2, 3)}, '예전_ㅗ꼬리_3.37Nm_벽2줄MPa': round(6*(3.37e3/b*Lw/2)/(1.0*h*h), 1)}
def bond(L):
    V = VT.VT; T = max(l['T'] for l in L.values() if isinstance(l, dict)); Lb = V['x1T']-V['xB0']; tau = T*1e3/(2*math.pi*11**2*Lb)
    Mb = max(math.hypot(l['FH'], l['FV'])*(l['x']-V['xB0']) for l in L.values() if isinstance(l, dict))/1e3; p = 6*Mb*1e3/Lb**2/22
    return {'꼬리관_블록_접착길이mm': Lb, '비틀림_전단MPa': round(tau, 3), '굽힘_관누름MPa': round(p, 2), '안전율_전단(5 MPa)': round(5/tau, 1)}
if __name__ == '__main__':
    mt = float(sys.argv[2]) if len(sys.argv) > 2 else .33; mp = float(sys.argv[3]) if len(sys.argv) > 3 else .11; xt = float(sys.argv[4]) if len(sys.argv) > 4 else 870.      # 12-23 다시: 슬라이스 무게 (cg_2m items) 로
    L = loads(mt, xt); S = socket(L); J = joint(L, mp); B = bond(L); OB = open_box(L)
    old = json.loads((VT.ROOT/'results_2m/tail_socket_2m.json').read_text(encoding='utf8'))
    out = dict(만든때='2026-12-23', 가정=__doc__, 꼬리무게kg=mt, 판무게kg=mp, 꼬리무게중심x=xt, 하중=L, 몸통=S, 이음=J, 꼬리관접착=B, 뒤뚜껑자리_비틀림=OB, **{'예전_ㅗ꼬리': dict(벽2줄_최대=max(r[4] for r in old['새']['단면']), 비틀림Nm=old['새']['비틀림Nm'], 관앞끝_위아래Nm=old['새']['관앞끝_위아래Nm'])})
    for k, v in S.items(): print(k, {a: b for a, b in v.items() if a != '단면'}); print('   x, 관없이 벽1줄, 벽2줄, 비틀림 전단 (껍질이 다), 벽3줄:', v['단면'])
    print('이음', J); print('접착', B); print('뒤 뚜껑 자리 비틀림', OB); print('예전', out['예전_ㅗ꼬리'])
    if len(sys.argv) > 1 and sys.argv[1] != '-': json.dump(out, open(sys.argv[1], 'w', encoding='utf8'), ensure_ascii=False, indent=1)
