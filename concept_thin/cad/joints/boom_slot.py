"""붐관 선 구멍 + 카본 덧관 손 검산 -> out/boom_slot.json. python boom_slot.py
구멍 = 타원 22 x 7 (길이 x 높이), 안쪽 옆면 (phi 0). 덧관은 붐 바깥에 에폭시로 붙임. 단면 = 구멍 폭만큼 뺀 관 + 덧관 (중심 이동·기운 축 포함).
집중 (가정): 길이 방향 섬유가 많은 관은 둥근 구멍 5.8. 타원은 1 + 4.8 x 높이/길이 (Lekhnitskii). 비틀림은 4 x 5.8/3. 휜 판 보정 1 + 0.15 b^2.
채택 = 같은 나쁜 섬유 가정 (둥근 구멍 5.8) 을 타원에 옮긴 값. 5.8 을 그대로 곱한 값도 같이 적음 (구멍을 둥글게 잘못 자른 경우). 카본 허용 200 MPa, 합격 2.0. 접착 1.25 MPa (에폭시 5, 반만 붙고 가장자리 2배)"""
import json, pathlib, datetime, numpy as np
HERE = pathlib.Path(__file__).resolve().parent; LIM = 200.; X = json.load(open(HERE/'params.json', encoding='utf8'))['hub']['slot_x']; SL_ = json.load(open(HERE/'params.json', encoding='utf8'))['hub']['sleeve']; JB = {k: v['boom'] for k, v in json.load(open(HERE.parents[1]/'layout.json', encoding='utf8'))['loads']['joint_loads'].items()}; LX = (SL_['L']-22)/2      # 한쪽 접착 길이 = (덧관 길이 - 구멍 22) / 2. 12-30: 덧관 78 -> 84, 28 -> 31
def sec(H, ph, sl):      # 바깥지름, 안지름 목록 -> 면적 모멘트
    P = []
    for D, d in [(25, 23)]+([sl] if sl else []):
        r, t = (D+d)/4, (D-d)/2; a0 = np.arcsin(H/2/r); th = np.linspace(a0-np.pi, np.pi-a0, 8001); w = np.full(len(th), (2*np.pi-2*a0)/len(th)*r*t); c = th+np.radians(ph); P.append((r*np.cos(c), r*np.sin(c), w))
    y, z, w = [np.concatenate(q) for q in zip(*P)]; A = w.sum(); yc, zc = (w*y).sum()/A, (w*z).sum()/A; y, z = y-yc, z-zc; return y, z, w, A, (w*y*y).sum(), (w*z*z).sum(), (w*y*z).sum(), yc, zc
def run(H, L, ph, sl, cs):
    y, z, w, A, Iz, Iy, Iyz, yc, zc = sec(H, ph, sl); Ro = (sl[0] if sl else 25)/2; T_ = 1.+((sl[0]-sl[1])/2 if sl else 0); J = np.pi/2*(12.5**4-11.5**4+((sl[0]/2)**4-(sl[1]/2)**4 if sl else 0)); det = Iy*Iz-Iyz**2; b = .909*H/2/np.sqrt(12*T_); k = 1+.15*b*b; o = []
    p = np.radians(ph); E = []      # 구멍 가장자리 (바깥 겉). 구멍 가운데 = (-cos, -sin)
    for s in (1, -1): a = np.pi+p+s*np.arcsin(H/2/Ro); E.append((Ro*np.cos(a)-yc, Ro*np.sin(a)-zc))
    for c, Mv, Ml, T, V, Vl in cs:
        m = 0
        for q in (1, -1):
            v, l = Mv*1e3, q*Ml*1e3; f = lambda Y, Z: ((v*Iz-l*Iyz)*Z+(l*Iy-v*Iyz)*Y)/det; m = max(m, *[abs(f(*e)) for e in E])
        tau = T*1e3*Ro/J+2*np.hypot(V, Vl)/A; res = [LIM/(K*k*m+4*K/3*k*tau) if K > 3 else LIM/(K*k*m+4*5.8/3*k*tau) for K in (5.8, 1+4.8*H/L)]; o.append(dict(case=c, Mv=round(Mv, 1), Ml=round(Ml, 1), T=round(T, 2), nominal_MPa=round(m, 1), sf_round=round(res[0], 2), sf_ellipse=round(res[1], 2)))
    return o
A_ = .318; S, Zp = 50., .048; q = S*A_/2**.5
CASES = [('착지 3.6 km/h', JB['3.6'], 1.5, .4, 206., 6.), ('착지 7.2 km/h (부서져도 되는 경우)', JB['7.2'], 5.2, 1., 426., 16.), ('앞 모터 100 %, 뒤 0', 11., 1.7, .95, 38., 0.), ('네 모터 80 % + 자이로 0.95', 9., 2.65, .95, 30., 0.), ('손 50 N 위아래', S*A_, 0., 0., S, 0.), ('손 50 N 옆 (프롭 높이)', 0., S*A_, S*Zp, 0., S), ('손 50 N 비스듬히 45도 (가장 나쁜 쪽)', q, q, S*Zp, S/2**.5, S/2**.5)]
DR = .028      # 허브 끝 x 137 에서 앞 고리 x 165 까지. 휨은 고리에서 가장 큼: 끝 휨 + 끝 전단 x DR (12-28 감사로 고침)
def bond(sl, M=S*(A_+DR)):
    I = lambda D, d: D**4-d**4; f = I(*sl)/(I(*sl)+I(25, 23)); N = f*M*1e3/(np.pi/4*(sl[0]+sl[1])/2); return round(1.25/(N/((25+sl[1])/2*LX)), 2), round(f, 2)
if __name__ == '__main__':
    out = {}
    for nm, H, L, sl in (('덧관 없음, 둥근 끝 홈 18x9', 9, 18, None), ('덧관 없음, 타원 22x7', 7, 22, None), ('채택: 덧관 28/26 + 타원 22x7', 7, 22, (28, 26))):
        o = run(H, L, 0, sl, CASES); out[nm] = o; print(nm, bond(sl) if sl else ''); [print('   ', {k: float(v) if isinstance(v, np.floating) else v for k, v in c.items()}) for c in o]
    l = L+2*LX; g = np.pi/4*(28**2-26**2)*l*1.55e-3; d = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), adopted='덧관 28/26 + 타원 22x7', sleeve=dict(OD=28, ID=26, length=l, x=[[x-l/2, x+l/2] for x in X], g_each=round(g, 1), g_all=round(2*len(X)*g, 1), bond_sf=bond((28, 26))[0], bond_sf_land={k: bond((28, 26), v+{'3.6': 49., '7.2': 124.}[k]*DR)[0] for k, v in JB.items()}, glue_gap_per_side=.5), cases=out); (HERE/'out/boom_slot.json').write_text(json.dumps(d, ensure_ascii=False, indent=1, default=float), encoding='utf8'); print(d['sleeve'])
