"""얇은 몸통 배치·무게중심 계산 한 벌. python layout.py -> layout.json + layout_data.js (index.html 이 읽음)
좌표: 3D 보기 (x 뒤쪽 +, z 위 +, mm). 옛 표 x = 보기 x + 63.975 (리프트 모터 -131.025/663.975 ↔ -195/600, 날개 앞전 210.4 ↔ 146.4 로 두 번 확인)."""
import json, datetime, itertools, numpy as np, geom as G, aero, land, joints, perf
from pack import packing, plate_h, wire_mass
OFF = 63.975; RHO_PLA, RHO_C = 1.24e-3, 1.55e-3
P = dict(
    tail=dict(G=36., xr=850., cr=160., xt=900., ct=120., b=360., z=52., inc=-1.),     # 옛 V 판 = 42도, 140x340. 밑그림 = 46도, 297
    xf=-210., xr=625., boom_y=391., boom_z=48., joint=(-8., 440.), prop_r=228.6, prop_z=102.,
    nose=-72., nose_prop=-104., nose_r=165.1, thrust_z=69., motor_d=43., motor_l=52.,
    bat=(135., 52., 43.), bat_x=64., bat_z=74., bat_g=617., bat2=(136., 56., 45.), gps_x=370., esc_x=(140., 250.), bat_cases=[('VEGA 617 g (판매처 값)', (135., 52., 43.), 617., 64.), ('VEGA 가 740 g 이면', (135., 52., 43.), 740., 64.), ('VEGA 740 g, 맨 뒤', (135., 52., 43.), 740., 79.), ('예비 EX-C40 711 g', (136., 56., 45.), 711., 79.)], spar=(207., 73.5), split=110., ballast=0., ballast_x=None,
    outer=dict(D=16., d=14., a=(230., 301., 74.), b=(282., 904., 72.3)),      # 바깥 스파: 안쪽 스파 뒤에 나란히 겹쳐 y 301~451 을 두 받침 (y 308, 444) 으로 묶음. 4.8도 뒤로
    pin=dict(D=14., d=10., x=286., z=72., y0=26., y1=228.),                    # 뿌리 뒤 핀
    tube=dict(D=28., d=26., x0=222., x1=895., z0=77.),                        # 꼬리관
    plate=dict(y=31.5, t=2., x0=-38., x1=334.),                               # 카본 옆판 2장 (배터리 양옆)
    leg=dict(F0=50., k=.9025, stroke=128., soft_from=118., soft_k=20., ring=16., mu=.1), legs=(60., 376.), foot=(60., 376.), foot_y=419., foot_z=-242., leg_top=96., np_prop=-3.4, flex=6., ail=(560., 960., .75), clmax=1.2, cruise=1.3, wmax=7280., skin=2., gap=3.)
ROOT_W, ROOT_W2 = 1.0, 1.2      # 날개 뿌리 (y 110~411) 껍질 두께 mm (두 줄)
E_C, SIG = 70e9, 200.      # 카본 (가정, 옛 해석과 같음)
tube = lambda D, d, L: np.pi/4*(D*D-d*d)*L*RHO_C
OLD = {q['n']: q for q in json.load(open(G.HERE/'old_items.json', encoding='utf8'))['items']}
def old(pat):
    r = [q for n, q in OLD.items() if n.startswith(pat)]; assert len(r) == 1, (pat, [q['n'] for q in r]); return r[0]
# ---- 옛 출력물로 맞춘 겉넓이 무게 식 ----
SO = G.ST.copy(); SO[:,1], SO[:,2], SO[:,3] = 146., 206., .14
_w = G.seg(52.5, 1000, ST=SO); _raw = lambda s: 2*(s['wet']*.5*RHO_PLA+s['vol']*.05*RHO_PLA)      # 벽 1줄 0.5 mm + 자이로이드 5 %
OLD_WING = sum(old(f'출력 날개 {i} ×2')['m'] for i in range(1, 6))+old('출력 에일러론')['m']; K_WING = OLD_WING/_raw(_w)
_R = np.array(json.load(open(G.ROOT/'results_2m/page_2m.json', encoding='utf8'))[0]['rings']); _wet = np.trapezoid(2*(2*_R[:,2]+_R[:,1]/(2*_R[:,2])), _R[:,0])
OLD_BODY = sum(old(n)['m'] for n in ('출력 몸통 1', '출력 몸통 2', '출력 몸통 3', '출력 몸통 4', '출력 뒤 뚜껑', '출력 배터리 윗뚜껑')); BODY_GSM = OLD_BODY/_wet      # g/mm2
# ---- 무게 표 ----
def items(p, pk):
    I = []; T = p['tail']; g = np.radians(T['G']); xf, xr, by, bz = p['xf'], p['xr'], p['boom_y'], p['boom_z']; sx, sz = p['spar']; tb, pn, ou = p['tube'], p['pin'], p['outer']
    def a(n, m, x, z, src, k='old', grp='기타'): I.append(dict(n=n, m=round(float(m), 1), x=round(float(x), 1), z=round(float(z), 1), src=src, kind=k, grp=grp))
    def o(pat, x, z, n=None, k=None, grp='기타', f=1.): q = old(pat); s = q['src']; a(n or q['n'], q['m']*f, x, z, '옛 표: '+s, k or ('slice' if '3mf' in s else 'spec' if ('제조사' in s or '판매' in s) else 'est' if '추정' in s else 'calc'), grp)
    B, W = G.seg(0, p['split']), G.seg(p['split'], 1000)
    a('출력 몸통 껍질 (뚜껑 포함)', 2*B['wet']*BODY_GSM, B['xwet'], G.ZW+2, f'새로 셈: 겉넓이 x {BODY_GSM*1e6:.0f} g/m2 (옛 몸통 조각을 저울 대신 슬라이서로 잰 값)', 'est', '껍질')
    a('출력 날개 ×2 (에일러론 포함)', _raw(W)*K_WING, (W['wet']*.5*W['xwet']+W['vol']*.05*W['xvol'])/(W['wet']*.5+W['vol']*.05), G.ZW+4, f'새로 셈: (벽 0.5 mm + 자이로이드 5 %) x {K_WING:.2f} (옛 날개로 맞춤)', 'est', '껍질')
    xs = np.arange(p['plate']['x0'], p['plate']['x1']+1, 4.); hh = np.array([plate_h(x, p['plate']['y'])[1]-plate_h(x, p['plate']['y'])[0] for x in xs]); a('카본 옆판 2 mm ×2 (새로)', 2*np.trapezoid(hh, xs)*2*RHO_C*.82, (hh*xs).sum()/hh.sum(), 73, '계산 (창과 홈 18 % 뺌)', 'calc')
    a('배터리 받침 턱·끈 다리·멈춤·당김 끈', 34, pk['battery'][0], 50, '추정 (옆판이 받침판을 대신함)', 'est'); a('꼬리관 받침 ×2 (옆판 사이, 양옆 볼)', 56, 277, 75, '추정 (옆판 사이가 52 에서 61 로 넓어져 8 g 더함)', 'est'); a('작은 뚜껑 2개 (전원 플러그, 비행 컨트롤러)·부품 받침', 20, 140, 90, '추정', 'est'); a('꼬리관 매끈한 덮개', 12, 325, 72, '추정', 'est')
    Wr = G.seg(p['split'], 411); a('출력 날개 뿌리 껍질 한 줄 더 (y 110~411)', 2*Wr['wet']*(ROOT_W-.5)*RHO_PLA, Wr['xwet'], G.ZW+4, '계산', 'calc', '껍질'); Wo = G.seg(230, 411); a('출력 날개 껍질 1.2 mm 로 (y 230~411)', 2*Wo['wet']*(ROOT_W2-ROOT_W)*RHO_PLA, Wo['xwet'], G.ZW+4, '계산', 'calc', '껍질'); a('배터리 끈·폼·자석', 14.5, pk['battery'][0], 66, '옛 표: 추정', 'est'); a('몸통 조각 이음고리·맞춤봉', 20, 150, 66, '추정', 'est')
    o('출력 날개 클램프', pn['x'], 70); a('뿌리 카본 리브 2 mm ×4 (스파와 핀을 함께 묶음, y 105·115)', 4*120*23*2*RHO_C*.95, 250, 72.5, '계산', 'calc'); o('출력 스파 부싱', sx, sz)
    nx = p['nose']; o('앞 모터 AT3520', nx, p['thrust_z'], k='spec'); a('앞 프롭 APC 13×8E', 31, p['nose_prop'], p['thrust_z'], '추정 (13×6.5E 가 1.06 oz)', 'est'); o('스피너', p['nose_prop']-9, p['thrust_z'])
    o('출력 코 모터 받침', nx+39.5, p['thrust_z']); o('출력 모터 어댑터', nx+28, p['thrust_z']); o('모터 나사', nx+28, p['thrust_z']); a('출력 코 모터 둥근 덮개', 15, nx, p['thrust_z'], '추정 (Ø51 관 1 mm)', 'est')
    a('배터리 VEGA 6S 5200 (135×52×43)', p['bat_g'], *pk['battery'][::2], 'parts.json 판매처 값 (확인 필요, 740 g 도 따로 셈)', 'spec', '배터리')
    PJ = 'parts/parts.json'; a('비행 컨트롤러 Pixhawk 6C Mini A', 42.4, *pk['pixhawk'][::2], PJ, 'spec'); a('비행 컨트롤러 방진 받침', 15, *pk['pixhawk'][::2], '추정', 'est'); a('나눔판 PDB-HEX', 12, *pk['pdb'][::2], PJ, 'spec'); a('콘덴서 390 µF 63 V', 10, *pk['cap'][::2], '추정', 'est'); a('서보 전원 BEC12S-PRO', 5, *pk['bec'][::2], PJ, 'spec'); a('수신기 RP3 V2 + 안테나', 4.6, *pk['receiver'][::2], PJ, 'spec'); a('GPS·나침반 M10Q-5883', 8, *pk['gps'][::2], PJ, 'spec'); a('GPS 덮개·받침 (꼬리관 위)', 8, pk['gps'][0], pk['gps'][2], '추정', 'est'); a('부저', 3, *pk['buzzer'][::2], '추정', 'est'); a('앞 ESC Skywalker 60A V2', 68, *pk['esc'][::2], PJ, 'spec')
    for s, x in (('앞', xf), ('뒤', xr)):
        o(f'리프트 모터 MN501-S KV360 ×2 ({s}', x, 78, k='spec', grp='모터'); o(f'리프트 프롭 P18×6.1 ×2 ({s}', x, 102, k='est', grp='모터'); o(f'리프트 모터 받침 (붐 클램프, 구입) ×2 ({s}', x, 54, grp='모터')
    o('리프트 ESC 6S 40 A ×2 (앞', p['esc_x'][0], 22); o('리프트 ESC 6S 40 A ×2 (뒤', p['esc_x'][1], 22)
    x0, x1 = xf-30, xr+30; a('붐 카본관 Ø25/23 ×2', 2*tube(25, 23, x1-x0-90), (x0+x1)/2, bz, '계산 (관절 자리 90 mm 뺌)', 'calc')
    o('접이 관절 ×2', p['joint'][0], bz, k='spec') if 0 else [a(f'접이 관절 ×2 ({s})', 164, x, bz, '옛 표: 판매 글 82 g', 'spec') for s, x in zip('앞뒤', p['joint'])]
    a('출력 붐 허브 ×2 (날개 모양 옆벽 2장 + 붐 안장, 새로)', 220, 222, bz+10, '추정: 살 부피 64 cm3 x 1.24 = 79 g 에 40 % 더함 (옛 허브 324 g + 고리 22 g 을 대신함)', 'est')
    o('날개 안쪽 스파 Ø20/18', sx, sz, n='날개 안쪽 스파 Ø20/18 × 900 mm', f=900/810); a('날개 안쪽 스파 속 보강관 Ø18/12 × 800 mm', tube(18, 12, 800), sx, sz, '계산', 'calc'); o('날개 안쪽 스파 속 심관 Ø14/10', sx, sz, n='날개 안쪽 스파 속 심관 Ø12/8 × 320 mm', f=tube(12, 8, 320)/old('날개 안쪽 스파 속 심관 Ø14/10')['m']); a('스파 겹관 접착', 8, sx, sz, '옛 표: 추정', 'est')
    Lo = np.hypot(ou['b'][0]-ou['a'][0], ou['b'][1]-ou['a'][1]); a(f"날개 바깥 스파 Ø{ou['D']:.0f}/{ou['d']:.0f} × {Lo:.0f} mm ×2", 2*tube(ou['D'], ou['d'], Lo), (ou['a'][0]+ou['b'][0])/2, 73, '계산', 'calc'); a('바깥 스파 속관 Ø14/12 × 260 mm ×2 (y 311~571)', 2*tube(14, 12, 260), 238, 73, '계산', 'calc'); a('스파 겹침 받침 ×4 (길이 30)', 44, 222, 74, '추정', 'est')
    a('뿌리 뒤 핀 Ø14/10 × 202 mm ×2', 2*tube(pn['D'], pn['d'], 202), pn['x'], pn['z'], '계산', 'calc'); a('리브 접착 턱·핀 바깥 받침', 20, pn['x'], pn['z'], '추정', 'est')
    xm = T['xr']+(T['xt']-T['xr'])*.45; fa = T['b']*(T['cr']+T['ct'])/2/(340*140); fb = T['b']/340; h = T['b']*np.sin(g)      # 판 무게 = 옛 판 x 넓이비, 봉 = 길이비
    o('출력 V 꼬리 가운데', T['xr']+40, T['z']); o('출력 V 꼬리 고정판', xm+53, T['z']+.45*h, f=fa); o('출력 러더베이터', xm+119, T['z']+.48*h, f=fa); o('힌지 봉', xm+101, T['z']+.48*h, f=fb); o('꼬리 서보 KST', xm+77, T['z']+50); o('V 판 카본관', xm+56, T['z']+80, f=fb)
    a('V 판 작은 봉·나사·플러그', 7.2, T['xr']+40, T['z'], '옛 표', 'est'); L = tb['x1']-tb['x0']; a(f"꼬리관 Ø{tb['D']:.0f}/{tb['d']:.0f} × {L:.0f} mm", tube(tb['D'], tb['d'], L), tb['x0']+L/2, (tb['z0']+T['z'])/2, '계산', 'calc'); a('꼬리관 뿌리 속관 Ø26/24 × 230 mm (x 230~460)', tube(26, 24, 230), 345, 73, '계산', 'calc')
    o('에일러론 서보', 296, 72); o('피토', 170, 70)
    for x, s in zip(p['legs'], ('앞', '뒤')): a(f'다리 스프링 RS 121-214 ×8 ({s})', 83, x, -40, '옛 표: 선 굵기로 계산 (10.4 g 씩)', 'calc', '다리'); a(f'다리 관 Ø20/18 ×200 + Ø16/14 ×206, 2발 ({s})', 2*(tube(20, 18, 200)+tube(16, 14, 206)), x, -35, '계산', 'calc', '다리'); a(f'다리 클램프·부싱·뚜껑·발·나사, 2발 ({s})', 2*70, x, 15, '추정 (클램프 37, 부싱 6, 뚜껑 4, 발 12, 나사·와셔 11)', 'est', '다리'); a(f'다리 유선형 덮개, 2발 ({s})', 20, x, -90, '추정: PET 0.15 mm 를 날개꼴로 두름 6.4 g + 살 3.6 g', 'est', '다리')
    wm = wire_mass(p); V = '계산: 길이 x g/m (실리콘 전선 무게는 어림)'; a('몸통 속 전선', *wm['몸통'], 72, V, 'calc'); a('붐 속·날개 속 전원선 (모터선 포함)', *wm['붐'], bz, V, 'calc'); a('꼬리 서보 선', *wm['꼬리'], 63, V, 'calc')
    a('뿌리 플러그 XT60H ×2쌍', 15.4, 178, 68, PJ, 'spec'); a('뿌리 신호 플러그 6핀 ×2쌍', 12, 150, 68, '추정', 'est'); a('XT90S 반쪽·납·수축관', 20, 158, 80, '추정', 'est'); a('붐 속 모터 총알 플러그·수축관', 20, (xf+xr)/2, bz, '추정', 'est')
    a('나사·인서트·벨크로', 71, 215, 62, '옛 표: 추정', 'est'); a('접착제', 32, 290, 62, '옛 표: 추정', 'est')
    if p['ballast']: a('붐 앞 끝 무게추 ×2', p['ballast'], p['ballast_x'] or xf-18, bz, '고른 값', 'calc')
    return I
def cg(I): M = sum(q['m'] for q in I); return M, sum(q['m']*q['x'] for q in I)/M, sum(q['m']*q['z'] for q in I)/M
def balance(p, pos): I = items(p, pos); return (I,)+cg(I)
def bat_cases(p):      # 배터리 종류·무게·자리마다 무게중심과 안정 여유
    S, mac, _ = G.ref(); R = []; T, tb = p['tail'], p['tube']; fl = 1/(1+.5*1.225*(100/3.6)**2*T['b']*(T['cr']+T['ct'])/1e6*4.4*np.cos(np.radians(T['G']))**2*.9*.62**2/(2*E_C*It(tb['D'], tb['d'])*1e-12))
    for n, d, g, bx in p['bat_cases']:
        q = dict(p, bat=d, bat_g=g, bat_x=bx, bat_z=75. if d[2] > 44 else 74.); Q, i = packing(q); I, M, x, z = balance(q, {r['k']: r['c'] for r in Q if 'c' in r}); nt = aero.neutral(q, (x, z)); s = lambda e: round((float(aero.eta(nt, (x, z), e, mac))+q['np_prop']-x)/mac*100, 1)
        R.append(dict(name=n, dims=d, g=g, bat_x=bx, fits=not i['bad'] and not i['route_bad'] and all(r['ok'] for r in Q), mass=round(M), reserve=round(p['wmax']-M), cg=round(x, 1), sm08=s(.8), sm09=s(.9), sm08_flex100=s(.8*fl), hover_front_pct=round((p['xr']-x)/(p['xr']-p['xf'])*100, 1)))
    return R
def discs(p):
    r, by, pz = p['prop_r'], p['boom_y'], p['prop_z']; D = {}; pts = np.array([(G.at(y)[0]+u*G.at(y)[1], y) for y in np.arange(0, 1000.1, 4) for u in np.linspace(0, 1, 60)])
    for n, x in (('앞', p['xf']), ('뒤', p['xr'])): D[n+' 원판 ↔ 날개·몸통 (위에서 봄)'] = np.hypot(pts[:,0]-x, pts[:,1]-by).min()-r
    h = np.sqrt(p['nose_r']**2-(pz-p['thrust_z'])**2); D['앞 원판 ↔ 앞 프롭 (같은 높이)'] = np.hypot(p['nose_prop']-p['xf'], max(0, by-h))-r
    T = p['tail']; g = np.radians(T['G']); q = [(T['xr']+(T['xt']-T['xr'])*s+u*(T['cr']+(T['ct']-T['cr'])*s), s*T['b']*np.cos(g), T['z']+s*T['b']*np.sin(g)) for s in np.linspace(0, 1, 40) for u in (0, .5, 1)]
    D['앞 원판 ↔ 앞 프롭 (붐 휨·관절 유격 뺌)'] = D['앞 원판 ↔ 앞 프롭 (같은 높이)']-p['flex']; D['뒤 원판 ↔ V 꼬리'] = min(np.hypot(max(0, np.hypot(x-p['xr'], y-by)-r), z-pz) for x, y, z in q); D['원판 ↔ 꼬리관'] = by-r-p['tube']['D']/2
    f, b = p['legs']; Yf = p['foot_y']; D['다리 관 ↔ 리프트 원판 (위에서 봄)'] = min(np.hypot(f-p['xf'], Yf-by), np.hypot(b-p['xr'], Yf-by))-r-10; le, c, _ = G.at(Yf); D['뒤 다리 관 ↔ 날개 뒷전'] = b-10-(le+c); D['접은 앞 붐 (모터 60 폭) ↔ 앞 다리'] = f-10-(p['joint'][0]+30); D['접은 뒤 붐 (모터 60 폭) ↔ 뒤 다리'] = p['joint'][1]-30-(b+10)
    D['앞뒤 원판 사이'] = p['xr']-p['xf']-2*r; D['좌우 원판 사이'] = 2*(by-r); return {k: round(float(v), 1) for k, v in D.items()}
# ---- 하중 ----
Zt = lambda D, d=0: np.pi/32*(D**4-d**4)/D; It = lambda D, d=0: np.pi/64*(D**4-d**4)
def points(p, I):      # 무게점 [kg, x, y, z (m)] 과 묶음 이름
    pt, tg = [], []; add = lambda m, x, y, z, t: (pt.append([m/1e3, x/1e3, y/1e3, z/1e3]), tg.append(t)); by = p['boom_y']; ys = np.arange(120, 1000, 20.); cw = np.array([G.at(y)[1] for y in ys]); cw = cw/cw.sum(); xw = np.array([G.at(y)[0]+.42*G.at(y)[1] for y in ys]); g = np.radians(p['tail']['G']); T = p['tail']
    for q in I:
        n, m, x, z = q['n'], q['m'], q['x'], q['z']
        if n.startswith('출력 날개 ×2'): dx = x-(cw*xw).sum(); [add(m/2*c, a+dx, s*y, z, 'wing') for y, c, a in zip(ys, cw, xw) for s in (1, -1)]
        elif '한 줄 더' in n or '껍질 1.2' in n: [add(m/20, x, s*y, z, 'wing') for y in np.linspace(120, 402, 10) for s in (1, -1)]
        elif '바깥 스파' in n: a, b = p['outer']['a'], p['outer']['b']; [add(m/20, a[0]+(b[0]-a[0])*u, s*(a[1]+(b[1]-a[1])*u), z, 'wing') for u in np.linspace(.05, .95, 10) for s in (1, -1)]
        elif n.startswith('에일러론 서보'): [add(m/2, x, s*(620 if '선' not in n[8:] else 360), z, 'wing') for s in (1, -1)]
        elif '뒤 핀' in n: [add(m/2, x, s*150, z, 'wing') for s in (1, -1)]
        elif '겹침 받침' in n: [add(m/2, x, s*376, z, 'wing') for s in (1, -1)]
        elif '피토' in n: add(m, x, 660, z, 'wing')
        elif any(k in n for k in ('리프트', '붐', '접이 관절', '다리 ')):      # 붐관·선은 길이로 나눔
            if '붐 카본관' in n or '붐 속' in n: [add(m/20, xx, s*by, z, 'boom') for xx in np.linspace(p['xf'], p['xr'], 10) for s in (1, -1)]
            else: [add(m/2, x, s*by, z, 'boom') for s in (1, -1)]
        elif any(k in n for k in ('V 꼬리 고정판', '러더베이터', '힌지 봉', 'V 판 카본관')): [add(m/2, x, s*.45*T['b']*np.cos(g), T['z']+.45*T['b']*np.sin(g), 'tail') for s in (1, -1)]
        elif '꼬리 서보 선' in n or '꼬리관 Ø' in n: L0, L1 = p['tube']['x0'], p['tube']['x1']; [add(m/20, xx, 0, z, 'tail' if xx > 316 else 'core') for xx in np.linspace(L0, L1, 20)]
        elif x > 650: add(m, x, 0, z, 'tail')
        elif '안쪽 스파' in n or n == '스파 겹관 접착': [add(m/8, x, y, z, 'core' if abs(y) < 110 else 'wing') for y in np.linspace(-300, 300, 8)]
        else: add(m, x, 0, z, 'core')
    return np.array(pt), np.array(tg)
def cutset(p, pt, tg, side=1):      # side = 1 오른쪽, -1 왼쪽 날개
    x, y, z = pt[:,1], side*pt[:,2], pt[:,3]; F = np.array([(a/1e3, s*p['foot_y']/1e3, p['foot_z']/1e3) for a in p['foot'] for s in (side, -side)]); zb, zs, by = p['boom_z']/1e3, p['spar'][1]/1e3, p['boom_y']/1e3; sx = p['spar'][0]/1e3; tb = p['tube']; T = p['tail']; g = np.radians(T['G'])
    fq = lambda I, L, m: float(np.sqrt(3*E_C*I*1e-12/L**3/m)/2/np.pi); tl = tg == 'tail'; mt = pt[tl,0].sum(); Lt = (pt[tl,0]*x[tl]).sum()/mt-.316; Ib = It(25, 23); core = (tg == 'core') | tl; mc = pt[core,0].sum(); mo = pt[~core,0].sum(); ks = 48*E_C*It(20, 10)*1e-12/(2*by)**3; fs = float(np.sqrt(ks*(mc+mo)/(mc*mo))/2/np.pi)
    b = (tg == 'boom') & (y > 0); w = (tg == 'wing') & (y > 0); no = np.zeros(4, bool); ff = (F[:,1] > 0) & (F[:,0] < .2); fr = (F[:,1] > 0) & (F[:,0] > .2); fa = F[:,1] > 0; hx = (.137, .307); j = [q/1e3 for q in p['joint']]
    C = {'꼬리관 뿌리': dict(sel=tl, foot=no, at=np.array([.323, 0, .073]), fr=fq(It(tb['D'], tb['d']), Lt, mt)), '꼬리관 x 460 (속관 끝)': dict(sel=tl & (x > .46), foot=no, at=np.array([.46, 0, .067]), fr=fq(It(tb['D'], tb['d']), Lt, mt)), '붐 앞 허브 끝': dict(sel=b & (x < hx[0]), foot=ff, at=np.array([hx[0], by, zb]), fr=fq(Ib, hx[0]-p['xf']/1e3, .25)), '붐 뒤 허브 끝': dict(sel=b & (x > hx[1]), foot=fr, at=np.array([hx[1], by, zb]), fr=fq(Ib, p['xr']/1e3-hx[1], .25)),
        '접이 관절 앞': dict(sel=b & (x < j[0]-.001), foot=no, at=np.array([j[0], by, zb]), fr=fq(Ib, hx[0]-p['xf']/1e3, .25)), '접이 관절 뒤': dict(sel=b & (x > j[1]+.001), foot=no, at=np.array([j[1], by, zb]), fr=fq(Ib, p['xr']/1e3-hx[1], .25)),
        '앞 스파 y 308 (안쪽 받침)': dict(sel=(b | w) & (y > .308), foot=fa, at=np.array([sx, .308, zs]), fr=fs), '날개 뿌리 y 110': dict(sel=(b | w) & (y > .11), foot=fa, at=np.array([sx, .11, zs]), fr=fs), '앞 스파 y 25': dict(sel=(b | w) & (y > .11), foot=fa, at=np.array([sx, .0245, zs]), fr=fs), '앞 스파 y 160 (심관 끝)': dict(sel=(b | w) & (y > .16), foot=fa, at=np.array([sx, .16, zs]), fr=fs), '앞 스파 y 371': dict(sel=(b | w) & (y > .371), foot=fa, at=np.array([sx, .371, zs]), fr=fs),
        '바깥 스파 y 571': dict(sel=w & (y > .571), foot=no, at=np.array([.255, .571, zs]), fr=fq(It(p['outer']['D'], p['outer']['d']), .25, max(.05, pt[w & (y > .451),0].sum()))),
        '바깥 스파 y 451': dict(sel=w & (y > .451), foot=no, at=np.array([.239, .451, zs]), fr=fq(It(p['outer']['D'], p['outer']['d']), .25, max(.05, pt[w & (y > .451),0].sum()))), '옆판 (앞쪽 짐)': dict(sel=(tg == 'core') & (x < sx-.001), foot=no, at=np.array([sx, 0, zs]), fr=fs),
        'V 판 뿌리': dict(sel=tl & (y > .05), foot=no, at=np.array([.93, .017, .065]), fr=fq(It(10, 8), .13, .16))}
    F[:,1] *= side      # y 를 뒤집어 고른 것을 되돌림
    for c in C.values(): c['at'] = c['at']*[1, side, 1]
    return F, C
def flight(pt, F, Fo):      # 힘을 받은 단단한 몸이 받는 가속도로 바로 셈
    M, c, r, I = land.body(pt); f = F-c; al = np.linalg.solve(I, np.cross(f, Fo).sum(0)); a = Fo.sum(0)/M; z = np.zeros(3); g = np.array([0, 0, -land.g0]); return dict(H=[(0., a+g, al, z, Fo, np.zeros(4), g)], M=M, c=c)
def parts_load(M, p, thr=None):
    """자리별 모멘트 -> 카본 응력 (MPa)·안전율"""
    h = lambda n, ax: float(np.sqrt((M[n][:,ax]**2).sum(1)).max()); T = float(np.abs(M['날개 뿌리 y 110'][:,1]).max()); tb, ou, pn = p['tube'], p['outer'], p['pin']; arm = (pn['x']-p['spar'][0])/1e3; Fp = T/arm; R = {}
    def add(n, Nm, Z): s = Nm*1e3/Z; R[n] = dict(Nm=round(Nm, 1), MPa=round(s), sf=round(SIG/max(s, 1e-6), 1))
    add('꼬리관 뿌리 (속관 있음)', h('꼬리관 뿌리', [1, 2]), Zt(tb['D'], tb['d']-2)); add('꼬리관 x 460 (속관 끝)', h('꼬리관 x 460 (속관 끝)', [1, 2]), Zt(tb['D'], tb['d'])); add('붐 앞 허브 끝', h('붐 앞 허브 끝', [1, 2]), Zt(25, 23)); add('붐 뒤 허브 끝', h('붐 뒤 허브 끝', [1, 2]), Zt(25, 23)); add('앞 스파 가운데 (겹관)', h('앞 스파 y 25', [0, 2]), Zt(20, 8)); add('앞 스파 y 160 (심관 끝)', h('앞 스파 y 160 (심관 끝)', [0, 2]), Zt(20, 12)); add('앞 스파 y 308 (안쪽 받침, 혼자 받음)', h('앞 스파 y 308 (안쪽 받침)', [0, 2]), Zt(20, 12)); add('앞 스파 y 371 (바깥 스파 몫 뺌)', float(np.hypot(*(M['앞 스파 y 371']-M['바깥 스파 y 451']*(63/136))[:,[0, 2]].T).max()), Zt(20, 12)); add('바깥 스파 y 451', h('바깥 스파 y 451', [0, 2]), Zt(ou['D'], ou['d']-2)); add('바깥 스파 y 571 (속관 끝)', h('바깥 스파 y 571', [0, 2]), Zt(ou['D'], ou['d']))
    add('뿌리 뒤 핀', Fp*.0185, Zt(pn['D'], pn['d'])); add('V 판 뿌리 관 Ø10/8', h('V 판 뿌리', [0, 2]), Zt(10, 8)); hp = plate_h(207, p['plate']['y'])[1]-plate_h(207, p['plate']['y'])[0]; add('카본 옆판 2장 (스파 구멍 뺌)', max(h('꼬리관 뿌리', [1]), h('옆판 (앞쪽 짐)', [1])), 2*2*(hp**3-20**3)/6/hp); add('카본 옆판 창·홈 자리 x 152~192 (위쪽 띠 26 mm 만)', h('옆판 (앞쪽 짐)', [1]), 2*2*26**2/6)
    le, c, tc = G.at(200); a, b = G.foil(200, tc); Am = np.trapezoid(a-b, G.U)*c*c*.92; J = max(h('접이 관절 앞', [1, 2]), h('접이 관절 뒤', [1, 2]))
    R['뿌리 비틀림'] = dict(Nm=round(T, 1), 핀_짝힘_N=round(Fp), 날개껍질_MPa=round(T*1e3/(2*Am*ROOT_W), 1)); R['접이 관절'] = dict(Nm=round(J, 1), sf_시험하중_27Nm=round(27/max(J, 1e-6), 1)); return R
def loads(p, I):
    pt, tg = points(p, I); CS = [cutset(p, pt, tg, s) for s in (1, -1)]; F, C = CS[0]; O = {}; info = []; D = {}; F0, K0 = land.F0, land.K
    zt = np.array([[p['nose_prop']/1e3, 0, (p['thrust_z']-p['nose_r'])/1e3], [1.01, 0, .035], [.23, 1., .06], [.23, -1., .06], [.3, 0, .055], [p['xf']/1e3, p['boom_y']/1e3, .03]])
    env = lambda L_: {k: min((x[k] for x in L_), key=lambda v: v.get('sf', v.get('sf_시험하중_27Nm', -v['Nm']))) for k in L_[0]}
    def landing(n, judged, kf, fr_=(16., .1), pre=1., **k):      # 한 번 풀고 양쪽 날개를 다 읽음. 멈춤 고무 100 과 400 은 바닥에 닿을 때만 따로 풂
        land.F0, land.K = F0*pre, K0*kf; land.RING, land.MUS = fr_; A, B = [], []
        for kb in (100e3, 400e3):
            land.KB = kb; o = land.fall(pt, F, dt=1e-4, T=.2, **k); H = o['H']; st = max(h[5].max() for h in H)
            for Fs, Cs in CS:
                FF = Fs; q = o
                if Fs is not F: ix = [int(np.argmin(np.abs(F-f).sum(1))) for f in Fs]; q = dict(o, H=[(*h[:4], h[4][ix], h[5][ix], h[6]) for h in H])
                c = land.cuts(q, pt, FF, Cs)
                for m, Q in (('Md', A), ('M', B)):
                    M = {a: v[m] for a, v in c.items()}; Q.append(parts_load(M, p)); hh = lambda a, ax: float(np.hypot(*M[a][:,ax].T).max()); new = dict(T=float(np.abs(M['날개 뿌리 y 110'][:,1]).max()), tail=hh('꼬리관 뿌리', [1, 2]), outer=hh('바깥 스파 y 451', [0, 2]))
                    if judged: D.update({a: max(D.get(a, 0), v) for a, v in new.items()})
            P = np.array([h[4] for h in H]); s_ = np.array([h[5] for h in H]); arm = (p['boom_z']-p['foot_z'])/1e3-s_; off = (p['foot_y']-p['boom_y'])/1e3*np.sign(F[:,1]); tw = np.abs(P[:,:,1]*arm+P[:,:,2]*off).max(); pi = np.abs(P[:,:,0]*arm).max()
            if judged: D.update(leg_twist=max(D.get('leg_twist', 0), tw), leg_pitch=max(D.get('leg_pitch', 0), pi), foot_N=max(D.get('foot_N', 0), P[:,:,2].max()))
            cz = np.array([(h[8]@(zt-o['c']).T)[2]+h[7][2] for h in H])*1e3; info.append(dict(case=n, 앞프롭_땅mm=round(cz[:,0].min()), 꼬리_땅mm=round(cz[:,1].min()), 스프링=kf, O링_N=fr_[0], 부싱마찰=fr_[1], 멈춤=kb/1e3, **k, 땅힘_g=round(land.grf_g(o), 1), 눌림mm=round(st*1e3, 1), 발하나_N=round(P[:,:,2].max()), 최저_sf=min(v['sf'] for x in A+B for v in x.values() if 'sf' in v)))
            if st <= land.ST: break
        land.F0, land.K, land.KB = F0, K0, 100e3; land.RING, land.MUS = 16., .1; return A, B
    sl = [dict(), dict(mu=.4, vx=-3.), dict(mu=.4, vx=3.), dict(mu=.4, vy=3.), dict(mu=.4, vy=-3.)]; TL = lambda a: [dict(pitch=x, roll=y) for x, y in a]; both = lambda a: [(a, a), (a, -a), (-a, a), (-a, -a)]
    S = {'착지 7.2 km/h, 수평': (1, [dict()]), '착지 7.2 km/h, 3도': (1, TL([(3., 0.), (-3., 0.), (0., 3.), (0., -3.)]+both(3.))), '착지 7.2 km/h, 4도 앞뒤+옆 (참고)': (0, TL(both(4.))), '착지 7.2 km/h, 5도 앞뒤+옆 (참고)': (0, TL(both(5.)))}
    for n, (jd, tilts) in S.items():
        for kf, fr_, lab in ((1., (16., .1), '보통'), (.9, (8., .05), '스프링 90 % + 마찰 적음'), (1.1, (24., .15), '스프링 110 % + 마찰 큼')):
            A, B = [], []
            for a_ in tilts:
                for b_ in sl: x, y = landing(n, jd, kf, fr_, **a_, **b_); A += x; B += y
            O[n+', '+lab] = env(A+B)
    for nm, jd_, a in (('처음 힘까지 10 % 약하면, 3도', 0, 3.), ('처음 힘까지 10 % 약하면, 5도 앞뒤+옆', 0, 5.)): A = sum((sum(landing(nm, 0, .9, (8., .05), .9, **a_, **b_), []) for a_ in TL(both(a)) for b_ in sl), []); O[nm+' (참고)'] = env(A)      # 끼움쇠로 처음 힘을 맞추지 않은 다리
    # 튀어 오름·넘어짐: 1.6 초 동안 양력·추력 없이 그대로 둠
    RB = []
    RC = [({}, dict(mu=.4, vx=v)) for v in (0., -.5, -1., -1.5, -2., -3., .5, 1., 1.5, 2., 3.)]+[({}, dict(mu=.4, vy=3.))]+[(dict(pitch=-3.), dict(mu=.4, vx=v)) for v in (0., -.5, -1., -1.5, -2.)]+[(dict(pitch=3.), dict(mu=.4, vx=v)) for v in (.5, 1., 1.5)]+[(dict(pitch=a, roll=b), dict(mu=.4, vy=v)) for a, b in ((3., 3.), (-3., 3.), (-5., 5.)) for v in (0., 3.)]
    for a_, b_ in RC:      # 몸·프롭·꼬리가 땅에 닿으면 거기서 멈추고 '닿음' (앞 프롭은 날이 세로로 선 가장 나쁜 자리)
        o = land.fall(pt, F, dt=2e-4, T=1.5, stop=False, **a_, **b_); H = o['H']; cl = np.array([(h[8]@(zt-o['c']).T)[2].min()+h[7][2] for h in H]); hit = np.flatnonzero(cl < 0); n = int(hit[0]) if len(hit) else len(H); nose = np.degrees([np.arcsin(np.clip(-h[8][2, 0], -1, 1)) for h in H[:n]]); tilt = np.degrees([np.arccos(np.clip(h[8][2, 2], -1, 1)) for h in H[:n]]); feet = np.array([(h[8]@(F-o['c']).T)[2].min()+h[7][2] for h in H[:n]])
        RB.append(dict(**a_, **b_, 닿음=bool(len(hit)), 튄높이mm=round(float(max(0, feet[20:].max()))*1e3), 최대기울기=round(float(tilt.max()), 1), 앞숙임=round(float(-nose.min()), 1), 앞들림=round(float(nose.max()), 1), 땅까지mm=round(float(cl[:n].min())*1e3), 닿은시각=round(H[n][0], 2) if len(hit) else None))
    # 검산 (끝난 뒤 따로 셈): 1) 마찰 없는 스프링이면 운동+위치+스프링 에너지가 내내 같아야 함 2) 저장한 발 힘을 사다리꼴로 적분한 값 = 운동량 변화 (마찰 0.4, 기운 착지)
    R0, M0 = land.RING, land.MUS; land.RING = land.MUS = 0.; q = land.fall(pt, F, pitch=3., roll=-3.); land.RING, land.MUS = R0, M0; e = q['ET'][:,1]
    q2 = land.fall(pt, F, pitch=3., roll=-3., mu=.4, vy=-3.); land_R = q2['H']; t = np.array([h[0] for h in land_R]); f = np.array([h[4][:,2].sum() for h in land_R]); gz = np.array([np.linalg.norm(h[6]) for h in land_R]); fz = np.array([(h[4].sum(0)*(-h[6]/land.g0)).sum() for h in land_R]); J = np.trapezoid(fz-q2['M']*land.g0, t); dP = q2['ET'][-1,4]-q2['ET'][0,4]
    check = dict(energy_err_pct=round(float(np.abs(e/e[0]-1).max())*100, 3), impulse_Ns=round(float(J), 3), momentum_change_Ns=round(float(dP), 3), impulse_err_pct=round(abs(J/dP-1)*100, 3))
    # 비행
    n = 3.8; ys = np.arange(5, 1000, 10.); cc = np.array([G.at(y)[1] for y in ys]); el = np.sqrt(1-(ys/1000)**2); d = cc/cc.sum()+el/el.sum(); d /= d.sum(); W = pt[:,0].sum()*land.g0; q4 = np.array([G.at(y)[0]+.25*G.at(y)[1] for y in ys]); xc = (pt[:,0]*pt[:,1]).sum()/pt[:,0].sum()*1e3; xl = (d*q4).sum(); xt = 930.; Lt = n*W*(xc-xl)/(xt-xl); Lw = n*W-Lt
    P3 = np.array([(a, s*y, 70) for y, a in zip(ys, q4) for s in (1, -1)]+[(xt, s*150, 160) for s in (1, -1)])/1e3; Fz = np.array([Lw*k/2 for k in d for s in (1, -1)]+[Lt/2]*2); f3 = np.c_[0*Fz, 0*Fz, Fz]
    def fl(nm, Pp, Ff):
        o = flight(pt, Pp, Ff); D = {}
        for k, c in C.items(): c = dict(c); a = c['at']; y = Pp[:,1]; x = Pp[:,0]; c['foot'] = {'꼬': x > .6 if '당김' in nm else np.zeros(len(y), bool), 'V': (x > .6) & (y > 0) if '당김' in nm else np.zeros(len(y), bool)}.get(k[0], (y > a[1]) & (x < .7) if ('스파' in k or '뿌리 y' in k) else (y > .3) & (np.abs(Pp[:,2]-.09) < .005) & ((x < a[0]) if '앞' in k else (x > a[0])) if ('붐' in k or '관절' in k) else np.zeros(len(y), bool)); c['fr'] = None; D[k] = c
        O[nm] = parts_load({k: v['Md'] for k, v in land.cuts(o, pt, Pp, D).items()}, p)
    fl('날개 당김 3.8 g (펼친 양력)', P3, f3); mot = np.array([(x, s*p['boom_y'], 90) for x in (p['xf'], p['xr']) for s in (1, -1)])/1e3; T1 = 4.644*land.g0
    fl('앞 모터 100 %, 뒤 0', mot, np.array([[0, 0, T1]]*2+[[0, 0, 0]]*2)); fl('네 모터 80 %', mot, np.array([[0, 0, 1.86*7.0285*land.g0/4]]*4))
    g = np.radians(p['tail']['G']); S1 = p['tail']['b']*(p['tail']['cr']+p['tail']['ct'])/2e6; Fv = .5*1.225*(100/3.6)**2*S1*.8; Lb = p['tail']['b']*.45/1e3; m1 = 2*Fv*np.cos(g)*.61; tb = p['tube']
    O['꼬리 양력 100 km/h, CL 0.8'] = {'꼬리관 뿌리': dict(Nm=round(m1, 1), MPa=round(m1*1e3/Zt(tb['D'], tb['d'])), sf=round(SIG*Zt(tb['D'], tb['d'])/m1/1e3, 1)), 'V 판 뿌리 관 Ø10/8': dict(Nm=round(Fv*Lb, 1), MPa=round(Fv*Lb*1e3/Zt(10, 8)), sf=round(SIG*Zt(10, 8)/(Fv*Lb)/1e3, 1))}
    D = {k: round(float(v), 1) for k, v in D.items()}; J = joints.checks(p, D, ROOT_W, ROOT_W2); return dict(cases=O, joint_loads=D, joints=J, rebound=RB, landing=info, check=check, freq_Hz={k: round(v['fr'], 1) for k, v in C.items()}, side_kg=dict(core=round(float(pt[(tg == 'core') | (tg == 'tail'),0].sum()), 2), booms=round(float(pt[tg == 'boom',0].sum()), 2), wings=round(float(pt[tg == 'wing',0].sum()), 2)))
def summary(L):      # 자리마다 가장 나쁜 경우 (휨 증폭 넣은 값과 뺀 값 가운데 나쁜 쪽). 5도와 옛 다리 비교는 뺌
    R = []
    for k in ('꼬리관 뿌리 (속관 있음)', '꼬리관 x 460 (속관 끝)', '앞 스파 가운데 (겹관)', '앞 스파 y 160 (심관 끝)', '앞 스파 y 308 (안쪽 받침, 혼자 받음)', '앞 스파 y 371 (바깥 스파 몫 뺌)', '바깥 스파 y 451', '바깥 스파 y 571 (속관 끝)', '뿌리 뒤 핀', '붐 앞 허브 끝', '붐 뒤 허브 끝', 'V 판 뿌리 관 Ø10/8', '카본 옆판 2장 (스파 구멍 뺌)', '카본 옆판 창·홈 자리 x 152~192 (위쪽 띠 26 mm 만)', '접이 관절'):
        c = [(v[k].get('sf', v[k].get('sf_시험하중_27Nm')), n.replace(' (휨 증폭 뺌)', ''), v[k]['Nm']) for n, v in L['cases'].items() if k in v and '참고' not in n and '비교' not in n]; b = min(c); R.append(dict(part=k+(' (시험 하중 27 N·m 와 비교)' if k == '접이 관절' else ''), case=b[1], Nm=b[2], sf=b[0]))
    f = lambda t: [q for q in L['landing'] if q['case'].startswith(t)]; g = lambda t: max(v['땅힘_g'] for v in f(t)); m = lambda t: max(v['눌림mm'] for v in f(t)); mn = lambda t: min(v['최저_sf'] for v in f(t)); W5 = ('착지 7.2 km/h, 수평', '착지 7.2 km/h, 3도', '착지 7.2 km/h, 4도', '착지 7.2 km/h, 5도', '처음 힘까지 10 % 약하면, 3도', '처음 힘까지 10 % 약하면, 5도')
    L['by_tilt'] = [dict(case=t, g=g(t), stroke=m(t), sf=mn(t), prop_mm=min(v['앞프롭_땅mm'] for v in f(t) if not v.get('vx')), prop_slide_mm=min(v['앞프롭_땅mm'] for v in f(t)), tail_mm=min(v['꼬리_땅mm'] for v in f(t)), sf_weak=min(v['최저_sf'] for v in f(t) if v['스프링'] == .9)) for t in W5]; RB = L['rebound']
    ok = lambda sg: max([abs(q['vx']) for q in RB if 'vx' in q and q['vx']*sg >= 0 and not q['닿음'] and not any(z['닿음'] for z in RB if 'vx' in z and z['vx']*sg > 0 and abs(z['vx']) <= abs(q['vx']))]); fw, bk = ok(-1), ok(1); still = max(q['튄높이mm'] for q in RB if not q['닿음'] and not q.get('vx') and not q.get('vy')); L['slide_limit'] = dict(forward_ms=fw, back_ms=bk, bounce_mm=still)
    L['slide_note'] = f"미끄러지지 않으면 발이 최대 {still} mm 튀어 오르고 넘어지지 않습니다. 그러나 앞으로 {fw*3.6:.1f} km/h, 뒤로 {bk*3.6:.1f} km/h 보다 빨리 미끄러지며 닿으면 (마찰 0.4, 모터를 끈 상태) 뼈대는 버텨도 앞이나 뒤로 넘어가 프롭이나 꼬리가 땅에 닿을 수 있습니다. 착지 때 미끄러지는 속도를 제한하는 것이 제안입니다."
    L['summary'] = R; L['note'] = f"다리는 스프링 4개를 관 하나에 쌓은 새 다리입니다. 땅이 미는 힘은 3도까지 최대 {g(W5[1])} g, 앞뒤와 옆으로 함께 5도 기울면 {g(W5[3])} g 입니다. 뼈대에서 가장 낮은 안전율은 3도까지 {mn(W5[1])}, 5도에서 {mn(W5[3])} 입니다 (스프링 상수 ±10 %, 처음 힘은 끼움쇠로 50 N 에 맞춤, 다리 마찰 절반~1.5배, 미끄러지는 네 방향, 양쪽 날개)."; return L
def save(out): js = json.dumps(out, ensure_ascii=False, indent=1, default=lambda v: v.item()); (G.HERE/'layout.json').write_text(js, encoding='utf8'); (G.HERE/'layout_data.js').write_text('// layout.py 가 만듦. 손으로 고치지 말 것\nwindow.LAYOUT='+js+';\n', encoding='utf8'); return out
def aileron(p, cg, V=70/3.6):
    r = aero.roll(p, cg); d = np.radians(15); pb = -r['Cld']*d/r['Clp']; return dict(y=p['ail'][:2], chord=1-p['ail'][2], Cl_da_per_deg=round(r['Cld']/57.3, 5), roll_deg_s_15deg=round(np.degrees(pb*2*V/2.)), kmh=70)
def main():
    p = json.loads(json.dumps(P)); PK, pk = packing(p); pos = {q['k']: q['c'] for q in PK if 'c' in q}; S, mac, xm = G.ref(); I, M, x, z = balance(p, pos); nt = aero.neutral(p, (x, z)); T = p['tail']; tb = p['tube']
    flex = lambda V: 1/(1+.5*1.225*(V/3.6)**2*T['b']*(T['cr']+T['ct'])/1e6*4.4*np.cos(np.radians(T['G']))**2*.9*.62**2/(2*E_C*It(tb['D'], tb['d'])*1e-12)); npe = lambda e: float(aero.eta(nt, (x, z), e, mac))+p['np_prop']; npd = npe(.9); sm = lambda v, n=npd: (n-v)/mac*100
    margin = dict(eta08=round(sm(x, npe(.8)), 1), eta09=round(sm(x), 1), eta10=round(sm(x, npe(1.)), 1), flex_loss_pct={str(V): round(100*(1-flex(V)), 1) for V in (69, 100)}, eta09_flex100=round(sm(x, npe(.9*flex(100))), 1), eta08_flex100=round(sm(x, npe(.8*flex(100))), 1)); err = []
    for db, dw in itertools.product((-.1, 0, .1), repeat=2):
        J = [dict(q, m=q['m']*(1+(db if q['grp'] == '배터리' else dw if q['grp'] == '껍질' else 0))) for q in I]; m, xx, _ = cg(J); err.append(dict(battery=db, skin=dw, mass=round(m), cg=round(xx, 1), sm=round(sm(xx), 1)))
    r = np.random.default_rng(1); m0 = np.array([q['m'] for q in I]); x0 = np.array([q['x'] for q in I]); e = np.array([q['kind'] == 'est' for q in I]); mm = m0*(1+r.normal(size=(20000, len(I)))*np.where(e, .10, .015)); xx = x0+r.normal(size=mm.shape)*np.where(e, 8., 2.); cgs = (mm*xx).sum(1)/mm.sum(1); mc = np.percentile(cgs, (5, 50, 95)); mcm = np.percentile(mm.sum(1), (5, 95))
    W = M/1e3*9.81; S2 = S/1e6; vs = lambda cl: np.sqrt(2*W/1.225/S2/cl); v = vs(p['clmax']); vc = v*p['cruise']; TR = []
    for V in (vc, 80/3.6, 95/3.6):
        CL = 2*W/1.225/S2/V**2; cmt = -W/11.*(p['thrust_z']-z)/(.5*1.225*V*V*S2*mac); t = aero.trim(p, (x, z), CL, cmt); TR.append(dict(kmh=round(V*3.6), CL=round(CL, 2), alpha=round(t['al'], 1), elevon=round(t['de'], 1)))
    mid = (p['xf']+p['xr'])/2; fr = (p['xr']-x)/(p['xr']-p['xf']); out = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), script='concept_thin/layout.py', inputs=p, offset_old_minus_sketch=OFF, geometry=dict(S_dm2=round(S/1e4, 2), mac=round(mac, 1), body_t=66.0, body_len=480), stations=G.ST.tolist(), foil=dict(U=G.U.round(5).tolist(), up=G.SDU.round(5).tolist(), lo=G.SDL.round(5).tolist()),
        calibration=dict(old_wing_g=round(OLD_WING, 1), k_wing=round(K_WING, 3), old_body_g=round(OLD_BODY, 1), body_g_m2=round(BODY_GSM*1e6)), items=I,
        result=dict(mass=round(M), est_pct=round(100*sum(q['m'] for q in I if q['kind'] == 'est')/M), cg=[round(x, 1), round(z, 1)], motor_mid=mid, mid_offset=round(mid-x, 1), hover_front_pct=round(fr*100, 1), hover_front_g=round(M*fr/2), hover_rear_g=round(M*(1-fr)/2), np=round(npd, 1), np_detail={k: round(float(q), 4) for k, q in nt.items()}, sm=round(sm(x), 1), margin=margin, errors10=err, mc_cg=[round(q, 1) for q in mc], mc_sm=[round(sm(q), 1) for q in mc[::-1]], mc_mass=[round(q) for q in mcm], reserve_to_max_g=round(p['wmax']-M),
            wing_loading_g_dm2=round(M/(S/1e4), 1), stall_kmh=round(v*3.6, 1), cruise_kmh=round(vc*3.6, 1), trim=TR), aileron=aileron(p, (x, z)), battery_cases=bat_cases(p), currents=perf.currents(M), wires=wire_mass(p), packing=PK, packing_info=pk, discs=discs(p), perf=perf.run(p, M, S/1e6), loads=loads(p, I))
    summary(out['loads']); return save(out)
if __name__ == '__main__':
    import sys
    if '--resum' in sys.argv: o = json.load(open(G.HERE/'layout.json', encoding='utf8')); p = json.loads(json.dumps(P)); o['inputs'] = p; o['packing'], o['packing_info'] = packing(p); o['discs'] = discs(p); o['perf'] = perf.run(p, o['result']['mass'], G.ref()[0]/1e6); o['currents'] = perf.currents(o['result']['mass']); summary(o['loads']); save(o)
    else: main()
