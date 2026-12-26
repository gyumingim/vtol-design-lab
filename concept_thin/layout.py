"""얇은 몸통 배치·무게중심 계산 한 벌. python layout.py -> layout.json + layout_data.js (index.html 이 읽음)
좌표: 3D 보기 (x 뒤쪽 +, z 위 +, mm). 옛 표 x = 보기 x + 63.975 (리프트 모터 -131.025/663.975 ↔ -195/600, 날개 앞전 210.4 ↔ 146.4 로 두 번 확인)."""
import json, datetime, itertools, numpy as np, geom as G, aero
from scipy.spatial import cKDTree
OFF = 63.975; RHO_PLA, RHO_C = 1.24e-3, 1.55e-3
P = dict(
    tail=dict(G=36., xr=850., cr=160., xt=900., ct=120., b=400., z=52., inc=-1.),     # 옛 V 판 (42도, 140x340) 보다 60 mm 길고 6도 눕힘
    xf=-195., xr=625., boom_y=352., boom_z=48., joint=(5., 405.), prop_r=228.6, prop_z=102.,
    nose=-72., nose_prop=-104., nose_r=127., thrust_z=69., motor_d=43., motor_l=52.,
    bat=(157., 44., 43.), bat_x=None, bat_g=710.,       # bat_x None = 들어가는 가장 앞
    spar=(207., 73.5), rear=(280., 72.5), split=110., ballast=100., ballast_x=None,
    legs=(60., 350.), clmax=1.2, cruise=1.3, wmax=7280., skin=2., gap=3.)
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
    I = []; T = p['tail']; g = np.radians(T['G']); xf, xr, by, bz = p['xf'], p['xr'], p['boom_y'], p['boom_z']; sx, sz = p['spar']; rx, rz = p['rear']
    def a(n, m, x, z, src, k='old', grp='기타'): I.append(dict(n=n, m=round(float(m), 1), x=round(float(x), 1), z=round(float(z), 1), src=src, kind=k, grp=grp))
    def o(pat, x, z, n=None, k=None, grp='기타', f=1.): q = old(pat); s = q['src']; a(n or q['n'], q['m']*f, x, z, '옛 표: '+s, k or ('slice' if '3mf' in s else 'spec' if ('제조사' in s or '판매' in s) else 'est' if '추정' in s else 'calc'), grp)
    B, W = G.seg(0, p['split']), G.seg(p['split'], 1000)
    a('출력 몸통 껍질 (뚜껑 포함)', 2*B['wet']*BODY_GSM, B['xwet'], G.ZW+2, f'새로 셈: 겉넓이 x {BODY_GSM*1e6:.0f} g/m2 (옛 몸통 조각을 저울 대신 슬라이서로 잰 값)', 'est', '껍질')
    a('출력 날개 ×2 (에일러론 포함)', _raw(W)*K_WING, (W['wet']*.5*W['xwet']+W['vol']*.05*W['xvol'])/(W['wet']*.5+W['vol']*.05), G.ZW+4, f'새로 셈: (벽 0.5 mm + 자이로이드 5 %) x {K_WING:.2f} (옛 날개로 맞춤)', 'est', '껍질')
    a('배터리 받침판·끈 다리·멈춤', 60, pk['battery'][0], 44, '추정 (옛 타공판 64 + 다리 14 + 멈춤 6 을 작게)', 'est'); a('배터리 끈·폼·자석', 14.5, pk['battery'][0], 66, '옛 표: 추정', 'est'); a('몸통 조각 이음고리·맞춤봉', 20, 150, 66, '추정', 'est')
    o('출력 날개 클램프', 230, 66); o('출력 스파 부싱', sx, sz); o('클램프 핀', 230, 66)
    nx = p['nose']; o('앞 모터 AT3520', nx, p['thrust_z'], k='spec'); o('앞 프롭', p['nose_prop'], p['thrust_z']); o('스피너', p['nose_prop']-9, p['thrust_z'])
    o('출력 코 모터 받침', nx+39.5, p['thrust_z']); o('출력 모터 어댑터', nx+28, p['thrust_z']); o('모터 나사', nx+28, p['thrust_z']); a('출력 코 모터 둥근 덮개', 15, nx, p['thrust_z'], '추정 (Ø51 관 1 mm)', 'est')
    a('배터리 6S 5000 (157×44×43)', p['bat_g'], *pk['battery'][::2], '옛 표: 판매처 값', 'spec', '배터리')
    o('폰 Galaxy S24', *pk['phone'][::2]); o('폰 받침', *pk['phone'][::2]); a('Pixhawk 6C Mini', 46.8, *pk['pixhawk'][::2], 'Holybro 문서 (판마다 39.2~46.8 g, 가장 큰 Model B 로 셈)', 'spec'); a('Pixhawk 방진 받침·선', 15, *pk['pixhawk'][::2], '추정', 'est')
    a('전원 모듈 (PM02 급)', 20, *pk['power'][::2], '추정', 'est'); o('BEC', *pk['bec'][::2]); a('수신기 + 텔레메트리', 25, *pk['receiver'][::2], '옛 표: 추정', 'est'); o('GPS', *pk['gps'][::2]); o('앞 ESC', *pk['esc'][::2])
    for s, x in (('앞', xf), ('뒤', xr)):
        o(f'리프트 모터 MN501-S KV360 ×2 ({s}', x, 78, k='spec', grp='모터'); o(f'리프트 프롭 P18×6.1 ×2 ({s}', x, 102, k='est', grp='모터'); o(f'리프트 모터 받침 (붐 클램프, 구입) ×2 ({s}', x, 54, grp='모터')
    o('리프트 ESC 6S 40 A ×2 (앞', 165, 22); o('리프트 ESC 6S 40 A ×2 (뒤', 285, 22)
    x0, x1 = xf-30, xr+45; a('붐 카본관 Ø25/23 ×2', 2*tube(25, 23, x1-x0-90), (x0+x1)/2, bz, '계산 (관절 자리 90 mm 뺌)', 'calc')
    o('접이 관절 ×2', p['joint'][0], bz, k='spec') if 0 else [a(f'접이 관절 ×2 ({s})', 164, x, bz, '옛 표: 판매 글 82 g', 'spec') for s, x in zip('앞뒤', p['joint'])]
    o('출력 붐 허브', 222, bz+4); o('출력 붐관 고리', 222, bz)
    o('날개 안쪽 스파 Ø20/18', sx, sz); o('날개 안쪽 스파 속 보강관 Ø18/14', sx, sz); o('날개 안쪽 스파 속 심관 Ø14/10', sx, sz); a('스파 겹관 접착', 8, sx, sz, '옛 표: 추정', 'est'); o('꺾임 이음', sx, sz); o('날개 바깥 스파', sx, sz)
    a('뒤 스파 Ø12/10 × 366 mm ×2 (새로)', tube(12, 10, 732), rx, rz, '계산', 'calc'); a('뒤 스파 받침·접착', 20, rx, rz, '추정', 'est')
    xm = T['xr']+(T['xt']-T['xr'])*.45; fa = T['b']*(T['cr']+T['ct'])/2/(340*140); fb = T['b']/340; h = T['b']*np.sin(g)      # 판 무게 = 옛 판 x 넓이비, 봉 = 길이비
    o('출력 V 꼬리 가운데', T['xr']+40, T['z']); o('출력 V 꼬리 고정판', xm+53, T['z']+.45*h, f=fa); o('출력 러더베이터', xm+119, T['z']+.48*h, f=fa); o('힌지 봉', xm+101, T['z']+.48*h, f=fb); o('꼬리 서보 KST', xm+77, T['z']+50); o('꼬리 서보 선', 700, T['z']); o('V 판 카본관', xm+56, T['z']+80, f=fb)
    a('V 판 작은 봉·나사·플러그', 7.2, T['xr']+40, T['z'], '옛 표', 'est'); L = T['xr']+45-222; a(f'꼬리관 Ø22/20 × {L:.0f} mm', tube(22, 20, L), 222+L/2, 64, '계산', 'calc'); a('꼬리관 소켓 (몸통 속)', 30, 265, 75, '추정', 'est')
    o('에일러론 서보', 290, 68); o('피토', 170, 70)
    for x, s in zip(p['legs'], ('앞', '뒤')): a(f'다리 ({s}, 붐 밑) 출력물·카본관·스프링', 182.1, x, -20, '옛 다리 무게 그대로 (106.2+34.4+41.5). 새 모양이라 추정', 'est', '다리')
    a('전원선·커넥터 (몸통·날개 속)', 107, 195, 66, '옛 표 합: 추정', 'est'); a('붐 속 전원선·모터선 연장', 162.7, (xf+xr)/2+15, bz, '옛 표 합: 추정', 'est'); a('신호선', 30, 280, 62, '옛 표: 추정', 'est')
    a('나사·인서트·벨크로', 71, 215, 62, '옛 표: 추정', 'est'); a('접착제', 32, 290, 62, '옛 표: 추정', 'est')
    if p['ballast']: a('붐 앞 끝 무게추 ×2', p['ballast'], p['ballast_x'] or xf-18, bz, '고른 값', 'calc')
    return I
def cg(I): M = sum(q['m'] for q in I); return M, sum(q['m']*q['x'] for q in I)/M, sum(q['m']*q['z'] for q in I)/M
# ---- 속 자리 검사 ----
_ys = np.arange(-300, 300.1, 1.5); _c = []
for y in _ys:
    le, c, tc = G.at(y); u = np.linspace(0, 1, 330)**1.3; a, b = G.foil(y, tc)
    for q in (a, b): _c.append(np.c_[le+u*c, np.full(330, y), G.ZW+c*np.interp(u, G.U, q)])
SKIN = cKDTree(np.vstack(_c))
def boxpts(c, d, st=6.):
    ax = [np.linspace(-q/2, q/2, max(2, int(q/st)+1)) for q in d]; g = np.array(np.meshgrid(*ax, indexing='ij')).reshape(3, -1).T; k = (np.isclose(np.abs(g), np.array(d)/2)).any(1); return g[k]+np.array(c)
def clear(pts):      # 겉면까지 가장 가까운 거리 (밖이면 -)
    d = SKIN.query(pts)[0]; s = np.ones(len(pts))
    for i, (x, y, z) in enumerate(pts):
        a, b = G.zlim(x, y)
        if not (a <= z <= b): s[i] = -1
    return float((d*s).min())
def fitz(x, y, d, lo=56., hi=78.):      # 가장 좋은 높이
    b = max(((clear(boxpts((x, y, z), d)), z) for z in np.arange(lo, hi, 1.)), key=lambda t: t[0]); return b
TILT = -2.0      # 배터리: 앞이 2도 숙임 (윗면 곡선에 맞춤)
def batpts(p, x, z):
    q = boxpts((0, 0, 0), p['bat']); r = np.radians(TILT); c, s = np.cos(r), np.sin(r); return np.c_[q[:,0]*c+q[:,2]*s+x, q[:,1], -q[:,0]*s+q[:,2]*c+z]
def cyl(a, b, r):
    a, b = np.array(a, float), np.array(b, float); d = b-a; n = d/np.linalg.norm(d); e = np.cross(n, [0,0,1.] if abs(n[2]) < .9 else [1.,0,0]); e /= np.linalg.norm(e); f = np.cross(n, e)
    return np.array([a+t*d+r*(np.cos(q)*e+np.sin(q)*f) for t in np.linspace(0, 1, 40) for q in np.linspace(0, 2*np.pi, 16, endpoint=False)])
def packing(p):
    need = p['skin']+p['gap']; R = []; best = {x: max(((clear(batpts(p, x, z)), z) for z in np.arange(70, 80, 1.)), key=lambda t: t[0]) for x in range(56, 121, 2)}
    ok = [x for x, v in best.items() if v[0] >= need]; bx = p['bat_x'] or ok[0]+4; bz = best[min(best, key=lambda x: abs(x-bx))][1]
    B = dict(battery=((bx, 0, bz), p['bat'], '배터리'), phone=((112, 61.5, 67), (147, 71, 7.8), '폰 S24'), pixhawk=((157.5, -46, 76), (58.3, 39, 18.2), 'Pixhawk 6C Mini'), esc=((48, -44, 70), (68, 30, 14), '앞 ESC'), power=((105, -38, 76), (45, 25, 12), '전원 모듈'),
        receiver=((118, -82, 72), (45, 25, 12), '수신기'), bec=((243, 38, 75), (40, 20, 10), 'BEC'), gps=((246, -46, 74), (50, 50, 15), 'GPS'))
    for k, (c, d, n) in B.items(): v = clear(batpts(p, c[0], c[2]) if k == 'battery' else boxpts(c, d)); R.append(dict(n=n, k=k, c=[float(q) for q in c], d=list(d), clear=round(v, 1), ok=v >= need))
    sx, sz = p['spar']; rx, rz = p['rear']; Tz = p['tail']['z']; tx = p['tail']['xr']+45; tz = lambda x: 76+(Tz-76)*(x-222)/(tx-222)
    C = [('안쪽 스파 Ø20 (y 0~405)', (sx,-405,sz), (sx,405,sz), 10, 2), ('바깥 스파 Ø14 (y 405~904)', (sx,405,sz-.5), (sx,904,sz-1.5), 7, 2), ('뒤 스파 Ø12 왼쪽', (rx,-14,rz), (rx,-380,rz), 6, 2), ('뒤 스파 Ø12 오른쪽', (rx,14,rz), (rx,380,rz), 6, 2),
        ('꼬리관 Ø22 (x 222~300, 몸통 속)', (222,0,76), (300,0,tz(300)), 11, 2), ('전원선 Ø8 왼쪽 (스파 앞)', (191,-26,66), (191,-330,73), 4, 2), ('전원선 Ø8 오른쪽 (스파 앞)', (191,26,66), (191,330,73), 4, 2)]
    for n, a, b, r, nd in C:
        q = cyl(a, b, r); v = min(min(z-G.zlim(x, y)[0], G.zlim(x, y)[1]-z) for x, y, z in q); R.append(dict(n=n, k='tube', a=[float(t) for t in a], b=[float(t) for t in b], r=r, clear=round(float(v), 1), ok=bool(v >= nd)))
    # 부품끼리 간격 (상자 xyz, 관도 상자로) -> 1 mm 미만이면 겹침
    H = []
    for q in R:
        if q['k'] == 'tube': a, b, r = np.array(q['a']), np.array(q['b']), q['r']; ax = int(np.argmax(np.abs(b-a))); e = np.full(3, r, float); e[ax] = 0; H.append((q['n'], np.minimum(a, b)-e, np.maximum(a, b)+e))
        else: c, d = np.array(q['c']), np.array(q['d'], float); d = d+([1.5, 0, 5.5] if q['k'] == 'battery' else 0); H.append((q['n'], c-d/2, c+d/2))
    hit = [(a[0], b[0]) for a, b in itertools.combinations(H, 2) if (np.minimum(a[2], b[2])-np.maximum(a[1], b[1])).min() > 0 and not ('스파 Ø20' in a[0] and '스파 Ø14' in b[0])]
    # 코 모터 덮개가 겉면 밖으로 나오는 양
    rc = p['motor_d']/2+1.5+2; out = 0
    for x in np.linspace(p['nose']-p['motor_l']/2, p['nose']+p['motor_l']/2, 27):
        for q in np.linspace(0, 2*np.pi, 73):
            y, z = rc*np.cos(q), p['thrust_z']+rc*np.sin(q); a, b = G.zlim(x, y); out = max(out, rc if np.isnan(a) else max(a-z, z-b, 0))
    mt = p['nose']+p['motor_l']/2
    return R, dict(battery_x=[ok[0], ok[-1]], battery_best={int(k): [round(float(v[0]), 1), float(v[1])] for k, v in best.items()}, overlaps=hit, cowl_d=2*rc, motor_plate_x=mt, nose_box_free=round(bx-p['bat'][0]/2-mt, 1), need=need)
def balance(p, pos):
    I = items(p, pos); return (I,)+cg(I)
def discs(p):
    r, by, pz = p['prop_r'], p['boom_y'], p['prop_z']; te = max(np.hypot(0, 0)+0 for _ in [0]); D = {}
    pts = np.array([(G.at(y)[0]+u*G.at(y)[1], y) for y in np.arange(0, 1000.1, 4) for u in np.linspace(0, 1, 60)])
    for n, x in (('앞', p['xf']), ('뒤', p['xr'])): D[n+' 원판 ↔ 날개·몸통 (위에서 봄)'] = np.hypot(pts[:,0]-x, pts[:,1]-by).min()-r
    h = np.sqrt(p['nose_r']**2-(pz-p['thrust_z'])**2); D['앞 원판 ↔ 앞 프롭 (같은 높이)'] = np.hypot(p['nose_prop']-p['xf'], max(0, by-h))-r
    T = p['tail']; g = np.radians(T['G']); q = [(T['xr']+(T['xt']-T['xr'])*s+u*(T['cr']+(T['ct']-T['cr'])*s), s*T['b']*np.cos(g), T['z']+s*T['b']*np.sin(g)) for s in np.linspace(0, 1, 40) for u in (0, .5, 1)]
    D['뒤 원판 ↔ V 꼬리'] = min(np.hypot(max(0, np.hypot(x-p['xr'], y-by)-r), z-pz) for x, y, z in q); D['원판 ↔ 꼬리관·몸통 가운데선'] = by-r-11
    D['앞뒤 원판 사이'] = p['xr']-p['xf']-2*r; D['좌우 원판 사이'] = 2*(by-r); return {k: round(float(v), 1) for k, v in D.items()}
# ---- 손 계산 하중 ----
def loads(p, I, M, xcg):
    g0 = 9.81; W = M/1e3; side = lambda pat: sum(q['m'] for q in I if any(t in q['n'] for t in pat))/2e3
    mb = side(['리프트 모터 MN', '리프트 프롭', '리프트 모터 받침', '리프트 ESC', '붐 ', '접이 관절', '다리 (', '모터선']); wing = [q for q in I if q['n'].startswith('출력 날개 ×2')][0]['m']/2e3+side(['바깥 스파', '꺾임', '에일러론 서보']); yw = .47; yb = p['boom_y']/1e3; mc = W/2-mb-wing
    Zt = lambda D, d: np.pi/32*(D**4-d**4)/D; J = lambda D, d: np.pi/32*(D**4-d**4)
    core = [q for q in I if not any(t in q['n'] for t in ('리프트', '붐', '접이 관절', '다리 (', '모터선', '출력 날개 ×2', '스파', '에일러론', '꺾임', '피토'))]; xc = sum(q['m']*q['x'] for q in core)/sum(q['m'] for q in core)
    R = dict(half_mass_kg=dict(body=round(mc, 2), boom=round(mb, 2), wing=round(wing, 2)), body_only_cg_x=round(xc, 1))
    def spar(n, up_y, inertia_boom=True):      # 받치는 힘이 up_y 에 n*W/2, 관성은 붐·날개 -> y 0 / 125 / 250 의 휨 N·m
        out = {}
        for y, (D, d) in ((0, (20, 10)), (125, (20, 14)), (255, (20, 18))):
            y1 = y/1e3; m = n*g0*(W/2*max(0, up_y-y1)-mb*max(0, yb-y1)-wing*max(0, yw-y1)); out[f'y{y}'] = dict(Nm=round(m, 1), MPa=round(abs(m)*1e3/Zt(D, d)), sf200=round(200/max(1e-6, abs(m)*1e3/Zt(D, d)), 1))
        return out
    R['스파 휨'] = {'호버 추력 1.9배': spar(1.9, yb), '날개 당김 3.8 g': spar(3.8, .42), '착지 15.6 g (옛 다리 값)': spar(15.6, yb)}
    tq = lambda n: n*g0*mc*(p['spar'][0]-xc)/1e3; le, c, tc = G.at(200); a, b = G.foil(200, tc); Am = np.trapezoid(a-b, G.U)*c*c*.9
    R['날개 뿌리 비틀림 (한쪽)'] = {k: dict(Nm=round(tq(n), 1), 껍질만_MPa=round(tq(n)*1e3/(2*Am*.5), 1), 스파관만_MPa=round(tq(n)*1e4/J(20, 18), 0)) for k, n in (('호버 1.9', 1.9), ('당김 3.8', 3.8), ('착지 15.6', 15.6))}
    F80, F100 = 1.86*7.0285*g0/4, 4.644*g0; hub = 135.; arm = (hub-p['xf'])/1e3; Zb = Zt(25, 23); mm = .235; f = 15.6*W*g0/4; j = p['joint'][0]
    R['붐 휨 (앞)'] = {'모터 80 %': dict(N=round(F80, 1), Nm=round(F80*arm, 1), MPa=round(F80*arm*1e3/Zb)), '모터 100 %': dict(N=round(F100, 1), Nm=round(F100*arm, 1), MPa=round(F100*arm*1e3/Zb)), '착지 15.6 g 모터 관성': dict(Nm=round(mm*15.6*g0*arm, 1), MPa=round(mm*15.6*g0*arm*1e3/Zb)), '착지 발 힘 (한 발, 허브 끝)': dict(N=round(f), Nm=round(f*(hub-p['legs'][0])/1e3, 1), MPa=round(f*(hub-p['legs'][0])/Zb)), '접이 관절 휨 100 %': round(F100*(j-p['xf'])/1e3, 1)}
    S = p['tail']['b']*(p['tail']['cr']+p['tail']['ct'])/1e6; Ft = .5*1.225*(100/3.6)**2*S*.8*np.cos(np.radians(p['tail']['G'])); L = (p['tail']['xr']+60-300)/1e3
    R['꼬리관 휨 (100 km/h, CL 0.8)'] = dict(N=round(Ft, 1), Nm=round(Ft*L, 1), MPa=round(Ft*L*1e3/Zt(22, 20)))
    q = [i for i in I if i['x'] > 700 and '리프트' not in i['n']]; mt = 15.6*g0*sum(i['m']*(i['x']-300) for i in q)/1e6; R['꼬리관 휨 (착지 15.6 g)'] = dict(tail_g=round(sum(i['m'] for i in q)), Nm=round(mt, 1), MPa=round(mt*1e3/Zt(22, 20)), sf200=round(200/(mt*1e3/Zt(22, 20)), 1), 소켓_78mm_누름_N=round(1.5*mt*1e3/78)); ar = (p['xr']-300)/1e3; R['붐 휨 (뒤)'] = {'모터 100 %': dict(Nm=round(F100*ar, 1), MPa=round(F100*ar*1e3/Zb)), '접이 관절 휨 100 %': round(F100*(p['xr']-p['joint'][1])/1e3, 1)}; return R
def main():
    p = json.loads(json.dumps(P)); PK, pk = packing(p); pos = {q['k']: q['c'] for q in PK if q['k'] != 'tube'}; S, mac, xm = G.ref(); sweep = []
    nt = aero.neutral(p, (200, 62)); npd = float(nt['np_eta09'])-2.0      # 앞 프롭 항 -2 mm (옛 계산값)
    for b in (0, 40, 80, 100, 150, 200):
        q = json.loads(json.dumps(p)); q['ballast'] = b; I, M, x, z = balance(q, pos); sweep.append(dict(ballast=b, mass=round(M), cg=round(x, 1), sm=round((npd-x)/mac*100, 1), xf=round(q['xf'], 1)))
    I, M, x, z = balance(p, pos); mid = (p['xf']+p['xr'])/2; sm = lambda v, n=npd: (n-v)/mac*100
    alt = []; sk = dict(G=46.4, xr=850., cr=130., xt=900., ct=90., b=297., z=52., inc=0.); od = dict(p['tail'], G=42., cr=140., xt=850., ct=140., b=340.)
    for n, t, dx, bl in (('밑그림 꼬리, 모터 그대로', sk, 0, 0), ('밑그림 꼬리 + 날개·몸통 35 mm 뒤로', sk, 35, 0), ('옛 꼬리 (42도, 140x340)', od, 0, 0), ('고른 꼬리, 무게추 0', p['tail'], 0, 0), ('고른 안', p['tail'], 0, p['ballast'])):
        q = json.loads(json.dumps(p)); q['tail'] = dict(t); q['ballast'] = bl; q['xf'] -= dx; q['xr'] -= dx; _, m, a, _ = balance(q, pos); nn = float(aero.neutral(q, (205, 62))['np_eta09'])-2; ds = discs(q); alt.append(dict(name=n, mass=round(m), cg=round(a, 1), np=round(nn, 1), sm=round(sm(a, nn), 1), mid_minus_cg=round((q['xf']+q['xr'])/2-a, 1), rear_disc_wing_gap=ds['뒤 원판 ↔ 날개·몸통 (위에서 봄)']))
    err = []
    for db, dw in itertools.product((-.1, 0, .1), repeat=2):
        J = [dict(q, m=q['m']*(1+(db if q['grp'] == '배터리' else dw if q['grp'] == '껍질' else 0))) for q in I]; m, xx, _ = cg(J); err.append(dict(battery=db, skin=dw, mass=round(m), cg=round(xx, 1), sm=round(sm(xx), 1)))
    # 추정 무게 전부 흔들기 (추정 ±20 %, 나머지 ±3 %, 추정 자리 ±15 mm)
    r = np.random.default_rng(1); m0 = np.array([q['m'] for q in I]); x0 = np.array([q['x'] for q in I]); e = np.array([q['kind'] == 'est' for q in I]); mm = m0*(1+r.normal(size=(20000, len(I)))*np.where(e, .10, .015)); xx = x0+r.normal(size=mm.shape)*np.where(e, 8., 2.); cgs = (mm*xx).sum(1)/mm.sum(1); mc = np.percentile(cgs, (5, 50, 95)); mcm = np.percentile(mm.sum(1), (5, 95))
    sl = {}
    for bx in pk['battery_x']: q = dict(pos, battery=[bx, 0, pos['battery'][2]]); _, _, a, _ = balance(p, q); sl[bx] = round(a, 1)
    W = M/1e3*9.81; S2 = S/1e6; vs = lambda cl: np.sqrt(2*W/1.225/S2/cl); v = vs(p['clmax']); vc = v*p['cruise']; T = []
    for V in (vc, 80/3.6, 95/3.6):
        CL = 2*W/1.225/S2/V**2; D = W/11.; cmt = -D*(p['thrust_z']-z)/(.5*1.225*V*V*S2*mac); t = aero.trim(p, (x, z), CL, cmt); T.append(dict(kmh=round(V*3.6), CL=round(CL, 2), alpha=round(t['al'], 1), elevon=round(t['de'], 1), CDi=round(t['CDi'], 4), e=t['e']))
    fr = (p['xr']-x)/(p['xr']-p['xf']); out = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), script='concept_thin/layout.py', inputs=p, offset_old_minus_sketch=OFF,
        geometry=dict(S_dm2=round(S/1e4, 2), mac=round(mac, 1), body_t=round(float(max(np.diff(G.zlim(a, 0))[0] for a in range(0, 160, 4))), 1), body_len=480), stations=G.ST.tolist(), foil=dict(U=G.U.round(5).tolist(), up=G.SDU.round(5).tolist(), lo=G.SDL.round(5).tolist()),
        calibration=dict(old_wing_g=round(OLD_WING, 1), k_wing=round(K_WING, 3), old_body_g=round(OLD_BODY, 1), body_g_m2=round(BODY_GSM*1e6)), items=I,
        result=dict(mass=round(M), cg=[round(x, 1), round(z, 1)], motor_mid=mid, mid_offset=round(mid-x, 1), hover_front_pct=round(fr*100, 1), hover_front_g=round(M*fr/2), hover_rear_g=round(M*(1-fr)/2), np=round(npd, 1), np_detail={k: round(float(v), 4) for k, v in nt.items()}, sm=round(sm(x), 1), sm_np_avl_plain=round(sm(x, nt['np_avl']), 1), errors10=err, mc_cg=[round(q, 1) for q in mc], mc_sm=[round(sm(q), 1) for q in mc[::-1]], mc_mass=[round(q) for q in mcm],
            wing_loading_g_dm2=round(M/(S/1e4), 1), stall_kmh=round(v*3.6, 1), stall_kmh_cl135=round(vs(1.35)*3.6, 1), stall_kmh_cl11=round(vs(1.1)*3.6, 1), cruise_kmh=round(vc*3.6, 1), trim=T, battery_slide_cg=sl), ballast_sweep=sweep, alternatives=alt, packing=PK, packing_info=pk, discs=discs(p), loads_hand=loads(p, I, M, x))
    js = json.dumps(out, ensure_ascii=False, indent=1, default=lambda v: v.item()); (G.HERE/'layout.json').write_text(js, encoding='utf8'); (G.HERE/'layout_data.js').write_text('// layout.py 가 만듦. 손으로 고치지 말 것\nwindow.LAYOUT='+js+';\n', encoding='utf8'); return out
if __name__ == '__main__':
    o = main(); print(json.dumps({k: o[k] for k in ('made', 'geometry', 'calibration', 'result', 'ballast_sweep', 'alternatives', 'packing_info', 'discs', 'loads_hand')}, ensure_ascii=False, default=lambda v: v.item()))
    for q in o['packing']: print(q['n'], q['clear'], q['ok'])
