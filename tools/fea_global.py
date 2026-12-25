"""구조 해석 1단계: 기체 전체 뼈대 모델 (12-24). python tools/fea_global.py -> results_2m/fea_global.json
보 요소 (6자유도, 3D): 스파 Ø20/18 · Ø14/12 (이음 봉 Ø12 7075), 날개 껍질 (PLA 벽 1줄, 스파와 나란히), 붐 Ø25/23 + 접이 관절 스프링, 몸통 껍질 (벽 줄 수 대로), 꼬리관 Ø22/20, V 판 (관 Ø10/8 + 껍질), 핀 Ø10.
힘 = 공기힘 + 추력 + 땅 반력, 관성 = 부품 무게 (cg_2m.json) 마다 (선가속 + 각가속). 바깥 힘과 관성이 평형이라 받침 반력은 0 이어야 함 (검산으로 적음)."""
import fea_core as C, numpy as np, pickle, json, math, re, datetime, sys
G0 = C.G0; g = pickle.load(open(C.WORK/'geom.pkl', 'rb')); P = g['meta']; p = P['p']; N0 = 63.75; PI = math.pi
pipe = lambda D, d=0.: dict(A=PI/4*(D*D-d*d), I=PI/64*(D**4-d**4), J=PI/32*(D**4-d**4), D=D)
CF = dict(E=70e3, G=5e3); AL = dict(E=71e3, G=27e3); PL = dict(E=3000., G=1100.)
XS, ZS = p['sparX'], p['sparZ']; YB, ZB = p['boomY'], p['boomZ']; ZT = P['VT']['ZT']; F1 = P['T100']
JS = dict(fold=1400e3)      # 접이 관절 굽힘 스프링 N mm/rad (flutter.py 범위 400~5000 N m/rad 의 가운데, 가정)
_si = __import__('make_v3').SPAR_IN; SLEEVE = dict(half=_si['L']/2, d=_si['d'], D=_si['D'])      # 12-24 안쪽 스파 속에 붙이는 관 Ø18/d: 가운데에서 +-half mm (0 = 없음)
_sc = __import__('make_v3').SPAR_CORE; CORE = dict(half=_sc['L']/2, D=_sc['D'], d=_sc['d'])      # 12-25 속관 속에 한 겹 더 Ø14/10 × 240 (0 = 없음)
sleeved = lambda m=999.: {k: pipe(20, 18)[k]+(pipe(SLEEVE['D'], SLEEVE['d'])[k]+(pipe(CORE['D'], CORE['d'])[k] if m < CORE['half'] else 0.) if k != 'D' else 0.) for k in 'AIJD'}      # 바깥 관 + 속관 (사이 접착 틈의 에폭시는 힘을 안 받는다고 봄)
class Frame:
    def __init__(s): s.X, s.key, s.el, s.sp = [], {}, [], []
    def n(s, k, x=None):
        if k not in s.key: s.key[k] = len(s.X); s.X.append(np.array(x, float))
        return s.key[k]
    def beam(s, a, b, sec, mat, name, sc=(1., 1., 1.)): s.el.append((s.n(a), s.n(b), sec, mat, name))
    def rigid(s, a, b, k=(1e7,)*3+(1e10,)*3): s.sp.append((s.n(a), s.n(b), np.array(k, float)))      # b 는 a 에 단단히 (짧은 팔 r 포함)
    def build(s):
        s.X = np.array(s.X); n = len(s.X); K = np.zeros((6*n, 6*n)); s.Ke = []
        for a, b, q, m, _ in s.el:
            d = s.X[b]-s.X[a]; L = np.linalg.norm(d); ex = d/L; t = np.array([0, 0, 1.]) if abs(ex[2]) < .9 else np.array([1., 0, 0]); ey = np.cross(t, ex); ey /= np.linalg.norm(ey); ez = np.cross(ex, ey); R = np.array([ex, ey, ez]); Iy, Iz = q.get('Iy', q['I']), q.get('Iz', q['I']); E, G = m['E'], m['G']; k = np.zeros((12, 12))
            def add(i, j, v): k[i, j] += v; (i != j) and k.__setitem__((j, i), k[j, i]+v)
            for i0, v in ((0, E*q['A']/L), (3, G*q['J']/L)): add(i0, i0, v); add(i0+6, i0+6, v); add(i0, i0+6, -v)
            for w, th, I, sg in ((1, 5, Iz, 1), (2, 4, Iy, -1)):
                c = E*I/L**3; add(w, w, 12*c); add(w+6, w+6, 12*c); add(w, w+6, -12*c); add(w, th, sg*6*L*c); add(w, th+6, sg*6*L*c); add(w+6, th, -sg*6*L*c); add(w+6, th+6, -sg*6*L*c); add(th, th, 4*L*L*c); add(th+6, th+6, 4*L*L*c); add(th, th+6, 2*L*L*c)
            T = np.kron(np.eye(4), R); s.Ke.append((k, T, R)); i = np.r_[6*a:6*a+6, 6*b:6*b+6]; K[np.ix_(i, i)] += T.T@k@T
        for a, b, k in s.sp:
            r = s.X[b]-s.X[a]; H = np.zeros((6, 12)); H[:3, :3] = -np.eye(3); H[3:, 3:6] = -np.eye(3); H[:, 6:] = np.eye(6); H[:3, 3:6] = np.array([[0, -r[2], r[1]], [r[2], 0, -r[0]], [-r[1], r[0], 0]])      # u_b - (u_a + θ x r)
            i = np.r_[6*a:6*a+6, 6*b:6*b+6]; K[np.ix_(i, i)] += H.T@np.diag(k)@H
        s.K = K; return s
    def links(s, u):      # 단단한 연결이 b 마디에서 a 마디에 주는 힘 (b 자리에서): {(a, b): (F, M)}
        o = {}; nm = {v: k for k, v in s.key.items()}
        for a, b, k in s.sp: r = s.X[b]-s.X[a]; ua, ub = u[6*a:6*a+6], u[6*b:6*b+6]; o[nm[a], nm[b]] = (k[:3]*(ub[:3]-ua[:3]-np.cross(ua[3:], r)), k[3:]*(ub[3:]-ua[3:]))
        return o
    def forces(s, u):      # 요소 끝 힘 (국소): N Vy Vz T My Mz
        o = []
        for (a, b, q, m, nm), (k, T, R) in zip(s.el, s.Ke): f = k@(T@np.r_[u[6*a:6*a+6], u[6*b:6*b+6]]); o.append((-f[:6], f[6:]))
        return o
def skin_sec(V, F, x, ax, walls):      # 도형을 잘라 벽 (walls x 0.5) 만 남긴 단면: A Iy Iz J(열림/닫힘) 중심
    import trimesh, tail_socket as TS; from shapely.geometry import Polygon; from shapely.ops import unary_union
    t = trimesh.Trimesh(V, F, process=False); n = np.zeros(3); n[ax] = 1; o = np.zeros(3); o[ax] = x; s = t.section(plane_origin=o, plane_normal=n); g_ = Polygon(); ix = [i for i in range(3) if i != ax]
    for l in sorted((Polygon(l[:, ix]).buffer(0) for l in s.discrete), key=lambda q: -q.area): g_ = g_.symmetric_difference(l)
    w = unary_union([q.difference(q.buffer(-.5*walls)) for q in getattr(g_, 'geoms', [g_]) if q.area > 2]); A, a, b, Ia, Ib, Iab = TS.prop(w)      # Ia = b 방향 (z) 휨, Ib = a 방향
    big = max(getattr(g_, 'geoms', [g_]), key=lambda q: q.area); O = Polygon(big.exterior); return dict(A=A, I=Ia, Iy=Ia, Iz=Ib, J=4*O.area**2*walls*.5/O.exterior.length, ca=a, cb=b, bounds=big.bounds, Am=O.area, per=O.exterior.length)
import make_v3 as _MV; walls_body = _MV.body_walls; J1, J2 = P['BCUT'][1:3]; XF = (121, 284)      # 다리 힘을 넣는 몸통 마디 (앞 / 뒤 틀 가로대)
def model(skin=True, wing_geo=None):
    f = Frame(); O = g['geo']; S = {}
    # 날개: 스파와 껍질을 같은 자리 (스파 축) 에서 나란히. 껍질 굽힘은 자기 중심 둘레 값만 (어긋남 무시)
    ys = [0, 45, 80, 120, 180, 200, 225, 250, 280, 317, 335.6, 352.5, 369.4, 405, 440, 480, 507, 560, 620, 700, 780, 850, 905.4, 960, 1000]; ws = {}
    for y in ys[1:]: ws[y] = skin_sec(*O['wingR'], min(max(y, 46), 990), 1, 1)
    S['wing'] = ws
    for s in (1, -1):
        for a, b in zip(ys[:-1], ys[1:]):
            A, B = ('w', s*a if a else 0), ('w', s*b); f.n(A, (XS, s*a, ZS)); f.n(B, (XS, s*b, ZS)); m = (a+b)/2
            if m < 405: f.beam(A, B, dict(sleeved(m) if m < SLEEVE['half'] else pipe(20, 18), J=pipe(20, 18)['J']*1e-3), CF, '안쪽 스파 Ø20/18')
            if 305 < m < 507: f.beam(A, B, pipe(12), AL, '이음 봉 Ø12')
            if 405 < m < 905.5: f.beam(A, B, pipe(14, 12), CF, '바깥 스파 Ø14/12')
            if m > 45 and (skin or m > 905): q = dict(ws[b]); f.beam(A, B, q, PL if skin else dict(E=300., G=110.), '날개 껍질')
        # 뿌리 핀: 껍질 비틀림이 몸통으로
        f.n(('pin', s), (P['CP']['x'], s*49, P['CP']['z'])); f.rigid(('w', s*80), ('pin', s))
        # 붐
        f.n(('hub', s), (223, s*YB, ZB)); f.rigid(('w', s*352.5), ('hub', s)); bx = lambda x: ('b', s, x)
        for x in (207, 239, 131, 315): f.n(bx(x), (x, s*YB, ZB))
        for x in (131, 315, 207, 239): f.rigid(('hub', s), bx(x)) if x in (131, 315) else None
        f.rigid(('hub', s), bx(207), (1e5,)*3+(1.,)*3); f.rigid(('hub', s), bx(239), (1e5,)*3+(1.,)*3)
        for k, (xs, xj, xm) in enumerate((([131, 100, 60, 18.75], 10., [1.25, -60, -120, -194.8, -224.8]), ([315, 350, 399.25], 408., [416.75, 480, 540, 600.2, 645.2]))):
            for x in xs+xm: f.n(bx(x), (x, s*YB, ZB))
            f.beam(bx([207, 239][k]), bx(xs[0]), pipe(25, 23), CF, '붐관 Ø25/23 (허브 속)')
            for a, b in zip(xs[:-1], xs[1:]): f.beam(bx(a), bx(b), pipe(25, 23), CF, '붐관 Ø25/23 안쪽')
            for a, b in zip(xm[:-1], xm[1:]): f.beam(bx(a), bx(b), pipe(25, 23), CF, '붐관 Ø25/23 바깥쪽')
            f.rigid(bx(xs[-1]), bx(xm[0]), (1e6,)*3+(JS['fold'],)*3)
    # 몸통
    xb = [-63.75, -30, 20, 60, J1, 100, 121, 132, 150, 164, 182.6, 200, 235, 266, 284, J2, 340, 379, 420, 453.75, 465, 510, 552, 590, 630]; sb = {}; bod = O['body_notube']
    for x in xb: xx = min(max(x, -60), 626)+(.7 if x in (J1, J2, 465) else 0); sb[x] = skin_sec(*bod, xx, 0, walls_body(x))
    S['body'] = sb; ZC = 43.
    for a, b in zip(xb[:-1], xb[1:]):
        f.n(('f', a), (a, 0, ZC)); f.n(('f', b), (b, 0, ZC)); q = dict(sb[b] if walls_body(b) <= walls_body(a) else sb[a]); m = (a+b)/2
        if -8 < m < 170 or 205 < m < 379: q['J'] = 5.7e4      # 뚜껑 자리 = 열린 단면. 온 몸통 3D 해석의 비틀림 (x 285~380, 10 N·m 에 0.83도) 에 맞춘 값
        f.beam(('f', a), ('f', b), q, PL, '몸통 껍질')
    f.rigid(('f', 182.6), ('w', 0), (1e5, 1e5, 1e5, 1e8, 1., 1e8))      # 스파 통: 스파가 돌 수 있음 (θy 자유)
    for s in (1, -1): f.rigid(('f', 266), ('pin', s), (2e3, 2e3, 2e3, 1., 1., 1.))      # 핀 구멍: 병진만 (벽 휨 스프링 추정)
    xt = [453.75, 520, 590, 640, 700, 760, 800, 882]
    for a, b in zip(xt[:-1], xt[1:]): f.n(('t', a), (a, 0, ZT)); f.n(('t', b), (b, 0, ZT)); f.beam(('t', a), ('t', b), pipe(22, 20), CF, '꼬리관 Ø22/20')
    for x, xf in ((453.75, 453.75), (590, 590)): f.rigid(('f', xf), ('t', x), (1e5,)*3+(1e3,)*3)
    f.rigid(('f', 630), ('t', 640), (1e5,)*3+(1e7, 1e3, 1e3))
    vt = P['VT']; gm = math.radians(vt['G'])
    for s in (1, -1):
        xr = P['rodx'][0 if s > 0 else 1]; at = lambda w: (xr, s*w*math.cos(gm), ZT+w*math.sin(gm)); wv = [23, 40, 110, 190, 240, 340]
        for a, b in zip(wv[:-1], wv[1:]):
            f.n(('v', s, a), at(a)); f.n(('v', s, b), at(b)); m = (a+b)/2
            if m < 240: f.beam(('v', s, a), ('v', s, b), pipe(10, 8), CF, 'V 판 관 Ø10/8')
            if m > 40: f.beam(('v', s, a), ('v', s, b), dict(A=100., I=2100., Iy=2100., Iz=1.5e5, J=4*1100**2*.5/200), PL, 'V 판 껍질')
        f.rigid(('t', 882), ('v', s, 23))
    return f.build(), S
# ---- 무게 (부품 -> 마디)
def names(): f, _ = model(); masses(f); return NAMES
NAMES, NAMES_ = [], ['']
def masses(f):
    """[(마디, 자리 xyz mm, kg)]. 점 무게로 나눔."""
    M = []; X = lambda it: it['x']-N0; near = lambda pre, x, ax: min((k for k in f.key if k[0] == pre), key=lambda k: abs(f.X[f.key[k]][ax]-x)); W = lambda y: min((k for k in f.key if k[0] == 'w'), key=lambda k: abs(k[1]-y))
    def wing(m, y0, y1, x, n=6):
        for s in (1, -1):
            for y in y0+(np.arange(n)+.5)/n*(y1-y0): M.append((W(s*y), (x, s*y, ZS-4), m/2/n))
    B = lambda s, x: min((k for k in f.key if k[0] == 'b' and k[1] == s), key=lambda k: abs(k[2]-x)); wl = {1: (41, 193.5), 2: (193.5, 369.3), 3: (369.3, 560), 4: (560, 780), 5: (780, 1000)}
    NAMES.clear()
    for it in P['items']:
        NAMES.extend([NAMES_[0]]*(len(M)-len(NAMES)) if len(M) > len(NAMES) else []); NAMES_[0] = it['n']; n, m, x = it['n'], it['m']/1e3, X(it); w = re.match(r'출력 날개 (\d) ×2', n)
        if w: wing(m, *wl[int(w[1])], x)
        elif '에일러론 ×2' in n: wing(m, 552, 968, x)
        elif '에일러론 서보' in n: wing(m, 573, 600, x, 1)
        elif '속 심관' in n: wing(m, 0, 120, XS)
        elif '속 보강관' in n: wing(m, 0, 250, XS)
        elif '날개 안쪽 스파' in n: wing(m, 0, 405, XS)
        elif '날개 바깥 스파' in n: wing(m, 409, 905, XS)
        elif '알루미늄 봉' in n: wing(m, 305, 505, XS, 4)
        elif '날개 속 전원선' in n or '조각 맞춤' in n: wing(m, 60, 330, x, 3)
        elif '피토' in n: M.append((W(620), (x, 620, ZS), m))
        elif '모터 받침 (붐' in n or '리프트 모터' in n or '리프트 프롭' in n: [M.append((B(s, x), (x, s*YB, ZB+(28 if '모터 MN' in n else 48 if '프롭' in n else 0)), m/2)) for s in (1, -1)]
        elif '붐 카본관' in n:
            for s in (1, -1): [M.append((B(s, q), (q, s*YB, ZB), m/2/14)) for q in np.linspace(-200, 620, 14)]
        elif re.search('붐|리프트|관절|모터선|무게추', n): [M.append((B(s, x), (x, s*YB, ZB), m/2)) for s in (1, -1)]
        elif 'V 꼬리 고정판' in n or 'V 판 카본관' in n or '러더베이터' in n or '힌지' in n or '꼬리 서보 KST' in n:
            for s in (1, -1): [M.append((('v', s, w_), (x, s*w_*.743, ZT+w_*.669), m/2/3)) for w_ in (110, 190, 240)]
        elif 'V 꼬리' in n or 'V 판' in n: M.append((('t', 882), (x, 0, ZT+4), m))
        elif '꼬리관 Ø22' in n: [M.append((near('t', q, 0), (q, 0, ZT), m/4)) for q in (510, 610, 710, 810)]
        elif '꼬리 서보 선' in n: M.append((('t', 700), (x, 0, ZT), m))
        else:
            z = 34. if '배터리 6S' in n else 12. if re.search('다리|타공판|발', n) else 43.1 if '앞 모터' in n or '프롭' in n or '스피너' in n or '코' in n else 45.
            if '배터리 6S' in n: [M.append((near('f', q, 0), (q, 0, z), m/4)) for q in np.array([-59, -20, 20, 59])+x]
            elif '몸통 1' in n: [M.append((near('f', q, 0), (q, 0, z), m/4)) for q in np.array([-60, -20, 20, 60])+x]
            elif '몸통 2' in n: [M.append((near('f', q, 0), (q, 0, z), m/4)) for q in np.array([-60, -20, 20, 60])+x]
            else: M.append((near('f', x, 0), (x, 0, z), m))
    NAMES.extend([NAMES_[0]]*(len(M)-len(NAMES))); return M
def rigidbody(M, F, Mo):      # 바깥 힘 F (N), 원점 둘레 모멘트 (N mm) -> 가속도 (N/kg), 각가속도
    m = np.array([q[2] for q in M]); r = np.array([q[1] for q in M]); c = (m[:, None]*r).sum(0)/m.sum(); d = r-c; I = np.einsum('i,ij->', m, d**2)*np.eye(3)-np.einsum('i,ij,ik->jk', m, d, d); a = F/m.sum(); al = np.linalg.solve(I, Mo-np.cross(c, F)); return m.sum(), c, a, al, I
class Case:
    def __init__(s, f, M): s.f, s.M, s.L = f, M, []
    def add(s, key, pos, F, Mo=(0, 0, 0)): s.L.append((s.f.key[key], np.array(pos if pos is not None else s.f.X[s.f.key[key]], float), np.array(F, float), np.array(Mo, float))); return s
    def wing(s, L, tw=0.):      # 양력 합 L (N): Schrenk, 시위 25 % (x 193.8)
        Y = np.linspace(0, 1000, 201); ym = (Y[1:]+Y[:-1])/2; q = .5*(1+4/PI*np.sqrt(1-(ym/1000)**2)); q /= q.sum(); ks = [k for k in s.f.key if k[0] == 'w']; yk = np.array([k[1] for k in ks])
        for sd in (1, -1):
            for y, w in zip(ym, q): s.add(ks[int(np.argmin(np.abs(yk-sd*y)))], (142.8+51, sd*y, ZS), (0, 0, L/2*w*(1+sd*tw*y/1000)))
        return s
    def run(s):
        f = s.f; F = sum(q[2] for q in s.L); Mo = sum(np.cross(q[1], q[2])+q[3] for q in s.L); s.m, s.c, s.a, s.al, _ = rigidbody(s.M, F, Mo); R = np.zeros(6*len(f.X))
        def put(n, pos, F, Mo): R[6*n:6*n+3] += F; R[6*n+3:6*n+6] += Mo+np.cross(pos-f.X[n], F)
        for q in s.L: put(*q)
        for k, r, m in s.M: r = np.array(r); put(f.key[k], r, -m*(s.a+np.cross(s.al, r-s.c)), np.zeros(3))
        n0 = 6*f.key[('w', 0)]; b = np.r_[n0:n0+6]; fr = np.setdiff1d(np.arange(len(R)), b); u = np.zeros(len(R)); u[fr] = np.linalg.solve(f.K[np.ix_(fr, fr)], R[fr]); re = f.K@u-R; s.react = float(np.abs(re[b][:3]).max()); s.u = u; s.E = f.forces(u); s.link = f.links(u); return s
    def stress(s):      # 이름 -> (가장 큰 응력 MPa, 자리)
        o = {}
        for (a, b, q, m, nm), (fa, fb) in zip(s.f.el, s.E):
            if '껍질' in nm: continue
            for n, e in ((a, fa), (b, fb)):
                if nm.startswith('안쪽 스파') and abs(s.f.X[n][1]) < 40: continue
                v = abs(e[0])/q['A']+math.hypot(e[4], e[5])*q['D']/2/q['I']; t = abs(e[3])*q['D']/4/q['I']
                if v > o.get(nm, (0,))[0]: o[nm] = (round(v, 1), [round(x) for x in s.f.X[n]], round(t, 1), round(math.hypot(e[4], e[5])/1e3, 2))
        return o
LEG = tuple((P['LEG'][k]['foot'], 121.5) for k in ('front', 'rear')); ZG = -125.75
def cases(f, M):
    W = sum(q[2] for q in M)*G0; mk = lambda: Case(f, M); vt = P['VT']; q100 = .5*1.225*(100/3.6)**2*1.2; Fp = q100*vt['c']*vt['bv']/1e6; gm = math.radians(vt['G']); O = {}
    nose = lambda c, T=45., Q=.8: c.add(('f', -30), (-94.75, 0, p['trZ']), (-T, 0, 0), (-Q*1e3, 0, 0))
    def tail(c, FR, FL):      # 판 법선력 (오른쪽, 왼쪽). + = 위로
        for s, F in ((1, FR), (-1, FL)):
            for w, k in ((.18, 40), (.4, 110), (.42, 240)): r = np.array([vt['TE']-.75*vt['c'], s*{40: 40, 110: 130, 240: 250}[k]*math.cos(gm), ZT+{40: 40, 110: 130, 240: 250}[k]*math.sin(gm)]); c.add(('v', s, k), r, (0, -s*F*w*math.sin(gm), F*w*math.cos(gm)))
        return c
    lift = {'앞 오른쪽': (1, -194.8), '앞 왼쪽': (-1, -194.8), '뒤 오른쪽': (1, 600.2), '뒤 왼쪽': (-1, 600.2)}; spin = {'앞 오른쪽': 1, '앞 왼쪽': -1, '뒤 오른쪽': -1, '뒤 왼쪽': 1}
    def hover(T):
        c = mk()
        for k, t in T.items(): s, x = lift[k]; c.add(('b', s, x), (x, s*YB, ZB+49), (0, 0, t), (0, 0, spin[k]*t*17.))      # 돌림힘 = 추력 x 0.017 m (P18x6.1 추정)
        return c
    # 꼬리 균형: 당김에서 꼬리 힘이 키놀이 평형을 맞춤
    xc = rigidbody(M, np.zeros(3), np.zeros(3))[1]; xw, xt = 193.8, vt['TE']-.75*vt['c']; n = 3.8; Lt = n*W*(xc[0]-xw)/(xt-xw)
    O['당김 3.8 g + 앞 모터'] = nose(tail(mk().wing(n*W-Lt), Lt/2/math.cos(gm), Lt/2/math.cos(gm)))
    O['참고: 날개가 다 듦, 관성 덜어줌 없음'] = None
    O['호버 100 % (4개 모두)'] = hover({k: F1 for k in lift})
    O['호버 한 모터만 100 % (나머지 55 % 호버)'] = hover({k: F1 if k == '앞 오른쪽' else W/4 for k in lift})
    Rz = 15.6*W; xl = (LEG[0][0], LEG[1][0]); wf = (xl[1]-xc[0])/(xl[1]-xl[0])
    def land(nz, ny):
        c = mk()
        for i, k in enumerate(XF):
            for s in (1, -1): w = (wf, 1-wf)[i]/2; c.add(('f', k), (xl[i], s*LEG[i][1], ZG), (0, ny*W*w, nz*W*w))
        return c
    O['하드 랜딩 15.6 g + 옆 2 g (고르게 = 나쁜 쪽)'] = land(15.6, 2.)
    O['V 꼬리 피치 100 km/h + 3.8 g'] = nose(tail(mk().wing(n*W+2*Fp*math.cos(gm)), -Fp, -Fp))      # 꼬리를 아래로 누름 + 관성도 아래로 = 나쁜 쪽 (손 계산과 같음)
    O['V 꼬리 요 100 km/h (옆미끄럼)'] = tail(mk().wing(W), -Fp, Fp)
    def foot(q):      # C.LAND 한 줄: (g, 앞뒤 마찰, 옆 마찰, 발, 눌림, 짐)
        ng, mx, my, ft, sl, pay = q; Mx = M+[(('f', 235), (202.5, 0, -22.), pay)] if pay else M; c = Case(f, Mx); ff = C.landfeet(q); Fz = ng*(W+pay*G0)/len(ff)
        for i, s in ff: c.add(('f', XF[i]), (LEG[i][0], s*121.5, ZG+sl), (C.landmx(q, i)*Fz, my*Fz, Fz))
        return c
    for k, q in {**C.LAND, **C.REAL}.items(): O[k] = foot(q)
    return {k: v.run() for k, v in O.items() if v is not None}, dict(W=W, 판힘N=Fp)
def hand_check(M):      # 손 계산과 같은 가정: 껍질 0, 붐 무게가 덜어 주지 않음, 몸통 반폭 52.5
    import spar_2m as SP; W = sum(q[2] for q in M); a = SP.calc(1000., W, 0., D=14., d=12., yo=905.4, n=3.8); f, _ = model(skin=False); m = [q for q in M if q[0][0] != 'b' and q[0][0] != 'w']; k = W/sum(q[2] for q in m); m = [(x, r, w*k) for x, r, w in m]; c = Case(f, m).wing(3.8*W*G0).run(); return a, c.stress(), c
def drop_sus(f, M, v, cv, kbump=400., T=.22, dt=1e-5, zeta=.03, nm_=240, slide=None, mu=0., roll=0., pitch=0., hist=None, KL=None):
    """KL = 다리 하나의 옆 단단함 N/mm (12-25: 땅과 발 사이에 직렬로 넣고 마찰을 암시적으로 풂 → 붙었다 미끄러짐이 부드럽게 이어짐. None = 예전 식, 느린 미끄러짐에서 마찰 방향이 걸음마다 뒤집힘). slide = (vx, vy) m/s 로 미끄러지며 닿음: 발마다 마찰 mu x 누르는 힘, 미끄러지는 반대쪽 (빠르기 30 mm/s 밑은 부드럽게 줄임). roll·pitch 도 = 땅이 그만큼 기울어 먼저 닿는 발이 생김 (roll +: -Y 쪽 먼저, pitch +: 뒤 먼저). 서스펜션 착지: 발마다 cv = legs2.suscurve (눌림 mm, 누를 때 N, 펴질 때 N, _). 다 눌린 뒤 = kbump N/mm (모서리 지붕 + 틀 휨, 추정). 휘는 모드 nm_ 개를 시간에 따라. 튐 = 발이 떨어질 때 온 기체가 위로 가는 빠르기로 오르는 높이."""
    import scipy.linalg as sl; X, Fu, Fd, _ = cv; N = len(f.X); Mm = np.zeros((6*N, 6*N)); hs = []
    for k, r, m in M: i = f.key[k]; d = np.array(r)-f.X[i]; H = np.zeros((3, 6)); H[:, :3] = np.eye(3); H[:, 3:] = -np.array([[0, -d[2], d[1]], [d[2], 0, -d[0]], [-d[1], d[0], 0]]); Mm[6*i:6*i+6, 6*i:6*i+6] += m*H.T@H
    Mm *= 1e-3; Mm += np.diag(np.tile([1e-7]*3+[1e-3]*3, N)); K = f.K.copy(); mt = sum(q[2] for q in M); ht = []; gap = []
    for i, k in enumerate(XF):
        for s in (1, -1):
            j = f.key[('f', k)]; d = np.array([LEG[i][0], s*LEG[i][1], ZG])-f.X[j]; gap.append(s*LEG[i][1]*math.tan(math.radians(roll))-LEG[i][0]*math.tan(math.radians(pitch)))
            for ax, L_ in ((2, hs), (0, ht), (1, ht)): h = np.zeros(6*N); e_ = np.eye(3)[ax]; h[6*j+ax] = 1; h[6*j+3:6*j+6] = np.cross(d, e_); L_.append(h)
    gap = np.array(gap); gap -= gap.min();      # 12-25: 모드 240개, 1e-5 초 (400개와 6 % 안에서 같음. 816개 전부는 가벼운 마디의 가짜 떨림). 60개로 자르면 발에 준 힘이 코·꼬리까지 번져 코 휨이 최대 2.3배 크게, 몸통 비틀림은 절반으로 나왔음
    j = f.key[('f', 182.6)]; K[range(6*j, 6*j+6), range(6*j, 6*j+6)] += [1e-3, 1e-3, 1e-3, 1e4, 1e4, 1e4]      # 떠다님 막기 (아주 약함. 12-25: 옆 1 → 0.001 N/mm, 3 m/s 로 48 mm 미끄러지면 48 N 을 보태고 있었음)
    w2, V = sl.eigh(K, Mm, subset_by_index=[0, nm_-1]); w = np.sqrt(np.maximum(w2, 1e-6)); e = np.zeros(6*N); e[2::6] = 1; pe = V.T@Mm@e; qd = pe*(-v*1e3); q = np.zeros(nm_); Fg = pe*(-G0*1e3); P_ = np.array([V.T@h for h in hs]); T_ = np.array([V.T@h for h in ht]).reshape(4, 2, -1)
    if slide:
        for ax in (0, 1): e = np.zeros(6*N); e[ax::6] = 1; qd = qd+V.T@Mm@e*slide[ax]*1e3
    def force(x, xd): n = np.interp(x, X, Fu); d = np.interp(x, X, Fd); return (d+(n-d)*.5*(1+np.tanh(xd/30.)))*np.clip(x/.3, 0, 1)+np.maximum(x-X[-1], 0)*kbump
    wd = w*np.sqrt(1-zeta**2); ex = np.exp(-zeta*w*dt); cs, sn = np.cos(wd*dt), np.sin(wd*dt); Fs, xs, Q = [], [], []; up = False
    dl, FR = np.zeros((4, 2)), np.zeros((4, 2))
    for i in range(int(T/dt)):
        x, xd = -(P_@q)-gap, -(P_@qd); fc = np.where(x > 0, force(np.maximum(x, 0), xd), 0); Fs.append((fc.sum(), fc.max())); xs.append(x.max()); R = Fg+P_.T@fc
        if slide and KL:
            lim = mu*fc; dl = dl+dt*(T_@qd); dl = dl/(1+dt*KL/np.maximum(lim/30., 1e-9))[:, None]; r_ = np.hypot(dl[:, 0], dl[:, 1])*KL; dl = dl*np.minimum(1, lim/np.maximum(r_, 1e-9))[:, None]; FR = KL*dl; R = R-np.einsum('ij,ijk->k', FR, T_)
        elif slide: vt = T_@qd; R = R-np.einsum('i,ij,ijk->k', mu*fc, vt/np.maximum(np.hypot(vt[:, 0], vt[:, 1]), 30.)[:, None], T_)
        qs = R/np.maximum(w, 1e-3)**2; a = q-qs; b = (qd+zeta*w*a)/wd; q = qs+ex*(a*cs+b*sn); qd = ex*((b*wd-zeta*w*a)*cs-(a*wd+zeta*w*b)*sn)
        if i % 40 == 0: Q.append(q.copy())
        if hist is not None and i % 20 == 0: hist.append((i*dt, q.copy(), R-w2*q-2*zeta*w*qd, fc.copy(), FR.copy() if slide and KL else (mu*fc[:, None]*vt/np.maximum(np.hypot(vt[:, 0], vt[:, 1]), 30.)[:, None]) if slide else np.zeros((4, 2))))      # 순간 하중 (snap_land) 용
        if i*dt > .02 and fc.max() <= 0 and (gap.max() == 0 or i*dt > .08): up = True; break
    if hist is not None: hist.insert(0, V)
    pk = {}
    for q_ in Q:
        for (a, b, s_, m, nm), (fa, fb) in zip(f.el, f.forces(V@q_)):
            if '껍질' in nm: continue
            for n_, e_ in ((a, fa), (b, fb)):
                if nm.startswith('안쪽 스파') and abs(f.X[n_][1]) < 40: continue
                sv = abs(e_[0])/s_['A']+math.hypot(e_[4], e_[5])*s_['D']/2/s_['I']
                if sv > pk.get(nm, (0,))[0]: pk[nm] = (round(float(sv), 1), [round(x) for x in f.X[n_]])
    Fs = np.array(Fs); vb = float(pe@qd)/mt; sp = pk['안쪽 스파 Ø20/18'][0]
    return dict(kmh=round(v*3.6, 1), 땅반력_최대_g=round(float(Fs[:, 0].max())/mt/G0, 1), 발하나_최대N=round(float(Fs[:, 1].max())), 눌림mm=round(float(max(xs)), 1), 다눌림=bool(max(xs) > X[-1]), 스파안전율=round(200/sp, 2), 튐mm=round(max(vb, 0)**2/2/G0*1e3) if up else '안 뜸', 관=pk)
def drop(f, M, v=2.0, stop=.030, zeta=.03, T=.16, n=1600):
    """착지를 시간에 따라: 온 기체가 v m/s 로 떨어져 다리 스프링 (고른 기체라면 stop m 에서 멈추는 단단함 k = m v2/stop2) 에 닿음. 중력 1 g, 날개 양력 0. 휘는 모드로 풀어 관마다 시간 최대 응력."""
    N = len(f.X); Mm = np.zeros((6*N, 6*N)); I0 = 1e-3*np.eye(3)
    for k, r, m in M:
        i = f.key[k]; d = np.array(r)-f.X[i]; H = np.zeros((3, 6)); H[:, :3] = np.eye(3); H[:, 3:] = -np.array([[0, -d[2], d[1]], [d[2], 0, -d[0]], [-d[1], d[0], 0]]); Mm[6*i:6*i+6, 6*i:6*i+6] += m*H.T@H
    Mm *= 1e-3; Mm += np.diag(np.tile([1e-7]*3+[1e-3]*3, N)); K = f.K.copy(); mt = sum(q[2] for q in M); kg = mt*v*v/stop**2/1e3; xc = sum(q[2]*q[1][0] for q in M)/mt; xl = (LEG[0][0], LEG[1][0]); wf = (xl[1]-xc)/(xl[1]-xl[0]); B = []      # 단위 N mm s, 무게 t (kg/1000)
    for i, k in enumerate(XF):
        for s in (1, -1):
            j = f.key[('f', k)]; d = np.array([xl[i], s*LEG[i][1], ZG])-f.X[j]; h = np.zeros(6*N); h[6*j+2] = 1; h[6*j+3:6*j+6] = np.cross(d, [0, 0, 1.]); w = kg*(wf, 1-wf)[i]/2; K += w*np.outer(h, h); B.append((h, w))
    # 옆·앞뒤 미끄럼 막기용 아주 약한 스프링
    j = f.key[('f', 182.6)]; K[6*j, 6*j] += 1; K[6*j+1, 6*j+1] += 1; K[6*j+5, 6*j+5] += 1e4
    import scipy.linalg as sl; w2, V = sl.eigh(K, Mm, subset_by_index=[0, 79]); w = np.sqrt(np.maximum(w2, 1.)); e = np.zeros(6*N); e[2::6] = 1; q0v = V.T@Mm@e*(-v*1e3); Fg = V.T@Mm@e*(-G0*1e3); t = np.linspace(0, T, n)[:, None]; wd = w*np.sqrt(1-zeta**2); qs = Fg/w**2; ex = np.exp(-zeta*w*t); q = qs+ex*(-qs*np.cos(wd*t)+(q0v-zeta*w*qs)/wd*np.sin(wd*t))
    fc = sum(np.maximum(0, -(q@(V.T@h))*k) for h, k in B); lift = np.where((fc <= 0) & (np.arange(n) > 20))[0]; end = lift[0] if len(lift) else n; out = {}; pk = {}
    for i in range(1, end, 4):
        u = V@q[i]; E = f.forces(u)
        for (a, b, s_, m, nm), (fa, fb) in zip(f.el, E):
            if '껍질' in nm: continue
            for n_, e_ in ((a, fa), (b, fb)):
                if nm.startswith('안쪽 스파') and abs(f.X[n_][1]) < 40: continue
                sv = abs(e_[0])/s_['A']+math.hypot(e_[4], e_[5])*s_['D']/2/s_['I']
                if sv > pk.get(nm, (0,))[0]: pk[nm] = (round(float(sv), 1), [round(x) for x in f.X[n_]], round(1e3*float(t[i, 0]), 1), round(math.hypot(e_[4], e_[5])/1e3, 2)); out[nm] = u
    acc = {}
    A_ = np.gradient(np.gradient(q, t[:, 0], axis=0), t[:, 0], axis=0)
    for nm, key in (('몸통 가운데', ('f', 235)), ('날개 끝', ('w', 1000)), ('붐', ('hub', 1)), ('앞 모터 끝', ('b', 1, -194.8))): a = A_[:end]@V[6*f.key[key]+2]; acc[nm] = round(float(np.abs(a[2:]).max()/1e3/G0), 1)
    return dict(땅반력_최대_g=round(float(fc[:end].max()/mt/G0), 1), 닿은시간ms=round(1e3*float(t[end-1, 0]), 1), 최대가속도_g=acc, 고유진동수Hz=[round(float(x)/2/PI, 1) for x in w[3:14]], 관=pk), out
if __name__ == '__main__':
    f, S = model(); M = masses(f); mt, cg, *_ = rigidbody(M, np.zeros(3), np.zeros(3)); print('무게', round(mt, 3), '무게중심 (코끝에서)', round(cg[0]+N0, 1), cg.round(1)); hc = hand_check(M); print('손', {k: hc[0][k] for k in ('안쪽관MPa', '바깥관MPa', 'Al봉MPa', '끝처짐mm')}); print('같은 가정 유한요소', hc[1])
    O, info = cases(f, M); R = {}
    for k, c in O.items():
        U = c.u.reshape(-1, 6); tip = U[f.key[('w', 1000)]][2]; print('\n'+k, 'a', c.a.round(1), 'al', c.al.round(4), '받침 반력 N', round(c.react, 4)); st = c.stress(); print(st)
        jm = {(s, kk): None for s in (1, -1) for kk in (0, 1)}
        for (a, b, q, m, nm), (fa, fb) in zip(f.el, c.E):
            for n_, e in ((a, fa), (b, fb)):
                key = [kk for kk, v in f.key.items() if v == n_][0]
                if key[0] == 'b' and key[2] in (18.75, 399.25, 131, 315) and '안쪽' in nm: jm[(key[1], key[2])] = round(math.hypot(e[4], e[5])/1e3, 2)
        jm = {f'{a}/{b}': v for (a, b), v in jm.items() if v is not None}; print('붐 굽힘 Nm (자리)', jm)
        R[k] = dict(가속도_g=(c.a/G0).round(2).tolist(), 각가속도=c.al.round(4).tolist(), 받침반력N=round(c.react, 4), 날개끝처짐mm=round(float(tip-U[f.key[('w', 0)]][2]), 1), 관=st, 붐굽힘Nm=jm)
    import legs2 as L2; EV = {}
    for nm_, mg, ms, ring in (('미끄럼 없음', 0., .2, 8.), ('미끄럼 없음, O링 마찰 거의 없음', 0., .1, 2.), ('끌리며 (땅 마찰 0.4)', .4, .2, 8.), ('끌리며 (땅 마찰 0.7)', .7, .2, 8.), ('끌리며, 뻑뻑 (땅 0.7, 관 0.25)', .7, .25, 8.)):
        for pay in (0., .5):      # 짐 500 g = 배 밑 가운데에 묶인 무게
            for v in (1., 1.39, 2., 2.13): q_ = EV[f'{nm_}, {v*3.6:.1f} km/h'+(', 짐 500 g' if pay else '')] = drop_sus(f, M+[(('f', 235), (202.5, 0, -22.), pay)] if pay else M, v, L2.suscurve(mg, ms, ring)); print('서스펜션', nm_, '짐 500 g' if pay else '', {a_: b_ for a_, b_ in q_.items() if a_ != '관'})
    R['착지 (서스펜션, 시간에 따라)'] = dict(가속도_g=None, 스프링=L2.SPR, 구조=L2.SUS, 속관=dict(SLEEVE), 경우=EV)
    dr, du = drop(f, M); print('착지 시간 계산', json.dumps(dr, ensure_ascii=False)); R['하드 랜딩 2 m/s (시간에 따라 휘는 것까지)'] = dr
    for v in (1.0, 1.5): dv, _ = drop(f, M, v=v); R[f'하드 랜딩 {v} m/s (시간에 따라)'] = dv; print(v, 'm/s 안쪽 스파', dv['관']['안쪽 스파 Ø20/18'], dv['땅반력_최대_g'])
    json.dump(C.clean(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), git=P['git'], 뜻=__doc__, 무게kg=round(mt, 3), 무게중심_코끝=round(cg[0]+N0, 1), 하중=info, 손계산과_비교=dict(손=hc[0], 같은가정_유한요소=hc[1]), 경우=R)), open(C.ROOT/'results_2m/fea_global.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
    pickle.dump(dict(cases={k: dict(a=c.a, al=c.al, c=c.c, L=c.L, link=c.link, E=c.E, extra=c.M[len(M):]) for k, c in O.items()}, el=[(a, b, nm) for a, b, _, _, nm in f.el], masses=M, X=f.X, key=f.key, u={k: c.u for k, c in O.items()}, drop=du), open(C.WORK/'global.pkl', 'wb'))
