"""다리 + 배 밑 짐 자리. python tools/legs2.py [결과 json] = 자리·강도·짐 계산
12-24 밤 (사용자: "다리 이전 모양으로, 그게 이쁜데", "스펀지말고 고무"): 예전처럼 둥글고 가늘어지는 다리 4개가 X 자로 벌어짐. 받침은 작게 (둥근 모서리), 가운데 짐 자리는 그대로.
모양 = 거리 함수 (타원 단면 다리 + 둥근 받침 + 둥근 발) 를 매끈하게 이어 붙임. 좌우 다리 축이 한 평면 (앞뒤로 기운) 안에 있음 → 그 평면을 눕혀 한 덩어리로 뽑음: 굽힘 힘이 필라멘트 방향.
고정 (한 벌에 나사 4개): 가운데 쪽 2개 M3x12 → 타공판 인서트, 바깥 2개 M3x16 → 몸통 바닥을 뚫고 안쪽 받침 (35, 너트 묻음, 에폭시).
발: 나사식 고무발 Ø25 x 15 (쇠와셔 든 것), M3x12 → 다리 끝 인서트. 땅 높이는 예전 그대로.
타공판 06: 장착 나사 머리를 접시 (M3x16) 로 묻어 배 밑이 평평. 34 = 짐판 (타공판에 M3x10 4개).
좌표 = make_v3 (페이지 mm, x 뒤로, z 0 = 배 밑, 땅 -125.75)."""
import sys, json, math, functools, pathlib, datetime, numpy as np, trimesh, manifold3d as m3
from shapely.geometry import Point, box as sbox
from shapely.ops import unary_union
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M
ZG, FY = -125.75, 121.5
RUB = dict(D=25., d2=20., h=15., hole=5.1, rec=11.); ZF = ZG+RUB['h']      # 고무발: 윗지름 (다리 쪽), 아랫지름, 높이, 나사 구멍, 머리 자리 지름 (추정) / ZF = 다리 끝 밑면 z
GR = {'06': 58.7, '07': 102.9, '08': 107.3, '34': 29.5, '35F': 11.6, '35R': 12.9, 'foam': 7., 'bolt': 6.}      # 3mf 순무게 g
LEG = dict(front=dict(limb=(88., 118.), pad=(88., 143.5), foot=94., root=124., rows=(137.5,), tb=103., sg=1), rear=dict(limb=(296., 326.), pad=(261.5, 326.), foot=320., root=290., rows=(267.5,), tb=311., sg=-1))      # limb = 몸통 바닥에 닿는 x, root / foot = 다리 축 위·아래 끝 x (X 자로 벌어짐)
TB, TOP = 14.0, -.1                                   # 받침 두께, 윗면 z
SH = dict(y0=27., z0=-9., a=(18., 12.), b=(9.5, 7.), k=11., kf=11., rp=14., re=6., draft=.22, fr=11.8, fh=5.)      # 다리 뿌리 y·z, 타원 반지름 (앞뒤 / 두께, 뿌리→끝), 이음 매끈함, 받침 귀 둥글기·모서리·기울기, 발 원판 반지름·높이
YS, HB, D, CB = 10.0, 44.0, 3.4, 6.5                  # 나사 y, 막대 반폭, 나사 구멍, 머리 자리
YB, BR = 37.0, dict(front=(89., 113.5), rear=(301., 325.), y=25.5, z=18.5, w=12.3, nut=5.7)      # 막대 볼트 y / 안쪽 받침 35: x 범위, 안쪽 y, 꼭대기 z, 바닥 두께 (몸통 겉에서), 옆 두께, 너트 자리
SEAT = 6.5                                            # 머리 밑 두께: M3x12 = 받침 6.5 + 타공판 5.5
MOUNT = [(157.5, 30.), (157.5, -30.), (247.5, 30.), (247.5, -30.)]
FREE = dict(x=(143.5, 261.5), y=37.5)                   # 빈 자리 (받침 사이)
PP = dict(x=(156., 249.), hy=37., t=4.0, z=-.3, bolt=[(167.5, 30.), (167.5, -30.), (237.5, 30.), (237.5, -30.)])      # 짐판
def smin(a, b, k): h = np.maximum(k-np.abs(a-b), 0)/k; return np.minimum(a, b)-h*h*k/4
def axis(k): q = LEG[k]; return np.array([q['root'], SH['y0'], SH['z0']]), np.array([q['foot'], FY-2, ZF+SH['b'][1]+1])
def pnorm(k): A, B = axis(k); n = np.cross(B-A, [0, 1., 0]); n /= np.linalg.norm(n); return n if n[0]*LEG[k]['sg'] > 0 else -n      # 다리 평면의 법선 (짐 자리 쪽) = 층 방향
def field(k, X, Y, Z):      # 거리 함수 (안 = 음수), y >= 0 한쪽만 계산 (좌우 대칭)
    q = LEG[k]; A, B = axis(k); L = np.linalg.norm(B-A); e = (B-A)/L; n = pnorm(k); w = np.cross(n, e); P = np.stack([X, np.abs(Y), Z], -1)-A; u = np.clip(P@e, 0, L); d = P-u[..., None]*e; t = u/L; S = SH
    a, b = (v[0]+(v[1]-v[0])*t for v in (S['a'], S['b'])); pn, pw, pe = d@n, d@w, d@e; k0 = np.sqrt((pn/a)**2+(pw/b)**2+(pe/b)**2); k1 = np.sqrt((pn/a**2)**2+(pw/b**2)**2+(pe/b**2)**2); f = np.where(k0 < 1e-6, -b, k0*(k0-1)/np.maximum(k1, 1e-9))
    c = (q['pad'][0]+q['pad'][1])/2; hx, r = (q['pad'][1]-q['pad'][0])/2, S['rp']; g = np.maximum(-(Z+0.), 0)*S['draft']; sd = lambda hx, hy: (lambda qx, qy: np.hypot(np.maximum(qx, 0), np.maximum(qy, 0))+np.minimum(np.maximum(qx, qy), 0)-r)(np.abs(X-c)-hx+r+g, np.abs(Y)-hy+r+g)
    p2, pz = sd(hx, HB)+S['re'], np.maximum(-TB-Z, Z-12)+S['re']; pad = np.hypot(np.maximum(p2, 0), np.maximum(pz, 0))+np.minimum(np.maximum(p2, pz), 0)-S['re']
    rr = np.hypot(X-q['foot'], np.abs(Y)-FY); e_ = 3.; d2, dz = rr-S['fr']+e_, np.maximum(ZF-3-Z, Z-ZF-S['fh'])+e_; ft = np.hypot(np.maximum(d2, 0), np.maximum(dz, 0))+np.minimum(np.maximum(d2, dz), 0)-e_
    return smin(smin(f, pad, S['k']), ft, S['kf'])
@functools.lru_cache(None)
def raw(k, h=.8):
    from skimage.measure import marching_cubes
    q = LEG[k]; lo = np.array([min(q['pad'][0], q['foot']-13)-9, -FY-23, ZF-10]); hi = np.array([max(q['pad'][1], q['foot']+13)+9, FY+23, 22]); N = np.ceil((hi-lo)/h/2).astype(int)*2+1; ax = [np.linspace(l, l+h*(n-1), n) for l, n in zip(lo, N)]; ax[1] = ax[1]-ax[1].mean(); V = np.stack([field(k, *np.meshgrid([x], ax[1], ax[2], indexing='ij'))[0] for x in ax[0]]); v, f, _, _ = marching_cubes(V.astype(np.float32), 0., spacing=(h,)*3); v = v+[ax[0][0], ax[1][0], ax[2][0]]
    m = m3.Manifold(m3.Mesh(v.astype(np.float32), f[:, ::-1].astype(np.uint32))); m = m if m.volume() > 0 else m3.Manifold(m3.Mesh(v.astype(np.float32), f.astype(np.uint32))); assert m.status() == m3.Error.NoError and m.volume() > 0; return m.simplify(.02)
def leg(k, body):
    """다리 한 벌 (비행기 자리). body = 몸통 (윗면을 배 밑 곡면에 0.1 띄워 맞춤)."""
    q = LEG[k]; a, b = q['pad']; m = raw(k) ^ M.box(0, 420, -200, 200, ZF, 6); m = m-M.box(143.5, 261.5, -60, 60, ZG, 20); near = body ^ M.box(a-2, b+2, -60, 60, -1, 12)
    m -= M.add(M.box(114, 292, -60, 60, TOP, 20), near.translate([0, 0, -.1]), *[M.box(p0, p1, -60, 60, 2.0, 20) for p0, p1 in ((0, 114.1), (291.9, 420))])
    m = max(m.decompose(), key=lambda t: t.volume()); xs = [(x, s*YS) for x in q['rows'] for s in (1, -1)]+[(q['tb'], s*YB) for s in (1, -1)]
    for x, y in xs: m -= M.cyl((x, y, -40), (x, y, 6), D)+M.cyl((x, y, -40), (x, y, TOP-SEAT), CB)
    return m-M.add(*[M.cyl((q['foot'], s*FY, ZF-1), (q['foot'], s*FY, ZF+FINS), M.D_INS) for s in (1, -1)])
FINS = 9.0      # 발 인서트 구멍 깊이 (M3 인서트 5.7 + 나사 끝)
def rubber(k, s): x, y = LEG[k]['foot'], s*FY; r = RUB; return m3.Manifold.cylinder(r['h'], r['d2']/2, r['D']/2, 64).translate([x, y, ZG])-M.cyl((x, y, ZG-1), (x, y, ZG+7), r['rec'])-M.cyl((x, y, ZG), (x, y, ZF+1), r['hole'])      # 고무발 (머리 자리 깊이 7 = 추정)
def inner(p, k, s, body, ring):
    """35 안쪽 받침: 몸통 바닥 모서리 안쪽에 맞춘 ㄴ 조각 (옆벽으로 꺾여 올라감), 너트 M3 을 위에서 묻음. body, ring = 몸통, 이음고리 1-2."""
    a, b = BR[k]; big = M.loft(p, 2.6, a, b); reg = M.box(a, b, BR['y'], 70, -5, BR['z']); r = big ^ reg; r -= M.loft(p, BR['w'], a-1, b+1) ^ M.box(a-1, b+1, -80, 80, -5, 60); r = r if s > 0 else M.mir(r)
    out = body+ring; r -= M.add(*[out.translate([0, dy, dz]) for dy, dz in ((0, 0), (0, .15), (-s*.15, 0), (-s*.1, .1))], *[ring.translate([0, dy, dz]) for dy, dz in ((0, -.3), (s*.3, 0), (s*.2, -.2), (s*.3, -.3))]); r -= M.box(80, 97, -28.5, 28.5, -10, 60) if k == 'front' else m3.Manifold(); r = max(r.decompose(), key=lambda t: t.volume()); x = LEG[k]['tb']      # 앞: 배터리 끈 (x 76~96, y 27.2 까지) 비킴
    nut = m3.Manifold.cylinder(30, BR['nut']/math.sqrt(3), BR['nut']/math.sqrt(3), 6).rotate([0, 0, 30]).translate([x, s*YB, NZ]); return r-M.cyl((x, s*YB, -20), (x, s*YB, 60), D)-nut
NZ = TOP-SEAT+16-2.4-.3      # 너트 앉는 z: M3x16 끝이 너트를 0.3 넘게
def bolt(k, s): x = LEG[k]['tb']; z = TOP-SEAT; return M.cyl((x, s*YB, z), (x, s*YB, z+16), 3)+M.cyl((x, s*YB, z-3), (x, s*YB, z), 5.5)
def plate_mod(pl):      # 타공판: 장착 구멍 접시 자리 (머리 Ø6 + 여유)
    z0 = pl.bounding_box()[2]
    for x, y in MOUNT: pl -= m3.Manifold.cylinder(2.0, 3.35, 1.7, 48).translate([x, y, z0-.01])+m3.Manifold.cylinder(1, 3.35, 3.35, 48).translate([x, y, z0-1])
    return pl
def payload_plate():
    """34 짐판: 자리 z -0.3 (타공판 밑면에 닿게 조임). 네 귀 = 타공판에 거는 구멍 (밑에서 접시 M3x10), 가운데 = 10 mm 격자 Ø3.4 (윗면에 접시 자리, 물건 나사는 위에서 넣고 밑에서 너트), 정가운데 Ø6.6 = 카메라 1/4 인치."""
    x0, x1 = PP['x']; hy, t, z = PP['hy'], PP['t'], PP['z']; cx = (x0+x1)/2; r = 4
    m = m3.Manifold.batch_hull([M.cyl((x, y, z-t), (x, y, z), 2*r) for x in (x0+r, x1-r) for y in (hy-r, -hy+r)]); cone = lambda x, y, up: (m3.Manifold.cylinder(2.0, 1.7, 3.35, 48).translate([x, y, z-1.99]) if up else m3.Manifold.cylinder(2.0, 3.35, 1.7, 48).translate([x, y, z-t-.01]))
    cut = [M.cyl((x, y, z-t-1), (x, y, z+1), D)+cone(x, y, 0) for x, y in PP['bolt']]; H = []
    for i in range(-4, 5):
        for j in range(-3, 4):
            x, y = cx+10*i, 10*j
            if (i, j) == (0, 0) or min(math.hypot(x-a, y-b) for a, b in PP['bolt']) < 9: continue
            H.append((x, y)); cut.append(M.cyl((x, y, z-t-1), (x, y, z+1), D)+cone(x, y, 1))
    cut.append(M.cyl((cx, 0, z-t-1), (cx, 0, z+1), 6.6)); return m-M.add(*cut), H
def place(k, t):      # 저장된 STL (lay 자세) -> 비행기 자리. 자리는 발 바깥 끝·좌우 대칭·다리 끝 밑면으로 정함
    t = t.copy(); t.vertices = t.vertices@LAY(k); b = t.bounds; q = LEG[k]; o = raw(k).bounding_box(); fx = o[0] if q['sg'] > 0 else o[3]
    t.apply_translation([fx-(b[0][0] if q['sg'] > 0 else b[1][0]), -(b[0][1]+b[1][1])/2, ZF-b[0][2]]); return t
def placein(p, k, s, t):
    t = t.copy(); t.vertices = t.vertices@np.array(M.UP_X, float); q = inner_ref(p, k, s); t.apply_translation(np.array(q[:3])-t.bounds[0]); return t
_REF = {}
def inner_ref(p, k, s):
    if not _REF:
        FP, COL = M.fuselage(p, M.SRC)[:2]; b = M.add(*FP); _REF.update({(i, j): inner(p, i, j, b, COL[0]).bounding_box() for i in ('front', 'rear') for j in (1, -1)})
    return _REF[k, s]
def placed(dst=None):
    """저장된 STL 06·07·08·34 를 비행기 자리로: [(이름, 메시)]."""
    import legs_place as LP, v3_params; p = v3_params.read(); d = LP.page(); T, _ = LP.kabsch(*d['plate']); L = lambda n: trimesh.load(pathlib.Path(dst or M.OUT)/n); a = L(F06); a.apply_transform(T); c = L(F34); c.apply_translation([PP['x'][0], -PP['hy'], PP['z']-PP['t']])
    return [('타공판', a), ('다리 앞 한 벌', place('front', L(F07))), ('다리 뒤 한 벌', place('rear', L(F08))), ('짐판', c)]+[(f'다리 안쪽 받침 {KO[k]} {KO[s]}', placein(p, k, s, L(F35.format(KO[k], KO[s])))) for k in ('front', 'rear') for s in (1, -1)]
ENV = dict(top=(147., 258., PP['z']-PP['t'], -19.), low=(141., 273., -19., -95.), y=100.)      # 짐이 들어갈 자리: 받침 사이 (위) / 다리 사이 (아래). 바닥 95 = 땅에서 30 mm
def free(): (a, b, z1, z0), (c, d, w1, w0) = ENV['top'], ENV['low']; y = ENV['y']; return M.add(M.box(a, b, -y, y, z0-.01, z1), M.box(c, d, -y, y, w0, w1))
def LAY(k):      # 출력 자세 (행 = 출력 축): 다리 평면의 짐 자리 쪽이 바닥, 평면에서 45도 돌림 (침대 안)
    z = -pnorm(k); x = np.array([0, 1., 0]); R = np.stack([x, np.cross(z, x), z]); c = math.sqrt(.5); return np.array([[c, -c, 0], [c, c, 0], [0, 0, 1.]])@R
def lay(m, k): t = M.tm(m); t.vertices = t.vertices@LAY(k).T; t.vertices -= t.bounds[0]; return t
def layin(m): t = M.tm(m); t.vertices = t.vertices@np.array(M.UP_X, float).T; t.vertices -= t.bounds[0]; return t      # 앞 면이 바닥
F06, F07, F08, F34, F35 = '06_타공판_x0.75.stl', '07_다리_앞_한벌_PLA.stl', '08_다리_뒤_한벌_PLA.stl', '34_짐판_PLA.stl', '35_다리안쪽받침_{}_{}_PLA.stl'
KO = {'front': '앞', 'rear': '뒤', 1: '오른쪽', -1: '왼쪽'}
def bodyof(p):
    FP = M.fuselage(p, M.SRC)[0]; return M.add(*FP)
def make(p, body=None, ring=None):
    """비행기 자리: {'plate','front','rear','payload', 'in_front_1' ...}."""
    if ring is None: ring = M.fuselage(p, M.SRC)[1][0]
    import legs_place as LP; d = LP.page(); body = body or bodyof(p); T, _ = LP.kabsch(*d['plate']); t = trimesh.load(next(M.SRC.glob('06_*'))); t = M.tm(M.add(*[M.man(c) for c in t.split(only_watertight=False) if abs(c.volume) > 1])); t.apply_transform(T)
    return dict(plate=plate_mod(M.man(t)), front=leg('front', body), rear=leg('rear', body), payload=payload_plate()[0], **{f'in_{k}_{s}': inner(p, k, s, body, ring) for k in ('front', 'rear') for s in (1, -1)}), T
def save_all(dst, p, body=None, ring=None):
    q, T = make(p, body, ring); dst = pathlib.Path(dst); t = M.tm(q['plate']); t.apply_transform(np.linalg.inv(T)); pp = M.tm(q['payload']); pp.vertices -= pp.bounds[0]
    for n, g in ((F06, t), (F07, lay(q['front'], 'front')), (F08, lay(q['rear'], 'rear')), (F34, pp), *[(F35.format(KO[k], KO[s]), layin(q[f'in_{k}_{s}'])) for k in ('front', 'rear') for s in (1, -1)]):
        for k in (0, 1e-3, 3e-3, 1e-2, 2e-2):      # 저장했다 다시 읽어도 닫혀 있게 (STL 반올림)
            h = M._tm(M.man(g).simplify(k)) if k else g; h.export(dst/n); q_ = trimesh.load(dst/n)
            if q_.is_watertight and q_.is_winding_consistent and q_.body_count == 1 and q_.volume > 0: break
        else: raise SystemExit('나쁜 메시 '+n)
        g = q_; print(n, g.extents.round(1), round(g.volume/1000, 2), 'cm3')
    return q
# ---- 강도 (손 계산)
WALL, NFILL = 2.2, .15      # 벽 5줄 = 2.2 mm, 채움은 힘을 안 받는다고 봄
def secprop(t, c):      # 다리 단면 (두께 t = yz 평면, 폭 c = x, 앞뒤 45도 깎음) 껍질: (강한 넓이, Z 얇은 쪽, Z 넓은 쪽)
    b = min(BEV, t/2-.5); o = sbox(-c/2, -t/2, c/2, t/2); from shapely.geometry import Polygon
    o = Polygon([(-c/2+b, -t/2), (c/2-b, -t/2), (c/2, -t/2+b), (c/2, t/2-b), (c/2-b, t/2), (-c/2+b, t/2), (-c/2, t/2-b), (-c/2, -t/2+b)]); i = o.buffer(-WALL); s = o.difference(i)
    import tail_socket as TS; pr = TS.prop(s); ys = np.array([[y, z] for g in getattr(s, 'geoms', [s]) for y, z in g.exterior.coords]); f = lambda ax: sum(_I(g, ax) for g in [o])-(_I(i, ax) if not i.is_empty else 0)
    return s.area, f(1)/(t/2), f(0)/(c/2)
def _I(g, ax):      # 원점 둘레 2차 모멘트 (좌표 ax 의 제곱)
    P = np.array(g.exterior.coords); x, y = P[:, 0], P[:, 1]; cr = x[:-1]*y[1:]-x[1:]*y[:-1]; v = P[:, ax]; return abs((cr*(v[:-1]**2+v[:-1]*v[1:]+v[1:]**2)).sum()/12)
def strength(m=6.6):
    g = 9.80665; XY, ZL, KT = 45., 20., 1.3; INS = 400.; n_hard = 15.6; out = {}; mu = .4
    cases = {'네 발, 하드 랜딩 꼭대기 15.6 g': dict(F=m*g*n_hard/4), '네 발 15.6 g + 앞으로 끌림 0.4': dict(F=m*g*n_hard/4, drag=mu), '한 발 3 g': dict(F=m*g*3, one=True), '한 발 3 g + 옆 끌림 0.4 (바깥쪽)': dict(F=m*g*3, one=True, side=mu)}
    c = LEG['front']['limb'][1]-LEG['front']['limb'][0]
    for n, q in cases.items():
        F = q['F']; r = {}; S = q.get('side', 0)*F; best = 0
        for u in np.linspace(0, .93, 20):      # 뿌리 (0) → 발목 (1). 발 힘은 땅 (ZG) 에서
            y, z = 35+u*(FY-38), -11+u*(ZF+18); t = 2*(RT+u*(RF-RT)); A, Z1, Z2 = secprop(t, c); M1 = F*(FY-y)+S*(z-ZG); M2 = q.get('drag', 0)*F*(z-ZG)
            if y < HB: continue
            best = max(best, (M1/Z1+M2/Z2)*(KT if y < 60 else 1)+F/A)
        r['다리 굽힘 MPa'] = round(best, 1); r['다리 안전율 (45 MPa)'] = round(XY/best, 1)
        a = FOAM['y']/2-RF-2; r['발판 안전율'] = round(XY/(F*(a/FOAM['y'])*a/2/(FOAM['x']*FOAM['th']**2/6)), 1)
        Mb = F*(FY-HB)+S*(-ZG); t_ = BAR+TOP; Zf = lambda b, t: (b*t**3-(b-2*WALL)*(t-2*WALL)**3)/12/(t/2); s1 = Mb/Zf(c, t_); arm = HB+YB; tb_ = 11+RT-.1; s2 = (Mb*(2*YB)/arm if q.get('one') else Mb)/(Zf(c, tb_)-CB*tb_*tb_/6*.7)*KT      # 구멍 자리는 다리 뿌리라 더 두꺼움
        r['가로 막대 안전율 (45 MPa)'] = round(XY/s1, 1); r['가로 막대 볼트 구멍 자리 안전율 (집중 1.3)'] = round(XY/s2, 1); t_ = TB+TOP
        if q.get('one'):      # 반대쪽 막대 볼트 하나가 다 잡는다고 봄 (귀 나사 몫 0 = 나쁜 쪽). 축 = 몸통 옆 모서리 y 44
            T = Mb/arm; r['막대 볼트 당김 N'] = round(T); r['볼트 안전율 (M3 8.8, 2900 N)'] = round(2900/T, 1); r['너트 밑 PLA 눌림 안전율 (55 MPa)'] = round(55/(T/(26.2-9.1)), 1)
            w = BR['front'][1]-BR['front'][0]; Tl = NZ-3.9; r['너트 밑 살 뚫림 안전율 (전단 20 MPa)'] = round(20/(T/(math.pi*5.7*Tl)), 1); hb = 52.4; R1 = T*(hb+YB)/(2*hb); l0 = hb-YB
            r['받침 + 몸통 굽힘 안전율 (받침만, 폭 24, 구멍 뺌, 두께 8, 집중 1.3)'] = round(XY/(R1*l0*KT/((w-BR['nut'])*8.0**2/6)), 1)      # 양 옆벽에 걸친 보 (고정 0 = 나쁜 쪽)
            A = w*(YB+7-BR['y']+18); r['받침 접착 안전율 (당김 5 MPa, 절반만 붙음, 집중 2배)'] = round(5*.5/(2*T/A), 1)
        if q.get('drag'):      # 앞으로 가며 닿음 (발이 뒤로 끌림): 뒤 다리는 뒤 모서리가 축, 앞 다리는 귀 끝이 축
            for k, pv in (('뒤', 326.), ('앞', 143.5)):
                L = LEG['rear' if k == '뒤' else 'front']; Mx = 2*F*(q['drag']*-ZG+(L['foot']-pv)) if k == '뒤' else 2*F*(q['drag']*-ZG-(pv-L['foot'])); a1, a2 = abs(pv-L['rows'][0]), abs(pv-L['tb']); Mx = max(Mx, 0); Te, Tt = (Mx*v/(2*(a1**2+a2**2)) for v in (a1, a2))
                r[f'{k} 다리 귀 나사 / 막대 볼트 당김 N'] = [round(Te), round(Tt)]
                if k == '뒤': Rm = Te*(L['rows'][0]-157.5)/90; r['몸통 장착 인서트 안전율 (400 N)'] = round(INS/Rm, 1); r['타공판 인서트 안전율 (400 N)'] = round(INS/Te, 1); r['나사 귀 층 사이 안전율'] = round(ZL/(Te*(296-L['rows'][0])/(24*t_*t_/6*.7)), 1)
            r['나사 넷 전단 N (개당)'] = round(2*F*q['drag']/4)
        out[n] = r
    F = m*g*n_hard/4; E = 2500.; L = math.hypot(FY-HB, -ZF-TB); dl = 0; N = 60      # 휨: 하드 랜딩 때
    for i in range(N):
        u = (i+.5)/N; t = 2*(RT-.4+u*(RF-RT+.4)); _, Z1, _ = secprop(t, c); mm = (1-u)*(FY-HB); dl += F*mm*mm/(E*Z1*t/2)*L/N
    return dict(경우=out, 최소안전율=min(v for r in out.values() for k, v in r.items() if '안전율' in k), 하드랜딩_발휨mm=round(dl, 1))
EVA = ((0, 0), (.1, 35), (.25, 65), (.5, 130), (.6, 190), (.7, 330))      # EVA 스펀지 (약 45 kg/m3) 눌림 비율 : kPa. 일반 값 추정 [확인 필요: 산 것을 체중계에 대고 눌러 보기]
def touchdown(m):      # 단단한 땅에 네 발로 떨어질 때: 스펀지 + 다리 휨이 멈춤
    s = strength(m); g = 9.80665; F0 = m*g*15.6/4; k = F0/s['하드랜딩_발휨mm']; A = FOAM['x']*FOAM['y']; e, q = map(np.array, zip(*EVA)); sf = 45/s['경우']['네 발, 하드 랜딩 꼭대기 15.6 g']['다리 굽힘 MPa']; r = {}
    def v(F, foam=True):
        ef = min(np.interp(F/A*1e3, q, e), .7) if foam else 0.; x = np.linspace(0, ef, 200); E = float(np.trapezoid(np.interp(x, e, q), x))*1e-3*A*FOAM['t']+.5*F*F/k; d = ef*FOAM['t']+F/k; return round(math.sqrt(max(2*(4*E*1e-3-m*g*d*1e-3)/m, 0)), 2), round(d, 1), round(ef, 2)
    for n, F in (('계산 하중 15.6 g', F0), ('다리 안전율 1.5', F0*sf/1.5), ('다리가 부러짐 (안전율 1)', F0*sf)): a = v(F); r[n] = dict(g=round(4*F/m/g, 1), 발하나N=round(F), 스펀지_m_s=a[0], 내려앉음mm=a[1], 스펀지눌림=a[2], 스펀지_다_눌림=bool(F/A*1e3 > EVA[-1][1]), 맨다리_m_s=v(F, False)[0])
    return r
def tip(xcg, zcg):      # 넘어짐 각
    h = zcg-ZG; xf, xr = LEG['front']['foot'], LEG['rear']['foot']; w = (xr-xcg, xcg-xf); return dict(옆=round(math.degrees(math.atan(FY/h)), 1), 앞=round(math.degrees(math.atan(w[1]/h)), 1), 뒤=round(math.degrees(math.atan(w[0]/h)), 1))
def payload():
    """짐 무게별 무게중심·추력·호버. x = 코끝 0 (페이지 x + 63.75)."""
    import cg_v3 as C, cg_2m as C2, contextlib, io; N = C2.N; J = json.loads((C.ROOT/'results_2m/cg_2m.json').read_text(encoding='utf8')); it = J['items']; AFT, FWD = 309.2-16.32, 261.; R = {}; W0, x0 = C.tot(it); C.hover.__defaults__ = (22.2, 24.0, M.TRIM['Ah']*.8, .95)
    a, b = ENV['top'][:2]
    for m in (0, 200, 500):
        r = {}
        for n, x in (('앞 끝', a), ('가운데', (a+b)/2), ('뒤 끝', b)):
            q = it+([dict(n='짐', m=m, x=x-N, src='계산')] if m else []); W, cg = C.tot(q); xs, _ = C.mc(q); h = C.hover(W, cg, -131, 664); r[n] = dict(CG=round(cg, 1), CG95=xs[2], 뒤한계까지95=round(AFT-xs[2], 1), 앞한계까지=round(cg-FWD, 1), 호버분=h['분'], A=h['전체A'])
        R[f'{m} g'] = dict(전체g=round(W, 1), 추력무게100=round(4*4644/W, 2), 추력무게80=round(4*3276/W, 2), 자리=r, 안쪽스파_3_8g_MPa=round(189*(1+1.35*m/W0)*W0/6707.9), 당길수있는g=round(3.8*200/(189*(1+1.35*m/W0)*W0/6707.9), 1))
        if m:      # 짐 가운데가 갈 수 있는 앞뒤 (무게중심만 보면)
            rear = ((W0+m)*AFT-(W0+m)*(C.mc(it)[0][2]-x0)-W0*x0)/m; fr = ((W0+m)*FWD-W0*x0)/m; R[f'{m} g']['무게중심만_보면_앞뒤범위_페이지x'] = [round(fr+N), round(rear+N)]
    mx = 4*3276/1.8-W0; return dict(기준='뒤 = 95 % 무게중심이 중립점 - 8 % 시위 (292.9) 앞 / 앞 = 261 (25 % 시위, 예전 목표) / 추력무게 80 % 에서 1.8', 경우=R, 추력으로_최대짐g=round(mx), 짐자리_가운데_페이지x=(a+b)/2, 무게중심_페이지x=round(x0+N, 1))
def main():
    import cg_v3 as C; J = json.loads((C.ROOT/'results_2m/cg_2m.json').read_text(encoding='utf8')); W, x = C.tot(J['items']); m = W/1e3
    R = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 가정=__doc__, 무게kg=round(m, 3), 강도=strength(m), 강도_짐500g=strength(m+.5), 단단한땅=touchdown(m), 짐=payload(), 넘어짐각도=tip(x-63.75, 59.0), 넘어짐각도_짐500g=tip((W*(x-63.75)+500*202.5)/(W+500), (W*59.0-500*50)/(W+500)), 빈자리=dict(받침사이=FREE, 짐들어갈자리=ENV))
    print(json.dumps(R, ensure_ascii=False, indent=1))
    if len(sys.argv) > 1: pathlib.Path(sys.argv[1]).write_text(json.dumps(R, ensure_ascii=False, indent=1), encoding='utf8')
if __name__ == '__main__': main()
