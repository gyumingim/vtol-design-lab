"""다리 + 배 밑 짐 자리. python tools/legs2.py [결과 json] = 자리·강도·짐 계산
12-24 밤 (사용자: "다리도 카본으로", "ㄷ 자 90도 돌린 모양으로", "서스펜션을 달아", "구조는 최대한 단순하게"): 앞에서 보면 ⊓ 인 틀 2개 (앞뒤 같은 부품).
틀 하나 = 카본관 가로대 Ø20/18 (에폭시) + 받침 07 (배 밑, 나사 4개) + 모서리 이음 08 두 개 (에폭시) + 다리 관 Ø14/12 두 개 (모서리 속에서 미끄러짐).
서스펜션 (넷 다 같음): 다리 관 속에 압축 스프링. 위 끝 = 모서리 지붕, 아래 끝 = 관에 붙인 마개 36. 지붕에서 스프링 가운데로 내려가 마개에 박히는 M3x80 하나가 빠짐 멈춤 (착지 때 볼트 머리가 위로 솟음). 모서리 밑 O링 P14 = 마찰 감쇠 + 흙 막이. 관 끝 = 고무 캡.
다리 관은 옆으로 0도, 앞뒤로만 7도 벌어짐 (앞뒤 발 간격을 예전 207 로). 모서리 이음은 가로대에 붙일 때 7도 돌려 붙임 (맞춤 자 37).
고정 (틀마다 나사 4개): 가운데 쪽 2개 M3x12 → 타공판 인서트, 바깥 2개 M3x16 → 몸통 바닥을 뚫고 안쪽 받침 (35, 너트 묻음, 에폭시).
타공판 06: 장착 나사 머리를 접시 (M3x16) 로 묻어 배 밑이 평평. 34 = 짐판 (타공판에 M3x10 4개).
좌표 = make_v3 (페이지 mm, x 뒤로, z 0 = 배 밑, 땅 -125.75). 모서리 좌표 u = 가로대 축에서 다리 관을 따라 아래로."""
import sys, json, math, functools, pathlib, datetime, numpy as np, trimesh, manifold3d as m3
from shapely.geometry import Point, box as sbox
from shapely.ops import unary_union
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M
ZG, FY = -125.75, 121.5
BAR = dict(D=20., d=18., z=-14., gap=.2, L=224.)      # 가로대
TUB = dict(D=14., d=12., L=108.); TILT = 7.      # 다리 관, 앞뒤 기울기 (도)
RUB = dict(D=17., d2=17., h=16., t=4.)      # 고무 캡 (속지름 14): 바깥지름, 높이, 바닥 두께
SUS = dict(st=25., gap=.4, wall=3.6, roof=5., ub=44., uc=-26.5)      # 행정, 미끄럼 여유 (지름), 통 벽, 지붕 두께, 통 입구 u, 통 천장 u
ORG = dict(u=39., w=3.2, D=18.1)      # O링 P14 (13.8 x 2.4) 홈: 가운데 u, 폭, 지름 (눌림 20 %)
SPR = dict(D=11.6, wire=1.6, L0=85.5, k=3.61, L=69.5)      # 스프링 RS PRO 121-214: 바깥지름, 선 (추정), 자유 길이, 상수 N/mm / L = 끼운 길이 (펴졌을 때)
CT = math.cos(math.radians(TILT)); UG = (BAR['z']-ZG)/CT-RUB['D']/2*math.tan(math.radians(TILT)); UT = UG-RUB['t']      # 고무 바닥 가운데 u (기운 캡의 낮은 모서리가 땅), 관 아래 끝 u
PLG = dict(D=11.7, u0=SUS['uc']+SPR['L'], ins=9.)      # 마개 36: 관 속에 붙임, 윗면 u = 스프링 아래 끝
SOK = dict(L=30., wall=3.2, end=2.)      # 모서리 이음의 가로대 자리: 길이, 벽, 가로대 끝 막음
GR = {'06': 58.7, '07': 40., '08': 25., '36': 6., '37': 5., '34': 29.5, '35F': 11.6, '35R': 12.9, 'bolt': 6.}      # 3mf 순무게 g (한 개)
_dx = -(ZG-BAR['z'])*math.tan(math.radians(TILT))
LEG = dict(front=dict(bar=118., limb=(95., 143.5), pad=(95., 143.5), foot=118.-_dx, rows=(137.5,), tb=103., sg=1), rear=dict(bar=297., limb=(271.5, 320.), pad=(271.5, 320.), foot=297.+_dx, rows=(277.5,), tb=312., sg=-1))      # sg = -1 : 앞 틀을 z 둘레로 180도 돌린 것
TOP = -.1; ZF = ZG+RUB['h']                       # 받침 윗면 z, 고무 캡 윗면 z
YS, HB, D, CB = 10.0, 44.0, 3.4, 6.5                  # 나사 y, 받침 반폭, 나사 구멍, 머리 자리
YB, BR = 37.0, dict(front=(89., 113.5), rear=(301., 325.), y=25.5, z=18.5, w=12.3, nut=5.7)      # 바깥 볼트 y / 안쪽 받침 35: x 범위, 안쪽 y, 꼭대기 z, 바닥 두께 (몸통 겉에서), 옆 두께, 너트 자리
SEAT = 6.5                                            # 머리 밑 두께: M3x12 = 받침 6.5 + 타공판 5.5
MOUNT = [(157.5, 30.), (157.5, -30.), (247.5, 30.), (247.5, -30.)]
FREE = dict(x=(143.5, 271.5), y=37.5)                   # 빈 자리 (받침 사이)
PP = dict(x=(156., 249.), hy=37., t=4.0, z=-.3, bolt=[(167.5, 30.), (167.5, -30.), (237.5, 30.), (237.5, -30.)])      # 짐판
def smin(a, b, k): h = np.maximum(k-np.abs(a-b), 0)/k; return np.minimum(a, b)-h*h*k/4
def rcyl(r, z0, z1, e, R, Z): d2, dz = R-r+e, np.maximum(z0-Z, Z-z1)+e; return np.hypot(np.maximum(d2, 0), np.maximum(dz, 0))+np.minimum(np.maximum(d2, dz), 0)-e      # 끝 모서리 e 로 둥근 원기둥 거리
def mesh_of(fn, lo, hi, h=.7):      # 거리 함수 -> 매끈한 덩어리
    from skimage.measure import marching_cubes
    ax = [np.arange(l, u+h, h) for l, u in zip(lo, hi)]; V = np.stack([fn(*np.meshgrid([x], ax[1], ax[2], indexing='ij'))[0] for x in ax[0]]); v, f, _, _ = marching_cubes(V.astype(np.float32), 0., spacing=(h,)*3); v = v+np.array(lo); m = m3.Manifold(m3.Mesh(v.astype(np.float32), f[:, ::-1].astype(np.uint32)))
    m = m if m.volume() > 0 else m3.Manifold(m3.Mesh(v.astype(np.float32), f.astype(np.uint32))); assert m.status() == m3.Error.NoError and m.volume() > 0; return m.simplify(.015)
def hbore(a, b, d, up, flat=.45):      # 눕혀 뽑는 구멍: 위쪽 (up) 을 45도 지붕으로 깎고 평평하게 자름 (서포트 없이). flat = 원 위로 더 파는 높이 mm
    a, b, up = (np.array(q, float) for q in (a, b, up)); r = d/2; e = (b-a)/np.linalg.norm(b-a); w = np.cross(up, e); h = r+flat; c = r*math.sqrt(2)-h; q = [r*math.sqrt(.5)*(up+w), r*math.sqrt(.5)*(up-w), h*up+c*w, h*up-c*w, 0*up]; pts = np.array([p+t for p in (a, b) for t in q]); return M.cyl(tuple(a), tuple(b), d)+m3.Manifold.hull_points(pts)
def saddle():
    """07 받침 (앞 자리, 뒤는 180도 돌림): 윗면이 배 밑에 닿는 평판 + 가로대가 지나는 둥근 등. 윗면을 바닥에 놓고 뽑음."""
    q = LEG['front']; x0, x1 = q['pad']; c, hx = (x0+x1)/2, (x1-x0)/2; r = BAR['D']/2+BAR['gap']/2+3.1; t = 8.5
    def f(X, Y, Z):
        rp, e = 11., 3.5; qx, qy = np.abs(X-c)-hx+rp, np.abs(Y)-HB+rp; pad = np.hypot(np.maximum(qx, 0), np.maximum(qy, 0))+np.minimum(np.maximum(qx, qy), 0)-rp+e; pz = np.maximum(-t-Z, Z-6)+e; pad = np.hypot(np.maximum(pad, 0), np.maximum(pz, 0))+np.minimum(np.maximum(pad, pz), 0)-e
        return smin(pad, rcyl(r, -HB, HB, 4., np.hypot(X-q['bar'], Z-BAR['z']), Y), 7.)
    m = mesh_of(f, (x0-4, -HB-4, -32), (x1+4, HB+4, 9)) ^ M.box(0, 420, -100, 100, -60, TOP); y = HB+6; m -= hbore((q['bar'], -y, BAR['z']), (q['bar'], y, BAR['z']), BAR['D']+BAR['gap'], (0, 0, -1))
    for x, y in [(x, s*YS) for x in q['rows'] for s in (1, -1)]+[(q['tb'], s*YB) for s in (1, -1)]: m -= M.cyl((x, y, -40), (x, y, 6), D)+M.cyl((x, y, -40), (x, y, TOP-SEAT), CB)
    return max(m.decompose(), key=lambda t: t.volume())
def corner():
    """08 모서리 이음 (넷 같음). 자기 좌표: 다리 관 축 = z 축 (아래 = -u), 가로대는 -y 쪽에서 들어옴, 가로대 축 z 0. 눕혀 뽑음 (위 = +x): 두 관 축이 층 안에 있음."""
    S = SUS; rb = (TUB['D']+S['gap'])/2; R = rb+S['wall']; ro = (BAR['D']+BAR['gap'])/2; Rs = ro+SOK['wall']; ye = -(rb+SOK['end']); z1 = -S['uc']+S['roof']
    f = lambda X, Y, Z: smin(rcyl(R, -S['ub'], z1, 3.5, np.hypot(X, Y), Z), rcyl(Rs, ye-SOK['L'], 0, 3.5, np.hypot(X, Z), Y), 9.)
    m = mesh_of(f, (-Rs-3, ye-SOK['L']-4, -S['ub']-4), (Rs+3, R+4, z1+4)); up = (1., 0, 0)
    m -= hbore((0, 0, -S['ub']-5), (0, 0, -S['uc']), 2*rb, up)+hbore((0, ye-SOK['L']-5, 0), (0, ye, 0), 2*ro, up)+M.cyl((0, 0, 0), (0, 0, z1+5), 3.5)+M.cyl((0, 0, -ORG['u']-ORG['w']/2), (0, 0, -ORG['u']+ORG['w']/2), ORG['D'])
    return max(m.decompose(), key=lambda t: t.volume())
def plug():      # 36 마개 (자기 좌표: 아래 면 z 0): 관 아래 끝에 에폭시. 윗면 가운데 M3 인서트
    L = UT-PLG['u0']; return m3.Manifold.cylinder(L-1, PLG['D']/2, PLG['D']/2, 64)+m3.Manifold.cylinder(1, PLG['D']/2, PLG['D']/2-.6, 64).translate([0, 0, L-1])-M.cyl((0, 0, L-PLG['ins']), (0, 0, L+1), M.D_INS)
def jig():      # 37 맞춤 자: 받침 07 과 모서리 08 을 붙일 때 7도. 가로대에 끼우는 쐐기 (받침 윗면을 책상에 놓고, 다리 관 옆에 세움)
    h = 70.; w = 25.; k = h*math.tan(math.radians(TILT)); return m3.Manifold.extrude(m3.CrossSection([[(0, 0), (w, 0), (w-k, h), (0, h)]]), 6.)
def put(m, k, s, sl=0.):      # 모서리 좌표 -> 비행기 자리. sl = 눌린 길이 (관 쪽 부품)
    q = LEG[k]; m = m.translate([0, 0, sl]); m = m if s > 0 else m.rotate([0, 0, 180]); return m.rotate([0, q['sg']*TILT, 0]).translate([q['bar'], s*FY, BAR['z']])
def around(m, k): c = (LEG['front']['bar']+LEG['rear']['bar'])/2; return m if k == 'front' else m.rotate([0, 0, 180]).translate([2*c, 0, 0])
def bar(k): x = LEG[k]['bar']; L = BAR['L']/2; return M.cyl((x, -L, BAR['z']), (x, L, BAR['z']), BAR['D'])-M.cyl((x, -L-1, BAR['z']), (x, L+1, BAR['z']), BAR['d'])
def tube(k, s, sl=0.): z0 = -UT; return put(M.cyl((0, 0, z0), (0, 0, z0+TUB['L']), TUB['D'])-M.cyl((0, 0, z0-1), (0, 0, z0+TUB['L']+1), TUB['d']), k, s, sl)
def rubber(k, s, sl=0.): z = -UG; return put(M.cyl((0, 0, z), (0, 0, z+RUB['h']), RUB['D'])-M.cyl((0, 0, z+RUB['t']), (0, 0, z+RUB['h']+1), TUB['D']), k, s, sl)
def stopbolt(k, s, sl=0.): z = -SUS['uc']+SUS['roof']; return put(M.cyl((0, 0, z-80), (0, 0, z), 3)+M.cyl((0, 0, z), (0, 0, z+3), 5.5), k, s, sl)
def oring(k, s): r = (ORG['D']-1.95)/2; return put(m3.Manifold.revolve(m3.CrossSection.circle(.97, 16).translate([r, 0]), 48).translate([0, 0, -ORG['u']]), k, s)
def spring(k, s, sl=0., n=20):      # 그림용 나선
    L = SPR['L']-sl; w = SPR['wire']; R = (SPR['D']-w)/2; t = np.linspace(0, 1, n*20+1); c = np.stack([R*np.cos(2*math.pi*n*t), R*np.sin(2*math.pi*n*t), -SUS['uc']-w/2-t*(L-w)], 1); m = trimesh.creation.sweep_polygon(Point(0, 0).buffer(w/2, 3), c); return put(M.man(m), k, s)
def frame(k):      # 틀 한 벌의 고정된 부분 (받침 + 가로대 + 모서리 둘)
    c = corner(); return dict(saddle=around(saddle(), k), bar=bar(k), **{f'corner_{s}': put(c, k, s) for s in (1, -1)})
def legtube(k, s, sl=0.): return M.add(tube(k, s, sl), put(plug().translate([0, 0, -UT]), k, s, sl))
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
LAYC = np.array([[0, -1., 0], [0, 0, -1.], [1., 0, 0]])      # 08 출력 자세 (행 = 출력 축): 비행기 x 가 위
def unlay(t, R, ref): t = t.copy(); t.vertices = t.vertices@R; t.apply_translation(np.array(ref.bounding_box()[:3])-t.bounds[0]); return M.man(t)
def lay(m, R): t = M.tm(m); t.vertices = t.vertices@R.T; t.vertices -= t.bounds[0]; return t
FLIP = np.array([[1., 0, 0], [0, -1., 0], [0, 0, -1.]])      # 07: 윗면을 바닥에
def placein(p, k, s, t):
    t = t.copy(); t.vertices = t.vertices@np.array(M.UP_X, float); q = inner_ref(p, k, s); t.apply_translation(np.array(q[:3])-t.bounds[0]); return t
_REF = {}
def inner_ref(p, k, s):
    if not _REF:
        FP, COL = M.fuselage(p, M.SRC)[:2]; b = M.add(*FP); _REF.update({(i, j): inner(p, i, j, b, COL[0]).bounding_box() for i in ('front', 'rear') for j in (1, -1)})
    return _REF[k, s]
def placed(dst=None):
    """저장된 STL 06·07·08·34·35·36 을 비행기 자리로 + 사는 관: [(이름, 메시)]."""
    import legs_place as LP, v3_params; p = v3_params.read(); d = LP.page(); T, _ = LP.kabsch(*d['plate']); L = lambda n: trimesh.load(pathlib.Path(dst or M.OUT)/n); a = L(F06); a.apply_transform(T); c = L(F34); c.apply_translation([PP['x'][0], -PP['hy'], PP['z']-PP['t']]); sd = unlay(L(F07), FLIP, saddle()); co = unlay(L(F08), LAYC, corner()); pg = M.man(L(F36)); pg = pg.translate([-(pg.bounding_box()[0]+pg.bounding_box()[3])/2, -(pg.bounding_box()[1]+pg.bounding_box()[4])/2, -pg.bounding_box()[2]-UT]); o = [('타공판', a), ('짐판', c)]
    for k in ('front', 'rear'):
        o += [(f'다리 받침 {KO[k]}', M.tm(around(sd, k))), (f'다리 가로대 {KO[k]}', M.tm(bar(k)))]
        for s in (1, -1): o += [(f'다리 모서리 {KO[k]} {KO[s]}', M.tm(put(co, k, s))), (f'다리 관 {KO[k]} {KO[s]}', M.tm(tube(k, s))), (f'다리 마개 {KO[k]} {KO[s]}', M.tm(put(pg, k, s))), (f'다리 안쪽 받침 {KO[k]} {KO[s]}', placein(p, k, s, L(F35.format(KO[k], KO[s]))))]
    return o
ENV = dict(top=(147., 268., PP['z']-PP['t'], -29.), low=(133., 282., -29., -95.), y=100.)      # 짐이 들어갈 자리: 받침 사이 (위) / 다리 사이 (아래). 바닥 95 = 땅에서 30 mm
def free(): (a, b, z1, z0), (c, d, w1, w0) = ENV['top'], ENV['low']; y = ENV['y']; return M.add(M.box(a, b, -y, y, z0-.01, z1), M.box(c, d, -y, y, w0, w1))
def layin(m): t = M.tm(m); t.vertices = t.vertices@np.array(M.UP_X, float).T; t.vertices -= t.bounds[0]; return t      # 앞 면이 바닥
F06, F07, F08, F34, F35, F36, F37 = '06_타공판_x0.75.stl', '07_다리받침_같은것2개_PLA.stl', '08_다리모서리이음_같은것4개_PLA.stl', '34_짐판_PLA.stl', '35_다리안쪽받침_{}_{}_PLA.stl', '36_다리관마개_같은것4개_PLA.stl', '37_다리맞춤자_7도_PLA.stl'
KO = {'front': '앞', 'rear': '뒤', 1: '오른쪽', -1: '왼쪽'}
def bodyof(p):
    FP = M.fuselage(p, M.SRC)[0]; return M.add(*FP)
def make(p, body=None, ring=None):
    """비행기 자리: {'plate','saddle','corner','plug','payload', 'in_front_1' ...}."""
    if ring is None: ring = M.fuselage(p, M.SRC)[1][0]
    import legs_place as LP; d = LP.page(); body = body or bodyof(p); T, _ = LP.kabsch(*d['plate']); t = trimesh.load(next(M.SRC.glob('06_*'))); t = M.tm(M.add(*[M.man(c) for c in t.split(only_watertight=False) if abs(c.volume) > 1])); t.apply_transform(T)
    return dict(plate=plate_mod(M.man(t)), saddle=saddle(), corner=corner(), plug=plug(), jig=jig(), payload=payload_plate()[0], **{f'in_{k}_{s}': inner(p, k, s, body, ring) for k in ('front', 'rear') for s in (1, -1)}), T
def save_all(dst, p, body=None, ring=None):
    q, T = make(p, body, ring); dst = pathlib.Path(dst); t = M.tm(q['plate']); t.apply_transform(np.linalg.inv(T)); pp = M.tm(q['payload']); pp.vertices -= pp.bounds[0]
    for n, g in ((F06, t), (F07, lay(q['saddle'], FLIP)), (F08, lay(q['corner'], LAYC)), (F36, M.tm(q['plug'])), (F37, M.tm(q['jig'])), (F34, pp), *[(F35.format(KO[k], KO[s]), layin(q[f'in_{k}_{s}'])) for k in ('front', 'rear') for s in (1, -1)]):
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
