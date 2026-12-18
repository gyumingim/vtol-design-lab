"""v3 STL 검사 (저장된 파일을 다시 읽어서 잼). 쓰는 법: python tools/check_v3.py [v2] [v3] [결과.json]
관은 페이지 치수의 실제 지름으로 따로 만든다 (make_v3 의 구멍 도형을 쓰지 않음)."""
import sys, json, pathlib, hashlib
import numpy as np, trimesh, manifold3d as m3
from collections import Counter
from shapely.geometry import Polygon, Point
from shapely.ops import unary_union
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import v3_params
DESK = pathlib.Path.home()/'Desktop'
A = sys.argv[1:]; V2 = pathlib.Path(A[0]) if A else DESK/'출력_STL_075_v2'; V3 = pathlib.Path(A[1]) if len(A) > 1 else DESK/'출력_STL_075_v3'
p = v3_params.read(); R = {}; bad = []
def ok(n, c, v=''): print('OK  ' if c else 'FAIL', n, v); R[n] = [bool(c), str(v)]; c or bad.append(n)
def ld(f): t = trimesh.load(f); return t
def man(t):
    t = trimesh.Trimesh(t.vertices, t.faces, process=True)
    if t.volume < 0: t.invert()
    m = m3.Manifold(m3.Mesh(np.asarray(t.vertices, np.float32), np.asarray(t.faces, np.uint32))); assert m.status() == m3.Error.NoError, m.status(); return m
def cyl(a, b, d): return man(trimesh.creation.cylinder(radius=d/2, segment=[a, b], sections=180))
one = lambda d, g: next(iter(sorted(d.glob(g))))
fs = sorted(V3.glob('*.stl')); new = [f for f in fs if f.name[:3] in ('01_', '02_', '19_', '20_', '21_')]
for f in new:
    t = ld(f); ok('닫힘+양의 부피 '+f.name, t.is_watertight and t.is_winding_consistent and t.volume > 0 and t.body_count == 1, f'{t.volume/1000:.2f} cm3, 덩어리 {t.body_count}')
    if '한덩어리' not in f.name: ok('240 안 '+f.name, max(t.extents) <= 240, np.round(t.extents, 1))
for f in sorted(V2.glob('*.stl')):
    if f.name[:3] not in ('01_', '02_', '05_', '19_'): ok('v2 와 같은 파일 '+f.name, hashlib.md5(f.read_bytes()).digest() == hashlib.md5((V3/f.name).read_bytes()).digest())
wt = ld(one(V3, '02_날개_오른쪽*')); lt = ld(one(V3, '02_날개_왼쪽*')); rt = ld(one(V2, '02_*+Y*')); w = man(wt); raw = man(rt)
half = lambda m: m ^ m3.Manifold.cube([900, 900, 300]).translate([-100, 56, -50])      # 몸통 밖
dB = np.abs(np.array(half(w).bounding_box())-half(raw).bounding_box()).max(); ok('몸통 밖 겉크기 = v2', dB < 2e-3, f'{dB:.4f}'); ok('새 날개가 v2 날개 안', (w-raw).volume() < .5, f'{(w-raw).volume():.3f} mm3'); print('뿌리 바뀐 크기', np.round(wt.bounds-rt.bounds, 2).tolist())
mv = lambda t: np.array(sorted(map(tuple, np.round(t.vertices, 3))))
a, b = mv(wt), mv(trimesh.Trimesh(lt.vertices*[1, -1, 1], lt.faces, process=False)); ok('왼쪽 = 오른쪽 거울', a.shape == b.shape and np.abs(a-b).max() < 2e-3 and abs(lt.volume-wt.volume) < 1)
# 블록을 비행기 자리로: 출력 (y,z,x) -> (x,y,z)
X, Z, Y, BZ = p['sparX'], p['sparZ'], p['boomY'], p['boomZ']; E = p['sparEnd']; oa, ob = np.array([X, p['oA'][1], Z]), np.array([X, p['oB'][1], Z])   # 바깥 관 = 안쪽 관과 한 줄 (v3)
assert p['dih'] == 0; R['페이지 바깥 관 축과 차이'] = [float(np.hypot(*(np.array(p[k])[[0, 2]]-[X, Z]))) for k in ('oA', 'oB')]; print('페이지 바깥 관 축과 차이', R['페이지 바깥 관 축과 차이'])
bt = ld(one(V3, '20_*')); v = bt.vertices[:, [2, 0, 1]]; bt = trimesh.Trimesh(v, bt.faces, process=False)
hw = p['boomD']/2+p['jointWall']; bt.apply_translation([X-p['jointLen']/2-bt.bounds[0][0], Y-hw-bt.bounds[0][1], BZ-24.0-bt.bounds[0][2]]); bl = man(bt)
tubes = {'안쪽 스파 Ø20': cyl((X, 0, Z), (X, E, Z), p['sparD']), '바깥 스파 Ø12': cyl(oa, ob, p['oSparD']), '뒤 핀 Ø6': cyl((p['pinX'], p['pinY0'], p['pinZ']), (p['pinX'], p['pinY1'], p['pinZ']), p['pinD']),
         '붐 Ø25': cyl((p['boomX0'], Y, BZ), (p['boomX1'], Y, BZ), p['boomD'])}
u = (ob-oa)/np.linalg.norm(ob-oa)
tubes['Al 봉 Ø10 (안 100 + 바깥 100)'] = cyl((X, E+3.75-100, Z), (X, E+3.75, Z), 10)+cyl(oa, oa+u*100, 10)
for n, t in tubes.items():
    for m, s in (('날개', w), ('블록', bl)):
        ok(f'{n} 과 {m} 겹침 0', (t^s).volume() < 1e-3, f'{(t^s).volume():.4f} mm3, 틈 {t.min_gap(s, 30):.2f} mm')
ok('블록 ↔ 날개 겹침 0', (bl^w).volume() < 1e-3, f'{(bl^w).volume():.4f} mm3, 최소 틈 {bl.min_gap(w, 5):.2f}')
servo = man(ld(one(V3, '04_*+Y*'))); ok('블록 ↔ 서보 주머니', bl.min_gap(servo, 200) > 5, f'{bl.min_gap(servo, 200):.1f} mm'); ok('스파 구멍 ↔ 서보 주머니', min(t.min_gap(servo, 200) for t in tubes.values()) > 5, f'{min(t.min_gap(servo, 200) for k, t in tubes.items() if "붐" not in k):.1f} mm')
ay = ld(one(V3, '03_*+Y*')).bounds[0][1]; ok('블록 ↔ 에일러론 (y 간격)', ay > Y+hw+5, f'{ay-Y-hw:.1f} mm')
# 조립: 블록을 밑에서 똑바로 올림 / 스파를 뿌리에서 밀어 넣음 / 붐을 앞에서 밀어 넣음 / 드라이버
ok('블록 밑에서 끼우기 (40 mm 내림, 2 mm 씩)', max((bl.translate([0, 0, -d])^w).volume() for d in range(0, 42, 2)) < 1e-3)
ok('안쪽 스파를 뿌리에서 밀기', (cyl((X, -400, Z), (X, E, Z), 20)^(w+bl)).volume() < 1e-3)
ok('붐을 앞에서 밀기 (블록 낀 뒤)', (cyl((-900, Y, BZ), (900, Y, BZ), 25)^(w+bl)).volume() < 1e-3)
for s in (-13, 13): ok(f'육각 드라이버 Ø6 x 100 길 x{s:+d}', (cyl((X+s, Y+6.05, BZ-19.7), (X+s, Y+106, BZ-19.7), 6)^(bl+w+tubes['붐 Ø25'])).volume() < 1e-3)
for s in (-13, 13): ok(f'M3 나사 Ø3 ↔ 붐 x{s:+d}', cyl((X+s, Y-20, BZ-19.7), (X+s, Y+20, BZ-19.7), 3).min_gap(tubes['붐 Ø25'], 20) > 1, f"{cyl((X+s, Y-20, BZ-19.7), (X+s, Y+20, BZ-19.7), 3).min_gap(tubes['붐 Ø25'], 20):.2f} mm")
# 구멍 중심 / 살 두께 (날개 단면)
def sec(t, y):
    s = t.section(plane_origin=[0, y, 0], plane_normal=[0, 1, 0]); return [Polygon(l[:, [0, 2]]) for l in s.discrete]
def axis(y): return (np.array([X, Z]), p['sparD']) if y <= E else ((oa+(ob-oa)*(y-oa[1])/(ob[1]-oa[1]))[[0, 2]], p['oSparD'])
R['stations'] = []; print('  y     구멍중심 오차  지름   날개두께  살(구멍~겉면 최소)')
for y in (60, 120, 200, 280, 300, 345, 370, 385, 430, 500, 580, 640, 661):
    c, D = axis(y); L = sec(wt, y); out = max(L, key=lambda q: q.area); hs = [q for q in L if q is not out and q.centroid.distance(Point(c)) < 2]
    assert len(hs) == 1, (y, len(hs)); h = hs[0]; e = np.hypot(*(np.array(h.centroid.coords[0])-c)); skin = h.distance(out.exterior); dia = 2*np.sqrt(h.area/np.pi)
    R['stations'].append([y, round(float(e), 3), round(dia, 2), round(skin, 2)]); print(f'{y:5d}  {e:.3f}  {dia:.2f}  {skin:.2f}'); ok(f'구멍 중심 y={y}', e < 0.05, f'{e:.3f}')
for y in (60, 80, 88): 
    L = sec(wt, y); out = max(L, key=lambda q: q.area); h = min(L, key=lambda q: q.centroid.distance(Point(p['pinX'], p['pinZ']))); print('핀 y', y, 'Ø%.2f 살 %.2f 중심 %.3f' % (2*np.sqrt(h.area/np.pi), h.distance(out.exterior), h.centroid.distance(Point(p['pinX'], p['pinZ'])))); R[f'pin{y}'] = h.distance(out.exterior)
# 주머니 자리: 윗껍질 두께, 블록 고리 두께
L = sec(wt, Y); ro = max(sec(rt, Y), key=lambda q: q.area); rem = unary_union(L); pk = ro.difference(rem)
pts = [q for g in getattr(pk, 'geoms', [pk]) for q in np.array(g.exterior.segmentize(0.3).coords) if q[1] > Z]; up = ro.exterior
R['주머니 위 살'] = min(up.distance(Point(q)) for q in pts); print('주머니 위 날개 살 최소', round(R['주머니 위 살'], 2))
R['앞뒤 살'] = [float(X-p['jointLen']/2-.3-ro.bounds[0]), float(ro.bounds[2]-X-p['jointLen']/2-.3)]
# 부피
rv = raw.volume()-w.volume(); y0 = 39.4
parts = {n: (raw^(t)).volume() for n, t in {'안쪽': cyl((X, 30, Z), (X, E+.5, Z), 20.4), '바깥': cyl(oa-u*3.25, ob+u, 12.4), '핀': cyl((p['pinX'], 30, p['pinZ']), (p['pinX'], p['pinY1']+1, p['pinZ']), 6.3)}.items()}
R['부피'] = dict(뺀=rv, **parts); print('뺀 부피', round(rv/1000, 2), {k: round(v/1000, 2) for k, v in parts.items()}, '주머니+홈(나머지 추정)', round((rv-sum(parts.values()))/1000, 2))
ps = [ld(f) for f in fs if '조각_오른쪽' in f.name]; sv = (raw^servo).volume(); R['조각합'] = sum(t.volume for t in ps); print('조각 합', round(R['조각합']/1000, 2), '한덩어리', round(wt.volume/1000, 2), '서보', round(sv/1000, 2))
for a_, b_ in zip([f for f in fs if '조각_오른쪽' in f.name], [f for f in fs if '조각_왼쪽' in f.name]):
    q, r = ld(a_), ld(b_); ok('거울 '+a_.name[:16], abs(q.volume-r.volume) < 1 and np.allclose(sorted(q.extents), sorted(r.extents), atol=1e-3), f'{q.volume/1000:.2f}')
# ---- 몸통: 출력 자세 -> 비행기 자리 (x 는 분할 자리, y 는 가운데, z 는 v2 겉모양 바닥에 맞춤)
O = man(max(ld(one(V2, '01_*')).split(only_watertight=False), key=lambda t: abs(t.volume))); CUT = [-63.75, 114.0, 291.75, 465.0, 630.0]
def place(f, down, x0, x1, zr):      # down=+1: 꼬리 쪽이 바닥
    t = ld(f); v = t.vertices; w_ = np.c_[(x1-v[:, 2]) if down > 0 else (x0+v[:, 2]), (v[:, 1] if down > 0 else v[:, 0]), (v[:, 0] if down > 0 else v[:, 1])]
    t = trimesh.Trimesh(w_, t.faces, process=False); t.apply_translation([0, -t.bounds[:, 1].mean(), zr-t.bounds[0][2]]); return man(t)
slab = lambda a, b: O ^ m3.Manifold.cube([b-a, 300, 300]).translate([a, -150, -100])
BP = []
for i in range(4):                   # 바닥 홈이 파인 조각은 가장 낮은 점이 0.019 높음 (둘 중 맞는 쪽)
    zr = slab(CUT[i], CUT[i+1]).bounding_box()[2]; BP.append(min((place(one(V3, f'01_몸통조각_{i+1}of4*'), (1, -1, 1, -1)[i], CUT[i], CUT[i+1], zr+d) for d in (0, .0192433)), key=lambda q: (q-O).volume()))
for i, q in enumerate(BP): ok(f'몸통 조각 {i+1} 이 v2 겉모양 안', (q-O).volume() < 1.0, f'{(q-O).volume():.3f} mm3')
for i in range(3): ok(f'몸통 조각 {i+1}↔{i+2} 겹침 0', (BP[i]^BP[i+1]).volume() < 0.5, f'{(BP[i]^BP[i+1]).volume():.3f}')
BD = BP[0]+BP[1]+BP[2]+BP[3]; R['몸통 부피'] = [q.volume() for q in BP]
def fit(f, x0):                      # 고리: 겹치지 않는 높이가 있는가 (0.05 mm 씩)
    best = (9, None)
    for z in np.arange(0, 30, .05):
        g = place(f, -1, x0, 0, z); o = (g^BD).volume(); best = min(best, (round(o, 3), z)); 
        if o < 1e-3: return g, z
    return None, best
for f, x0, n in ((one(V3, '01_몸통_이음고리_조각1-2*'), 106, '1-2'), (one(V3, '01_몸통_이음고리_조각3-4*'), 461, '3-4')):
    g, z = fit(f, x0); ok(f'이음 고리 {n} 들어감', g is not None, f'z {z}, 틈 {g.min_gap(BD, 3):.3f}' if g else z)
wl = man(lt)
for n, m in (('오른쪽', w), ('왼쪽', wl)): ok(f'날개 {n} ↔ 몸통 겹침 0 (속 찬 겉모양)', (m^O).volume() < 1e-2, f'{(m^O).volume():.4f} mm3, 틈 {m.min_gap(O, 3):.2f}')
sy = lambda s: m3.Manifold.mirror(s, [0, 1, 0]); SP = cyl((X, -E, Z), (X, E, Z), p['sparD'])
ok('스파 750 mm 한 개가 몸통을 지나감 (겹침 0)', (SP^BD).volume() < 1e-3, f'{(SP^BD).volume():.4f} mm3, 틈 {SP.min_gap(BD, 3):.2f}')
ok('스파를 옆에서 밀어 넣기', (cyl((X, -900, Z), (X, 900, Z), 20)^BD).volume() < 1e-3)
for n, s in (('오른쪽', 1), ('왼쪽', -1)):
    pn = cyl((p['pinX'], s*p['pinY0'], p['pinZ']), (p['pinX'], s*p['pinY1'], p['pinZ']), p['pinD']); ok(f'뒤 핀 {n} ↔ 몸통 겹침 0', (pn^BD).volume() < 1e-3, f'틈 {pn.min_gap(BD, 3):.2f}')
    far = cyl((p['pinX'], s*41, p['pinZ']), (p['pinX'], s*60, p['pinZ']), 6.6)-cyl((p['pinX'], s*40, p['pinZ']), (p['pinX'], s*61, p['pinZ']), 6.0); bx = (far^BD).bounding_box(); print('   핀 둘레 살 y', np.round(bx, 2)[[1, 4]])
hole = [g_ for g_ in (SP, )]
for y in (0, 25, 45): 
    q = trimesh.Trimesh(*(lambda g_: (g_.vert_properties[:, :3], g_.tri_verts))(BD.to_mesh())).section(plane_origin=[0, y, 0], plane_normal=[0, 1, 0]); ds = [Polygon(l[:, [0, 2]]) for l in q.discrete]; h = [k for k in ds if k.contains(Point(X, Z)) and k.area < 600]; ok(f'몸통 스파 통 y={y} 막힌 고리', len(h) == 1, f'구멍 넓이 {h[0].area:.1f}' if h else '없음')
# 배터리 길 (뒤 뚜껑으로): 옆에서 본 격자 탐색, 배터리 폭 +1 안의 모든 것을 장애물로
from collections import deque; import shapely; from shapely.affinity import rotate
LB, WB, HB = p['bat']; pr = (BD ^ m3.Manifold.cube([530, WB+1, 130]).translate([-65, -(WB+1)/2, -10])).rotate([90, 0, 0]).project(); g = None
for q in pr.to_polygons(): k = Polygon(q).buffer(0); g = k if g is None else g.symmetric_difference(k)
if g.bounds[1] < -50: g = shapely.affinity.scale(g, 1, -1, origin=(0, 0))
shapely.prepare(g); gx, gz, ga = np.arange(0, 340, 2.), np.arange(16, 190, 2.), np.arange(-80, 81, 4.); fr = np.zeros((len(gx), len(gz), len(ga)), bool); xx, zz = np.meshgrid(gx, gz, indexing='ij')
for k, a_ in enumerate(ga): r = np.array(rotate(shapely.box(-LB/2, -HB/2, LB/2, HB/2), a_).exterior.coords); fr[:, :, k] = ~shapely.intersects(g, shapely.polygons(r[None]+np.stack([xx.ravel(), zz.ravel()], 1)[:, None])).reshape(xx.shape)
i0 = (np.abs(gx-p['batX0']-LB/2).argmin(), np.abs(gz-p['batZ0']-HB/2-1).argmin(), np.abs(ga).argmin()); seen = {i0: None}; dq = deque([i0]); hit = None
while dq and fr[i0]:
    s_ = dq.popleft()
    if gz[s_[1]] > 180: hit = s_; break
    for d_ in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)):
        n_ = tuple(int(v) for v in np.add(s_, d_))
        if all(0 <= n_[i] < fr.shape[i] for i in range(3)) and n_ not in seen and fr[n_]: seen[n_] = s_; dq.append(n_)
path = []; s_ = hit
while s_: path.append([float(gx[s_[0]]), float(gz[s_[1]]), float(ga[s_[2]])]); s_ = seen[s_]
R['배터리 길'] = path[::-1]; ok('배터리 (153x45x34) 를 뒤 뚜껑으로 넣고 앞으로 밀기 (폰·전장 빼고)', hit is not None, path[::-1][::16])
bt_ = m3.Manifold.cube([LB, WB, HB]).translate([p['batX0'], -WB/2, p['batZ0']+.2]); ok('배터리 제자리 ↔ 몸통·스파', (bt_^(BD+SP)).volume() < 1e-3, f'스파 통까지 {bt_.min_gap(SP, 60):.1f}-3.2 mm')
lid = [man(c) for c in ld(one(V3, '10_*')).split(only_watertight=False)]; lv = sum((c^(BD+SP+w+wl)).volume() for c in lid); ok('뚜껑 ↔ 몸통·날개·스파 겹침', lv < 1, f'{lv:.3f} mm3')
LD = sum(lid[1:], lid[0]); PV = (214.5, 0, 89.1); obs = BD+w+wl       # 앞 혀를 지붕 밑에 끼우는 뚜껑: 뒤를 들고 뒤로 뺌
def lidat(a_, dx, dz): return LD.translate([-v for v in PV]).rotate([0, -a_, 0]).translate([PV[0]+dx, 0, PV[2]+dz])
v0 = (LD^obs).volume(); free = lambda k: (lidat(k[0], k[1]*.5, k[2]*.5)^obs).volume() < v0+.1
seen = {(0, 0, 0)}; dq = [(0, 0, 0)]; hit = None; n_t = 0
while dq and n_t < 4000:
    k = dq.pop(max(range(len(dq)), key=lambda i: dq[i][0]+dq[i][1]+dq[i][2])); 
    if k[1]*.5 >= 14 and k[0] >= 4 or k[2] >= 40: hit = k; break
    for d_ in ((2, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, -1), (0, -1, 0)):
        q = tuple(np.add(k, d_).tolist())
        if q in seen or q[0] > 60 or abs(q[2]) > 60: continue
        seen.add(q); n_t += 1
        if free(q): dq.append(q)
ok('뚜껑: 뒤를 들면서 뒤로 빼기 (날개 끼운 채)', hit is not None, hit and f'{hit[0]}도 들고 뒤로 {hit[1]*.5} 위로 {hit[2]*.5} mm')
pg = ld(one(V3, '19_*')); pv = pg.vertices[:, [2, 0, 1]]; pg = trimesh.Trimesh(pv, pg.faces, process=False); po = ld(one(V2, '19_*')); pg.apply_translation(po.bounds[0]-pg.bounds[0]+[p['plugDX'], 0, 0]); pg = man(pg)
ok('코 플러그 ↔ 몸통', (pg^BD).volume() < 1, f'{(pg^BD).volume():.2f} mm3, 틈 {pg.min_gap(BD, 5):.2f}')
ok('코 플러그를 조각 1 뒤에서 밀어 넣기', max((pg.translate([d, 0, 0])^BP[0]).volume() for d in range(0, 160, 4)) < 1, max((pg.translate([d, 0, 0])^BP[0]).volume() for d in range(0, 160, 4)))
bu = ld(one(V3, '21_*')); ok('부싱 크기', np.allclose(bu.extents, [17.9, 17.9, 100], atol=.05), np.round(bu.extents, 2))
# 출력 자세에서 공중에 뜨는 아래면 (45도보다 누운 면, 바닥 빼고)
for f in new:
    if '한덩어리' in f.name: continue
    t = ld(f); n, z, a_ = t.face_normals[:, 2], t.triangles_center[:, 2], t.area_faces; bd_ = (n < -.99) & (z < .05); R['처짐 '+f.name] = [float(a_[bd_].sum()), float(a_[(n < -.75) & ~bd_].sum())]; print('바닥 / 뜬 면 mm2', f.name[:30], np.round(R['처짐 '+f.name]))
R['블록 부피'] = bl.volume(); R['블록 크기'] = bt.extents.tolist()
print('블록', np.round(bt.extents, 1), round(bl.volume()/1000, 2), 'cm3'); m = man(trimesh.Trimesh(bt.vertices*[1, -1, 1]+[0, 2*Y, 0], bt.faces[:, ::-1])); r = m.translate([-X, -Y, 0]).rotate([0, 0, 0]); q = bl.translate([-X, -Y, 0]).rotate([0, 0, 180]); ok('블록 왼쪽 = 오른쪽을 돌린 것', (r-q).volume()+(q-r).volume() < 1, (r-q).volume()+(q-r).volume())
print('실패', bad); R['실패'] = bad
if len(A) > 2: json.dump(R, open(A[2], 'w', encoding='utf8'), ensure_ascii=False, indent=1, default=float)
