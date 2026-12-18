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
fs = sorted(V3.glob('*.stl')); new = [f for f in fs if f.name[:3] in ('02_', '20_')]
for f in new:
    t = ld(f); ok('닫힘+양의 부피 '+f.name, t.is_watertight and t.is_winding_consistent and t.volume > 0 and t.body_count == 1, f'{t.volume/1000:.2f} cm3, 덩어리 {t.body_count}')
    if '한덩어리' not in f.name: ok('240 안 '+f.name, max(t.extents) <= 240, np.round(t.extents, 1))
for f in sorted(V2.glob('*.stl')):
    if not f.name.startswith('02_'): ok('v2 와 같은 파일 '+f.name, hashlib.md5(f.read_bytes()).digest() == hashlib.md5((V3/f.name).read_bytes()).digest())
wt = ld(one(V3, '02_날개_오른쪽*')); lt = ld(one(V3, '02_날개_왼쪽*')); rt = ld(one(V2, '02_*+Y*')); w = man(wt); raw = man(rt)
ok('겉크기 = v2', np.abs(wt.bounds-rt.bounds).max() < 1e-3, np.abs(wt.bounds-rt.bounds).max())
mv = lambda t: np.array(sorted(map(tuple, np.round(t.vertices, 3))))
a, b = mv(wt), mv(trimesh.Trimesh(lt.vertices*[1, -1, 1], lt.faces, process=False)); ok('왼쪽 = 오른쪽 거울', a.shape == b.shape and np.abs(a-b).max() < 2e-3 and abs(lt.volume-wt.volume) < 1)
# 블록을 비행기 자리로: 출력 (y,z,x) -> (x,y,z)
X, Z, Y, BZ = p['sparX'], p['sparZ'], p['boomY'], p['boomZ']; E = p['sparEnd']; oa, ob = np.array(p['oA']), np.array(p['oB'])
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
# v2 부터 있던 것: 날개 ↔ 몸통 겹침
bd = max(ld(one(V3, '01_*')).split(only_watertight=False), key=lambda t: abs(t.volume)); 
try: ov = man(bd)^w; R['날개↔몸통 겹침'] = ov.volume(); print('날개 ↔ 몸통(속 찬 겉모양) 겹침', round(ov.volume()/1000, 2), 'cm3', np.round(ov.bounding_box(), 1)); R['스파 ↔ 몸통'] = (man(bd)^tubes['안쪽 스파 Ø20']).volume(); print('스파 ↔ 몸통', round(R['스파 ↔ 몸통']/1000, 2))
except AssertionError as e: print('몸통 메시 계산 못함', e)
R['블록 부피'] = bl.volume(); R['블록 크기'] = bt.extents.tolist()
print('블록', np.round(bt.extents, 1), round(bl.volume()/1000, 2), 'cm3'); m = man(trimesh.Trimesh(bt.vertices*[1, -1, 1]+[0, 2*Y, 0], bt.faces[:, ::-1])); r = m.translate([-X, -Y, 0]).rotate([0, 0, 0]); q = bl.translate([-X, -Y, 0]).rotate([0, 0, 180]); ok('블록 왼쪽 = 오른쪽을 돌린 것', (r-q).volume()+(q-r).volume() < 1, (r-q).volume()+(q-r).volume())
print('실패', bad); R['실패'] = bad
if len(A) > 2: json.dump(R, open(A[2], 'w', encoding='utf8'), ensure_ascii=False, indent=1, default=float)
