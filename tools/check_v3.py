"""v3 STL 검사 (저장된 파일을 다시 읽어서 잼). 쓰는 법: python tools/check_v3.py [v2] [v3] [결과.json]
관은 페이지 치수의 실제 지름으로 따로 만든다 (make_v3 의 구멍 도형을 쓰지 않음)."""
import sys, json, pathlib, hashlib, math
import numpy as np, trimesh, manifold3d as m3
from collections import Counter
from shapely.geometry import Polygon, Point
from shapely.ops import unary_union
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import v3_params, make_v3; C = make_v3.CP     # 클램프 핀 자리·크기
DESK = pathlib.Path.home()/'Desktop'
A = sys.argv[1:]; V2 = pathlib.Path(A[0]) if A else make_v3.SRC; V3 = pathlib.Path(A[1]) if len(A) > 1 else make_v3.OUT
p = v3_params.read(); R = {}; bad = []
BA_ = make_v3.BAT; p.update(bat=[BA_['L'], BA_['W'], BA_['H']], batX0=BA_['x0'], batZ0=BA_['z0'])      # 12-20: 배터리 칸 (임시) = 들어가는 가장 큰 상자. 페이지 값 153x45x34 는 755 g 6S 로 말이 안 됨
def ok(n, c, v=''): print('OK  ' if c else 'FAIL', n, v); R[n] = [bool(c), str(v)]; c or bad.append(n)
def ld(f): t = trimesh.load(f); return t
def man(t):
    t = trimesh.Trimesh(t.vertices, t.faces, process=True)
    if t.volume < 0: t.invert()
    m = m3.Manifold(m3.Mesh(np.asarray(t.vertices, np.float32), np.asarray(t.faces, np.uint32))); assert m.status() == m3.Error.NoError, m.status(); return m
def cyl(a, b, d): return man(trimesh.creation.cylinder(radius=d/2, segment=[a, b], sections=180))
one = lambda d, g: next(iter(sorted(d.glob(g))))
fs = sorted(V3.glob('*.stl')); new = [f for f in fs if f.name[:3] in ('01_', '02_', '03_', '11_', '12_', '13_', '19_', '20_', '21_', '22_', '23_', '24_', '26_', '27_', '28_', '29_', '30_', '31_', '32_', '33_', '06_', '07_', '08_', '34_', '36_', '38_', '40_', '10_')]
for f in new:
    t = ld(f); ok('닫힘+양의 부피 '+f.name, t.is_watertight and t.is_winding_consistent and t.volume > 0 and t.body_count == 1, f'{t.volume/1000:.2f} cm3, 덩어리 {t.body_count}')
    if '한덩어리' not in f.name: ok('240 안 '+f.name, max(t.extents) <= 240, np.round(t.extents, 1))
for f in sorted(V2.glob('*.stl')):
    if f.name[:3] not in ('01_', '02_', '03_', '05_', '15_', '19_'): ok('v2 와 같은 파일 '+f.name, hashlib.md5(f.read_bytes()).digest() == hashlib.md5((V3/f.name).read_bytes()).digest()) if f.name[:3] in ('04_', ) else None
CLN = [f for f in sorted(V2.glob('*.stl')) if f.name[:3] not in ('01_', '02_', '03_', '04_', '05_', '06_', '07_', '08_', '09_', '19_', '10_')+make_v3.TAIL_OLD]      # 12-24: 10 은 새 설계 (나사로 묶는 뒤 뚜껑) 와 따로 견줌
def solidof(t): return m3.Manifold.batch_boolean([man(q) for q in t.split(only_watertight=False) if abs(q.volume) > 1], m3.OpType.Add)
tri = lambda t: sorted(map(tuple, np.round(t.triangles_center, 3)))
for f in CLN:      # 12-20 검사: 원본은 면 방향이 안쪽이거나 안 닫힘 -> 내보낸 파일은 깨끗하고 모양은 같아야 함
    a_, t = ld(f), ld(V3/f.name); ok('닫힘·면 방향 바깥 '+f.name, t.is_watertight and t.is_winding_consistent and all(q.volume > 0 for q in t.split(only_watertight=False)), f'한 줄로 납작한 삼각형 {int((t.area_faces <= 0).sum())}개 (원본부터, 모양에 영향 없음)')
    if f.name[:3] in ('10_',): s0_, s1_ = solidof(a_), solidof(t); d_ = (s0_-s1_).volume()+(s1_-s0_).volume()
    else: a_ = trimesh.util.concatenate([q for q in a_.split(only_watertight=False) if abs(q.volume) > 1]); d_ = 0. if tri(a_) == tri(t) else 99.
    ok('원본과 같은 모양 '+f.name, d_ < .1 and np.abs(a_.bounds-t.bounds).max() < 1e-3, f'다른 부피 {d_:.3f} mm3')
wt = ld(one(V3, '02_날개_오른쪽*')); lt = ld(one(V3, '02_날개_왼쪽*')); rt = ld(one(V2, '02_*+Y*')); w = man(wt); raw = man(rt)
half = lambda m: m ^ m3.Manifold.cube([900, 2000, 300]).translate([-100, 56, -50])      # 몸통 밖
dB = np.abs(np.array(half(w).bounding_box())-half(raw).bounding_box()).max(); ok('몸통 밖 겉크기 = v2', dB < 2e-3, f'{dB:.4f}'); ok('새 날개가 v2 날개 안', (w-raw).volume() < .5, f'{(w-raw).volume():.3f} mm3'); print('뿌리 바뀐 크기', np.round(wt.bounds-rt.bounds, 2).tolist())
mv = lambda t: np.array(sorted(map(tuple, np.round(t.vertices, 3))))
a, b = mv(wt), mv(trimesh.Trimesh(lt.vertices*[1, -1, 1], lt.faces, process=False)); import pitot as PI; pc_ = PI.cuts(raw); lm_ = man(trimesh.Trimesh(lt.vertices*[1, -1, 1], lt.faces[:, ::-1], process=False)); q_ = lm_-pc_; ok('왼쪽 = 오른쪽 거울 (오른쪽은 피토 자리만 더 팜)', (q_-w).volume()+(w-q_).volume() < 2 and (w-lm_).volume() < .5, f'{(q_-w).volume()+(w-q_).volume():.3f} mm3')
# 허브 (블록) 를 비행기 자리로: 출력 (z,x,y) -> (x,y,z). 자리는 페이지 붐·스파와 HUB 거리로 잡음
X, Z, Y, BZ = p['sparX'], p['sparZ'], p['boomY'], p['boomZ']; E = p['sparEnd']; oa, ob = np.array([X, p['oA'][1], Z]), np.array([X, p['oB'][1], Z])   # 바깥 관 = 안쪽 관과 한 줄 (v3)
assert p['dih'] == 0; R['페이지 바깥 관 축과 차이'] = [float(np.hypot(*(np.array(p[k])[[0, 2]]-[X, Z]))) for k in ('oA', 'oB')]; print('페이지 바깥 관 축과 차이', R['페이지 바깥 관 축과 차이'])
HB_ = make_v3.HUB; hxa, hxb, hx0, hx1 = make_v3.hub_x(); bt = ld(one(V3, '20_*오른쪽*')); v = bt.vertices[:, [1, 2, 0]]; bt = trimesh.Trimesh(v, bt.faces, process=False)
bt.apply_translation([hx0-bt.bounds[0][0], Y-HB_['yin']-bt.bounds[0][1], BZ-HB_['pad']-bt.bounds[0][2]]); bl = man(bt)
tubes = {'안쪽 스파 Ø20': cyl((X, 0, Z), (X, E, Z), p['sparD']), '바깥 스파 Ø14': cyl(oa, ob, p['oSparD']), '핀 Ø10': cyl((C['x'], C['y0'], C['z']), (C['x'], C['y0']+C['L'], C['z']), C['d']),
         '붐 Ø25': cyl((p['boomX0'], Y, BZ), (hxa, Y, BZ), p['boomD'])+cyl((hxb, Y, BZ), (p['boomX1'], Y, BZ), p['boomD'])}      # 12-19: 앞·뒤 관 2개
u = (ob-oa)/np.linalg.norm(ob-oa)
AL_ = make_v3.ROD_AL; tubes[f'Al 봉 Ø{AL_:.0f} (안 100 + 바깥 100)'] = cyl((X, E+3.75-100, Z), (X, E+3.75, Z), AL_)+cyl(oa, oa+u*100, AL_)
for n, t in tubes.items():
    for m, s in (('날개', w), ('블록', bl)):
        ok(f'{n} 과 {m} 겹침 0', (t^s).volume() < 1e-3, f'{(t^s).volume():.4f} mm3, 틈 {t.min_gap(s, 30):.2f} mm')
ok('블록 ↔ 날개 겹침 0', (bl^w).volume() < 1e-3, f'{(bl^w).volume():.4f} mm3, 최소 틈 {bl.min_gap(w, 5):.2f}')
servo = man(ld(one(V3, '04_*+Y*'))); ok('블록 ↔ 서보 주머니', bl.min_gap(servo, 200) > 5, f'{bl.min_gap(servo, 200):.1f} mm'); ok('스파 구멍 ↔ 서보 주머니', min(t.min_gap(servo, 200) for t in tubes.values()) > 5, f'{min(t.min_gap(servo, 200) for k, t in tubes.items() if "붐" not in k):.1f} mm')
ay = ld(one(V2, '03_*+Y*')).bounds[0][1]; ok('블록 ↔ 에일러론 (y 간격)', ay > bt.bounds[1][1]+5, f'{ay-bt.bounds[1][1]:.1f} mm')
# 조립: 블록을 밑에서 똑바로 올림 / 스파를 뿌리에서 밀어 넣음 / 붐을 앞에서 밀어 넣음 / 드라이버
ok('블록 밑에서 끼우기 (40 mm 내림, 2 mm 씩)', max((bl.translate([0, 0, -d])^w).volume() for d in range(0, 42, 2)) < 1e-3)
ok('안쪽 스파를 뿌리에서 밀기', (cyl((X, -400, Z), (X, E, Z), 20)^(w+bl)).volume() < 1e-3)
import make_boom_mounts as BM; DG = make_v3.design(p); CO = []      # 저장된 관 고리를 비행기 자리로
for n_ in ('FR', 'RR') if DG['collars'] else ():
    g_ = ld(one(V3, f'24_*_{n_}_*')); v = g_.vertices; v = np.c_[v[:, 2], v[:, 0], v[:, 1]] if n_ == 'FR' else np.c_[-v[:, 2], v[:, 1], v[:, 0]]; g_ = trimesh.Trimesh(v, g_.faces, process=False); r_ = DG['collars'][n_]; g_.apply_translation(np.array(r_.bounding_box()[:3])-g_.bounds[0]); g_ = man(g_); ok(f'관 고리 {n_} = 설계', (g_-r_).volume()+(r_-g_).volume() < 1); CO.append(g_)
ESCs = [BM.esc(p, k, L_) for k in (0, 1) for L_ in (BM.ESC[0], BM.ESC_LONG)]; fr, re_ = cyl((p['boomX0'], Y, BZ), (hxa, Y, BZ), 25), cyl((hxb, Y, BZ), (p['boomX1'], Y, BZ), 25)
CO or CO.extend([m3.Manifold()]*2)      # 12-26 허브 h9: 고리 없음 (관을 에폭시로 붙임)
if DG['collars']: ok('관 고리 ↔ 허브·날개 겹침 0', max((g_^(w+bl)).volume() for g_ in CO) < 1e-3, [round(g_.min_gap(bl, 5), 3) for g_ in CO])
wbe = (w ^ m3.Manifold.cube([900, 90, 60]).translate([-300, Y-45, 25]))+bl+ESCs[1]+ESCs[3]      # 붐 둘레만 (빠르게)
for n_, t_, g_, s_ in (('앞', fr, CO[0], -1), ('뒤', re_, CO[1], 1)): ok(f'{n_} 붐 빼기·넣기 (고리 붙은 채, ESC 있음, 2 mm 씩)', max(((t_+g_).translate([s_*d, 0, 0])^wbe).volume() for d in range(0, 480, 2)) < 1e-3)
tw_ = lambda g_, a: g_.translate([0, -Y, -BZ]).rotate([a, 0, 0]).translate([0, Y, BZ])
for n_, g_, s_ in (('앞', CO[0], 1), ('뒤', CO[1], -1)) if DG['collars'] else (): q_ = [next((a for a in np.arange(.1, 5, .1) if (tw_(g_, k*a)^bl).volume() > .01), 99) for k in (1, -1)]; R[f'고리 도는 각 {n_}'] = [float(v_) for v_ in q_]; ok(f'{n_} 붐 되돌아오는 각 1도 안', max(q_) <= 1.0, f'{np.round(q_, 1)} 도')
ok('관이 턱에서 멈춤', (fr.translate([1, 0, 0])^bl).volume() > 10 and (re_.translate([-1, 0, 0])^bl).volume() > 10); ok('ESC ↔ 허브·날개·붐·고리 겹침 0 (길이 55.6 / 68)', max((e_^(w+bl+tubes['붐 Ø25']+CO[0]+CO[1])).volume() for e_ in ESCs) < 1e-3 and (ESCs[1]^ESCs[3]).volume() == 0, f'ESC 사이 {ESCs[0].min_gap(ESCs[2], 200):.1f} / {ESCs[1].min_gap(ESCs[3], 200):.1f} mm')
for k_ in (0, 1):
    m_ = BM.bead(BM.motor_path(p, k_), 9.7); ok(f'모터선 3가닥 Ø9.7 관 속 ~ 선 방 ~ 밑 {"앞뒤"[k_]}', (m_^(bl+w+ESCs[1]+ESCs[3])).volume() < .05, f'{(m_^(bl+w)).volume():.3f}')
for k_ in (0, 1):      # 불릿 커넥터 하나 (수축튜브 포함 Ø6.5 x 18, 가정) 가 선 방에서 90도 꺾여 관으로 들어가는가: 관 속 (관 안지름 23)
    s_ = 1 if k_ == 0 else -1; xe = hxa if k_ == 0 else hxb; obs_ = bl+(cyl((xe-s_*60, Y, BZ), (xe, Y, BZ), 25)-cyl((xe-s_*61, Y, BZ), (xe+s_, Y, BZ), 23)); pl = lambda a, dx, dz: cyl((xe+s_*dx-s_*9*math.cos(a), Y, BZ+dz+9*math.sin(a)), (xe+s_*dx+s_*9*math.cos(a), Y, BZ+dz-9*math.sin(a)), 6.5)
    fr_ = {(i, dx, dz) for i in range(0, 10) for dx in range(-14, 24, 2) for dz in range(-30, 8, 2) if (pl(math.radians(10*i), dx, dz)^obs_).volume() < 1e-3}; st_ = [q for q in fr_ if q[0] == 0 and q[1] == -14]; seen_ = set(st_); dq_ = list(st_); hit_ = False
    while dq_ and not hit_:
        c_ = dq_.pop(); hit_ = c_[2] <= -28
        for d_ in ((1, 0, 0), (-1, 0, 0), (0, 2, 0), (0, -2, 0), (0, 0, 2), (0, 0, -2)):
            q_ = tuple(int(v_) for v_ in np.add(c_, d_))
            if q_ in fr_ and q_ not in seen_: seen_.add(q_); dq_.append(q_)
    ok(f'불릿 커넥터 Ø6.5 x 18 이 선 방 → 관 속 {"앞뒤"[k_]}', hit_, f'{len(fr_)} 자리')
hs_ = make_v3.hub_screws(); ys_, zh = Y+HB_['sy'], BZ-HB_['seat']
for s in hs_: ok(f'육각 드라이버 Ø6 x 100 길 (밑에서, ESC 있음) x{s:.0f}', (cyl((s, ys_, zh-100), (s, ys_, zh-.05), 6)^(bl+w+tubes['붐 Ø25']+ESCs[1]+ESCs[3])).volume() < 1e-3)
INS_L = 5.7      # 인서트 길이 (가정: M3x5.7). 자리 = 저장된 STL 에서 구멍이 Ø3.4 → Ø4.0 으로 바뀌는 높이부터 위로
for s in hs_:
    q_ = cyl((s, ys_, zh), (s, ys_, zh+20), 3); top_ = (bl^cyl((s, ys_, BZ), (s, ys_, BZ+30), 5.5)).bounding_box()[5]; sh_ = next(z_ for z_ in np.arange(BZ+1, BZ+9, .1) if (cyl((s, ys_, z_), (s, ys_, z_+.05), 3.9)^bl).volume() < 1e-4); en_ = min(zh+20, sh_+INS_L)-sh_
    ok(f'M3x20 나사 ↔ 붐·날개·허브, 인서트에 5 mm 넘게 x{s:.0f}', q_.min_gap(tubes['붐 Ø25'], 20) > 1 and q_.min_gap(w, 20) > 1 and (q_^bl).volume() < 1e-3 and en_ >= 5 and sh_+INS_L <= top_+.3, f"관까지 {q_.min_gap(tubes['붐 Ø25'], 20):.2f}, 날개까지 {q_.min_gap(w, 20):.2f}, 물림 {en_:.1f}, 인서트 자리 깊이 {top_-sh_:.1f} mm")
# 구멍 중심 / 살 두께 (날개 단면)
def sec(t, y):
    s = t.section(plane_origin=[0, y, 0], plane_normal=[0, 1, 0]); return [Polygon(l[:, [0, 2]]) for l in s.discrete]
def axis(y): return (np.array([X, Z]), p['sparD']) if y <= E else ((oa+(ob-oa)*(y-oa[1])/(ob[1]-oa[1]))[[0, 2]], p['oSparD'])
R['stations'] = []; print('  y     구멍중심 오차  지름   날개두께  살(구멍~겉면 최소)')
Yb = p['boomY']; SY0 = trimesh.load(next(V2.glob('04_*+Y*'))).bounds[0][1]     # 12-19: 붐·서보 주머니에 기대는 자리는 이 둘에서 계산 (예전 붐 322.5, 주머니 414.88, 스파 끝 375)
for y in (60, 120, 200, 280, 300, int(Yb-22.5), int(Yb+22.5), int(E-5), int(E+10), 430, 500, 580, 640, 661, 720, 776, 785, 850, int(ob[1]-5)):
    c, D = axis(y); L = sec(wt, y); out = max(L, key=lambda q: q.area); hs = [q for q in L if q is not out and q.centroid.distance(Point(c)) < 2]
    assert len(hs) == 1, (y, len(hs)); h = hs[0]; e = np.hypot(*(np.array(h.centroid.coords[0])-c)); skin = h.distance(out.exterior); dia = 2*np.sqrt(h.area/np.pi)
    R['stations'].append([y, round(float(e), 3), round(dia, 2), round(skin, 2)]); print(f'{y:5d}  {e:.3f}  {dia:.2f}  {skin:.2f}'); ok(f'구멍 중심 y={y}', e < 0.05, f'{e:.3f}')
for y in (60, 90, 118): 
    L = sec(wt, y); out = max(L, key=lambda q: q.area); h = min(L, key=lambda q: q.centroid.distance(Point(C['x'], C['z']))); print('핀 y', y, 'Ø%.2f 살 %.2f 중심 %.3f' % (2*np.sqrt(h.area/np.pi), h.distance(out.exterior), h.centroid.distance(Point(C['x'], C['z'])))); R[f'pin{y}'] = h.distance(out.exterior)
# 주머니 자리: 윗껍질 두께, 블록 고리 두께
L = sec(wt, Y); ro = max(sec(rt, Y), key=lambda q: q.area); rem = unary_union(L); pk = ro.difference(rem)
pts = [q for g in getattr(pk, 'geoms', [pk]) for q in np.array(g.exterior.segmentize(0.3).coords) if q[1] > Z]; up = ro.exterior
R['주머니 위 살'] = min(up.distance(Point(q)) for q in pts); print('주머니 위 날개 살 최소', round(R['주머니 위 살'], 2))
R['허브 ↔ 날개 뒷전'] = float(ro.bounds[2]-bt.bounds[1][0])
# 부피
rv = raw.volume()-w.volume(); y0 = 39.4
parts = {n: (raw^(t)).volume() for n, t in {'안쪽': cyl((X, 30, Z), (X, E+.5, Z), 20.4), '바깥': cyl(oa-u*3.25, ob+u, p['oSparD']+.4), '핀': cyl((C['x'], 30, C['z']), (C['x'], 121, C['z']), 10.3)}.items()}
R['부피'] = dict(뺀=rv, **parts); print('뺀 부피', round(rv/1000, 2), {k: round(v/1000, 2) for k, v in parts.items()}, '주머니+홈(나머지 추정)', round((rv-sum(parts.values()))/1000, 2))
ps = [ld(f) for f in fs if '날개조각_오른쪽' in f.name]; sv = (raw^servo).volume(); R['조각합'] = sum(t.volume for t in ps); print('조각 합', round(R['조각합']/1000, 2), '한덩어리', round(wt.volume/1000, 2), '서보', round(sv/1000, 2))
r_w = trimesh.Trimesh(lt.vertices*[1, -1, 1], lt.faces[:, ::-1], process=False)
for a_, b_ in zip([f for f in fs if '날개조각_오른쪽' in f.name], [f for f in fs if '날개조각_왼쪽' in f.name]):
    q, r = ld(a_), ld(b_); k_ = int(a_.name.split('of5')[0][-1])-1; yk = [0]+[c_ or make_v3.design(p)['pocketY'][1] for c_ in make_v3.CUTS]+[2000]; dp = ((man(r_w)-servo)^pc_^m3.Manifold.cube([900, yk[k_+1]-yk[k_], 300]).translate([-100, yk[k_], -50])).volume() if k_ > 1 else 0; ok('거울 '+a_.name[:16]+(' (피토 자리 빼고)' if dp else ''), abs(q.volume+dp-r.volume) < 30 and np.allclose(sorted(q.extents), sorted(r.extents), atol=1e-3), f'{q.volume/1000:.2f}')
# ---- 에일러론 조각: 저장된 출력 자세 -> 비행기 자리로 되돌려 v2 원본과 비교
at = ld(one(V2, '03_*+Y*')); at.merge_vertices(); at.fix_normals(); ar = man(at); AY = make_v3.AIL['y']
def ail(side, n):      # 오른쪽 안쪽·왼쪽 바깥쪽: z = -y / 나머지: 출력 (x,y,z) -> 비행기 (y,z,x)
    t = ld(one(V3, f'03_에일러론조각_{side}_{n}*')); v = t.vertices; d = (side == '오른쪽') == (n == '안쪽'); v = np.c_[v[:, 0], -v[:, 2], v[:, 1]] if d else v[:, [1, 2, 0]]
    t = trimesh.Trimesh(v, t.faces, process=False); s = 1 if side == '오른쪽' else -1; L, H = (at.bounds[0][1], AY) if n == '안쪽' else (AY, at.bounds[1][1])
    ref = ar ^ m3.Manifold.cube([900, H-L, 300]).translate([0, L, -50]); rb = np.array(ref.bounding_box()); lo = np.array([rb[0], min(s*L, s*H), rb[2]]); t.apply_translation(lo-t.bounds[0]); return t, ref, s
for side in ('오른쪽', '왼쪽'):
    for n in ('안쪽', '바깥쪽'):
        t, ref, s = ail(side, n); m = man(t).mirror([0, 1, 0]) if s < 0 else man(t); rods = [cyl((x, AY-15, z), (x, AY+15, z), 3) for x, z in make_v3.AIL['rods']]
        ok(f'에일러론 {side} {n}: 원본 안, 봉 구멍만 다름', (m-ref).volume() < .5 and abs((ref-m).volume()-2*(math.pi*1.6**2*15+math.pi*1.6**3/3)) < 3, f'밖 {(m-ref).volume():.3f}, 뺀 {(ref-m).volume():.1f} mm3')
        ok(f'에일러론 {side} {n}: Ø3 봉 2개 겹침 0', sum((r_^m).volume() for r_ in rods) < 1e-3)
        g = ld(one(V3, f'03_에일러론조각_{side}_{n}*')); dn = (g.face_normals[:, 2] < -math.cos(math.radians(45))-1e-3) & (g.triangles_center[:, 2] > .05); oh = float(g.area_faces[dn].sum()); ok(f'에일러론 {side} {n}: 45도 넘게 뜬 면 0', oh < .5, f'{oh:.2f} mm2, 바닥 {g.area_faces[(g.face_normals[:, 2] < -.99) & (g.triangles_center[:, 2] < .05)].sum():.0f} mm2')
        q = sec(t, s*AY-s*(1 if n == '안쪽' else -1)*3); out = max(q, key=lambda k: k.area); hs = [k for k in q if k is not out]; ok(f'에일러론 {side} {n}: 봉 구멍 2개, 살 1.5 넘음', len(hs) == 2 and min(h.distance(out.exterior) for h in hs) > 1.5, [round(h.distance(out.exterior), 2) for h in hs])
ok('에일러론 ↔ 날개 겹침 0', (ar^w).volume() < 1, f'{(ar^w).volume():.2f} mm3, 틈 {ar.min_gap(w, 20):.2f}')
# ---- 몸통: 출력 자세 -> 비행기 자리 (x 는 분할 자리, y 는 가운데, z 는 v2 겉모양 바닥에 맞춤)
O = man(max(ld(one(V2, '01_*')).split(only_watertight=False), key=lambda t: abs(t.volume))); CUT = [-63.75, *make_v3.BCUT[1:4], 630.0]
def place(f, down, x0, x1, zr):      # down=+1: 꼬리 쪽이 바닥
    t = ld(f); v = t.vertices; w_ = np.c_[(x1-v[:, 2]) if down > 0 else (x0+v[:, 2]), (v[:, 1] if down > 0 else v[:, 0]), (v[:, 0] if down > 0 else v[:, 1])]
    t = trimesh.Trimesh(w_, t.faces, process=False); t.apply_translation([0, -t.bounds[:, 1].mean(), zr-t.bounds[0][2]]); return man(t)
slab = lambda a, b: O ^ m3.Manifold.cube([b-a, 300, 300]).translate([a, -150, -100])
BP = []
def zfit(q0):                        # 조각의 가장 낮은 점이 겉모양 바닥보다 조금 높을 수 있음 (바닥 홈 0.019, 코 곡선 끝 0.006 등) -> 0~0.03 에서 밖으로 나간 부피가 가장 작은 높이 (삼분 탐색)
    f = lambda d: (q0.translate([0, 0, d])-O).volume(); a, b = 0.0, 0.03
    for _ in range(30):
        m1, m2 = a+(b-a)/3, b-(b-a)/3
        if f(m1) <= f(m2): b = m2
        else: a = m1
    return min((q0.translate([0, 0, d]) for d in (0, .0192433, (a+b)/2)), key=lambda q: (q-O).volume())
for i in range(4):
    zr = slab(CUT[i], CUT[i+1]).bounding_box()[2]; BP.append(zfit(place(one(V3, f'01_몸통조각_{i+1}of4*'), (1, -1, 1, -1)[i], CUT[i], CUT[i+1], zr)))
LP_ = {(x_, s_*37.): v_ for x_, v_ in ((104.5, 30.), (300.5, 50.)) for s_ in (1, -1)}      # 12-26 예외 = 다리 받침 07 이 덮는 네 자리만: (x, y) 와 부피 상한 mm3 를 여기 직접 적음 (설계값을 안 읽음). 다른 곳의 한도 1.0 은 그대로
LZ_ = {k_: cube(12.6, 11.1, 1.5, k_[0]-7.05, -.06).translate([0, k_[1], 0]) for k_ in LP_}
for i, q in enumerate(BP): d_ = q-O; e_ = d_-un(list(LZ_.values())) if i == 1 else d_; ok(f'몸통 조각 {i+1} 이 v2 겉모양 안', e_.volume() < 1.0, f'{e_.volume():.3f} mm3')
LV_ = {k_: round((BP[1]^LZ_[k_]).volume()-(BP[1]^LZ_[k_]^O).volume(), 1) for k_ in LP_}; ok('다리 받침 자리 네 곳: 겉모양 밖 살이 상한 안, 밑면 z -0.06 위', all(5 < LV_[k_] < LP_[k_] for k_ in LP_) and BP[1].bounding_box()[2] > -.06, str(LV_))
for i in range(3): ok(f'몸통 조각 {i+1}↔{i+2} 겹침 0', (BP[i]^BP[i+1]).volume() < 0.5, f'{(BP[i]^BP[i+1]).volume():.3f}')
BD = BP[0]+BP[1]+BP[2]+BP[3]; R['몸통 부피'] = [q.volume() for q in BP]
import rootconn as RC; HBd, HWd, FE, MA = RC.holder_body(), RC.holder_wing(), RC.female(), RC.male(); BS = HBd+FE; WS = HWd+MA; RCB = BS+BS.mirror([0, 1, 0]); RCW = WS+WS.mirror([0, 1, 0])      # 12-20 뿌리 커넥터 (몸통 쪽 꽂이+암, 날개 쪽 꽂이+수), 좌우
def fit(f, x0):                      # 고리: 겹치지 않는 높이가 있는가 (0.05 mm 씩)
    win = []; best = (9, None)
    for z in np.arange(0, 30, .02):
        o = (place(f, -1, x0, 0, z)^BD).volume(); best = min(best, (round(o, 3), z))
        if o < 1e-3: win.append(z)
        elif win: break
    return (place(f, -1, x0, 0, np.mean(win)), round(float(np.mean(win)), 2)) if win else (None, best)     # 맞는 범위의 가운데
R12_ = make_v3.RING12; X12_ = CUT[1]-R12_['a']-(min(ld(one(V3, '01_몸통_이음고리_조각1-2*')).extents)-R12_['a']-R12_['b'])/2      # 고리 앞 끝 x. 12-26: 앞뒤로 비스듬히 겹치는 혀 (VTOL_SCARF) 가 같은 길이로 더 나옴
for f, x0, n in ((one(V3, '01_몸통_이음고리_조각1-2*'), X12_, '1-2'), (one(V3, '01_몸통_이음고리_조각3-4*'), 461, '3-4')):
    g, z = fit(f, x0); ok(f'이음 고리 {n} 들어감', g is not None, f'z {z}, 틈 {g.min_gap(BD, 3):.3f}' if g else z)
wl = man(lt)
for n, m in (('오른쪽', w), ('왼쪽', wl)): ok(f'날개 {n} ↔ 몸통 겹침 0 (속 찬 겉모양)', (m^O).volume() < 1e-2, f'{(m^O).volume():.4f} mm3, 틈 {m.min_gap(O, 3):.2f}')
sy = lambda s: m3.Manifold.mirror(s, [0, 1, 0]); SP = cyl((X, -E, Z), (X, E, Z), p['sparD'])
ok(f'스파 {2*E:.0f} mm 한 개가 몸통을 지나감 (겹침 0)', (SP^BD).volume() < 1e-3, f'{(SP^BD).volume():.4f} mm3, 틈 {SP.min_gap(BD, 3):.2f}')
ok('스파를 옆에서 밀어 넣기', (cyl((X, -900, Z), (X, 900, Z), 20)^BD).volume() < 1e-3)
for n, s in (('오른쪽', 1), ('왼쪽', -1)):
    pn = cyl((C['x'], s*C['y0'], C['z']), (C['x'], s*120, C['z']), C['d']); ok(f'핀 {n} ↔ 몸통 겹침 0', (pn^BD).volume() < 1e-3, f'틈 {pn.min_gap(BD, 3):.2f}')
old = cyl((308.861, -60, 70.497), (308.861, 60, 70.497), 6)-m3.Manifold.cube([40, 98, 40]).translate([290, -49, 50]); ok('예전 Ø6.3 핀 구멍 없음', (old^(O-BD)).volume() < 1, f'{(old^(O-BD)).volume():.2f}')
hole = [g_ for g_ in (SP, )]
for y in (0, 25, 45): 
    q = trimesh.Trimesh(*(lambda g_: (g_.vert_properties[:, :3], g_.tri_verts))(BD.to_mesh())).section(plane_origin=[0, y, 0], plane_normal=[0, 1, 0]); ds = [Polygon(l[:, [0, 2]]) for l in q.discrete]; h = [k for k in ds if k.contains(Point(X, Z)) and k.area < 600]; ok(f'몸통 스파 통 y={y} 막힌 고리', len(h) == 1, f'구멍 넓이 {h[0].area:.1f}' if h else '없음')
# 배터리 길 (뒤 뚜껑으로): 옆에서 본 격자 탐색, 배터리 폭 +1 안의 모든 것을 장애물로
from collections import deque; import shapely; from shapely.affinity import rotate
LB, WB, HB = p['bat']
def way(L_, W_, H_, x0, z0, extra=None):      # 상자를 제자리 (앞 끝 x0, 밑면 z0) 에서 위로 빼는 길. 옆모습 격자 2 mm, 4도
    ob = BD+SP+RCB if extra is None else BD+SP+RCB+extra; g = None      # 12-20: 몸통 쪽 커넥터도 장애물
    pr = (ob ^ m3.Manifold.cube([530, W_+1, 130]).translate([-65, -(W_+1)/2, -10])).rotate([90, 0, 0]).project()
    for q in pr.to_polygons(): k = Polygon(q).buffer(0); g = k if g is None else g.symmetric_difference(k)
    if g.bounds[1] < -50: g = shapely.affinity.scale(g, 1, -1, origin=(0, 0))
    shapely.prepare(g); gx, gz, ga = np.arange(0, 340, 2.), np.arange(14, 190, 2.), np.arange(-80, 81, 4.); fr = np.zeros((len(gx), len(gz), len(ga)), bool); xx, zz = np.meshgrid(gx, gz, indexing='ij')
    for k, a_ in enumerate(ga): r = np.array(rotate(shapely.box(-L_/2, -H_/2, L_/2, H_/2), a_).exterior.coords); fr[:, :, k] = ~shapely.intersects(g, shapely.polygons(r[None]+np.stack([xx.ravel(), zz.ravel()], 1)[:, None])).reshape(xx.shape)
    st = [(i, j, int(np.abs(ga).argmin())) for i in np.argsort(np.abs(gx-x0-L_/2))[:2] for j in np.argsort(np.abs(gz-z0-H_/2))[:2]]; st = [t_ for t_ in st if fr[t_]]
    if not st: return None
    i0 = tuple(int(v) for v in st[0]); seen = {i0: None}; dq = deque([i0]); hit = None
    while dq:
        s_ = dq.popleft()
        if gz[s_[1]] > 180: hit = s_; break
        for d_ in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)):
            n_ = tuple(int(v) for v in np.add(s_, d_))
            if all(0 <= n_[i] < fr.shape[i] for i in range(3)) and n_ not in seen and fr[n_]: seen[n_] = s_; dq.append(n_)
    path = []; s_ = hit
    while s_: path.append([float(gx[s_[0]]), float(gz[s_[1]]), float(ga[s_[2]])]); s_ = seen[s_]
    return path[::-1] or None
pt_ = way(LB, WB, HB, p['batX0'], p['batZ0']); R['배터리 길'] = pt_; ok(f'배터리 ({LB:.0f}x{WB:.0f}x{HB:.0f}) 를 뒤 뚜껑으로 넣고 앞으로 밀기 (폰·전장 빼고)', pt_, pt_ and pt_[::16])
# 폰 (Galaxy S24 147 x 70.6 x 7.6): 세 자리 비교 (보고용)
PL_, PW_, PT_ = 147.0, 70.6, 7.6; BOS = 17.63; cube = lambda L_, W_, H_, x0, z0: m3.Manifold.cube([L_, W_, H_]).translate([x0, -W_/2, z0]); tv = lambda a, b: round((a^b).volume(), 1)
bot = (BD ^ m3.Manifold.cube([28, 40, 37]).translate([X-14, -20, 40])).bounding_box()[2]
def phone(n, x0, z0, bz):             # bz = 배터리 밑면
    P_, B_ = cube(PL_, PW_, PT_, x0, z0), cube(LB, WB, HB, p['batX0'], bz); d = dict(폰=[x0, x0+PL_, z0, round(z0+PT_, 1)], 폰몸통겹침=tv(P_, BD), 폰배터리겹침=tv(P_, B_), 앞뒤겹침길이=round(max(0, min(x0+PL_, p['batX0']+LB)-max(x0, p['batX0'])), 1),
        배터리몸통겹침=tv(B_, BD), 스파통까지=round(bot-bz-HB, 2), 뚜껑까지=round(P_.min_gap(LDc, 200), 1)); q = B_.translate([0, 0, .05])
    d['배터리 빼기 (폰 그대로)'] = bool(way(LB, WB, HB, p['batX0'], bz, P_)); d['폰 빼기 (배터리 그대로)'] = bool(way(PL_, PW_, PT_, x0, z0, B_)); R['폰 '+n] = d; print('폰', n, d)
LDc = m3.Manifold.batch_boolean([man(c) for c in ld(one(V3, '10_*')).split(only_watertight=False)], m3.OpType.Add)
phone('페이지 자리', 63.75, p['batZ0'], p['batZ0'])
phone('A 보스 위, 배터리는 그 위', 129.0, BOS, BOS+PT_); phone('B 배터리 뒤, 보스 높이', round(p['batX0']+LB+3, 1), BOS, p['batZ0'])
bt_ = m3.Manifold.cube([LB, WB, HB]).translate([p['batX0'], -WB/2, p['batZ0']+.2]); ok('배터리 제자리 ↔ 몸통·스파', (bt_^(BD+SP)).volume() < 1e-3, f'스파 통까지 {bt_.min_gap(SP, 60):.1f}-3.2 mm')
lid = [man(c) for c in ld(one(V3, '10_*')).split(only_watertight=False)]; lv = sum((c^(BD+SP+w+wl)).volume() for c in lid); ok('뚜껑 ↔ 몸통·날개·스파 겹침', lv < 1, f'{lv:.3f} mm3')
LD = sum(lid[1:], lid[0]); PV = (214.5, 0, 89.1); obs = BD+w+wl+RCB+RCW       # (12-20 커넥터 포함) 앞 혀를 지붕 밑에 끼우는 뚜껑: 뒤를 들고 뒤로 뺌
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
# 12-24 뒤 뚜껑을 나사로 몸통에 묶음 (구조 해석 뒤)
HT_ = make_v3.HATCH; ld0_ = make_v3.rear_lid(p, V2); ok('뒤 뚜껑 = 설계', (LD-ld0_).volume()+(ld0_-LD).volume() < 1, f'{(LD-ld0_).volume()+(ld0_-LD).volume():.3f} mm3')
ok('뒤 뚜껑: 나사를 풀면 곧게 위로 빠짐 (날개 끼운 채)', max((LD.translate([0, 0, z_])^obs).volume() for z_ in np.arange(0, 60, 1.)) < v0+.1)
Ox_ = make_v3._outer(V2); hs_ = [(x_, s_*y_, make_v3._ztop(Ox_, x_, y_)) for x_, y_ in HT_['scr'] for s_ in ((1, -1) if y_ else (1,))]
def tilt_(m, x_, y_, z_): s_ = make_v3._ztop(Ox_, x_+3, abs(y_))-make_v3._ztop(Ox_, x_-3, abs(y_)); return m.rotate([0, -math.degrees(math.atan(s_/6)), 0]).translate([x_, y_, z_])
SC_ = [tilt_(cyl((0, 0, -8), (0, 0, -.2), 3)+m3.Manifold.cylinder(1.7, 1.5, 2.8, 48).translate([0, 0, -1.75]), *h_) for h_ in hs_]
ok(f'뒤 뚜껑 나사 {len(hs_)}개 (접시 M3x8): 뚜껑과 겹침 0, 머리가 겉면 아래', max((q_^LD).volume() for q_ in SC_) < .05 and max((q_^Ox_).volume()/q_.volume() for q_ in SC_) > .999, f'{max((q_^LD).volume() for q_ in SC_):.3f}')
ri_ = [(tilt_(cyl((0, 0, -7.5), (0, 0, -3.6), 8)-cyl((0, 0, -9), (0, 0, 0), HT_['ins']+.3), x_, y_, z_)-BD).volume()/(math.pi/4*(64-(HT_['ins']+.3)**2)*3.9) for x_, y_, z_ in hs_]; ok('뒤 뚜껑 인서트 (Ø4 구멍, 길이 4~5.7) 둘레 살 2 mm 참', max(ri_) < .12, np.round(ri_, 2).tolist())
sd_ = [tilt_(cyl((0, 0, .2), (0, 0, 80), 6), *h_) for h_ in hs_]; ok('뒤 뚜껑 나사 드라이버 길 (나사 축대로 Ø6, 날개 끼운 채)', max((q_^(BD+w+wl)).volume() for q_ in sd_) < 1e-3)
# 12-24 독립 검사: 뚜껑 구멍은 기울고 몸통 인서트 구멍은 곧아서 0.34~0.56 어긋났음 -> 저장된 두 STL 의 구멍을 따로 재서 한 축인지 봄 (설계 축을 믿지 않음)
def hole_axis(m, x_, y_, d_, zz):      # 저장된 메시에서 구멍 가운데를 두 높이 이상에서 재어 (z, x, y)
    o_ = []; ct_ = math.cos(math.atan((make_v3._ztop(Ox_, x_+3, abs(y_))-make_v3._ztop(Ox_, x_-3, abs(y_)))/6))      # 넓이 3 % 안 = 접시 자리에 걸친 단면은 뺌
    for z_ in zz:
        for c_ in m.slice(float(z_)).to_polygons():
            a_ = np.asarray(c_); A_ = .5*np.sum(a_[:, 0]*np.roll(a_[:, 1], -1)-np.roll(a_[:, 0], -1)*a_[:, 1])
            if A_ < 0 and abs(-A_*ct_-math.pi/4*d_*d_) < .03*math.pi/4*d_*d_: k_ = a_[:, 0]*np.roll(a_[:, 1], -1)-np.roll(a_[:, 0], -1)*a_[:, 1]; g_ = ((a_+np.roll(a_, -1, 0))*k_[:, None]).sum(0)/(6*A_); o_ += [(z_, *g_)] if math.hypot(*(g_-[x_, y_])) < 2.5 else []
    return np.array(o_)
of_ = []
for x_, y_, z_ in hs_:      # 몸통 구멍의 축을 곧은 줄로 맞추고, 뚜껑 구멍 높이까지 늘여 견줌
    a_, b_ = hole_axis(LD, x_, y_, HT_['hole'], np.arange(z_-5, z_, .05)), hole_axis(BD, x_, y_, HT_['ins'], np.arange(z_-10, z_-2, .1)); assert len(a_) > 2 and len(b_) > 4, (x_, y_, len(a_), len(b_)); of_.append(float(np.hypot(*[np.polyval(np.polyfit(b_[:, 0], b_[:, i_], 1), a_[:, 0])-a_[:, i_] for i_ in (1, 2)]).max()))
ok('뒤 뚜껑: 뚜껑 구멍과 몸통 인서트 구멍이 한 축 (저장된 STL 에서 따로 잰 가운데 차이 0.1 아래, 여유 0.2)', max(of_) < .1, np.round(of_, 2).tolist())
rs_ = [tilt_(cyl((0, 0, -9), (0, 0, 3), 3.1), *h_) for h_ in hs_]; ok('뒤 뚜껑: 곧은 나사 (Ø3.1) 하나가 뚜껑과 몸통을 함께 지나도 겹침 0', max((q_^(LD+BD)).volume() for q_ in rs_) < 1e-2, f'{max((q_^(LD+BD)).volume() for q_ in rs_):.3f}')
SCU_ = sum(SC_[1:], SC_[0]); ok('뒤 뚜껑 둘레 틈 (몸통 겉껍질과) 0.25 mm 넘음, 테두리에 얹힘 (0.3 내리면 닿음)', LD.min_gap(BD ^ (O_ := Ox_-make_v3.loft(p, p['wall'], 150, 420)), 3) >= .25 and (LD.translate([0, 0, -.3])^BD).volume() > 100, f'{LD.min_gap(BD ^ O_, 3):.2f} mm, {(LD.translate([0, 0, -.3])^BD).volume():.0f} mm3')
RG = fit(one(V3, '01_몸통_이음고리_조각3-4*'), 461)[0]; ZT = 46.5; T0 = p['L'] - p['tbIn']
tt = lambda d, x0=T0: cyl((x0, 0, ZT), (p['tail']['x1T']+60, 0, ZT), d)
ok('꼬리관 Ø22 끝까지 (몸통 + 고리)', (tt(22)^(BD+RG)).volume() < 1e-3, f'{(tt(22)^(BD+RG)).volume():.3f} mm3, 틈 {tt(22).min_gap(BD+RG, 3):.3f}')
ok('꼬리관 굵게 Ø22.3 으로도', (tt(22.3)^(BD+RG)).volume() < .05, f'{(tt(22.3)^(BD+RG)).volume():.3f}')
ok('꼬리관 뒤에서 밀기 (5 mm 씩)', max((cyl((T0+d, 0, ZT), (1100+d, 0, ZT), 22)^(BD+RG)).volume() for d in range(0, 190, 5)) < 1e-3)
pg = ld(one(V3, '19_*')); pv = pg.vertices[:, [2, 1, 0]]*[-1, 1, 1]; pg = trimesh.Trimesh(pv, pg.faces, process=False); po = ld(one(V2, '19_*')); pom = man(po); pg.apply_translation([po.bounds[0][0]-pg.bounds[0][0], -pg.bounds[:, 1].mean(), 0]); g0 = man(pg)
from scipy.optimize import minimize_scalar
zz0 = min(np.arange(0, 40, .5), key=lambda z: (pom-g0.translate([0, 0, z])).volume()); zz0 = minimize_scalar(lambda z: (pom-g0.translate([0, 0, z])).volume(), bounds=(zz0-.6, zz0+.6), method='bounded', options=dict(xatol=1e-4)).x
R['플러그 z 맞춤'] = [float(zz0), (pom-g0.translate([0, 0, zz0])).volume()]; pg = g0.translate([p['plugDX'], 0, float(zz0)])
ok('코 플러그 ↔ 몸통', (pg^BD).volume() < 1, f'{(pg^BD).volume():.2f} mm3, 틈 {pg.min_gap(BD, 5):.2f}')
mv_ = max((pg.translate([d, 0, 0])^BP[0]).volume() for d in range(0, 160, 2)); ok('코 플러그를 조각 1 뒤에서 밀어 넣기', mv_ < 1, f'{mv_:.2f}')
xs = (po.bounds[0][0]+po.bounds[1][0])/2+p['plugDX']; H = p['trZ']
PB_ = po.bounds; SB_ = (PB_[1][1]-6.7, PB_[1][2]-H-4.85, H-PB_[0][2]-4.85)      # 12-21: 시작 거리 = 원본 플러그 면에서 6.7 (옆) / 4.85 (위·아래) 안. 예전 손값 30 / 22 / 33.5 와 같은 식 (옛 축 56.25, 플러그 z 17.9~83.1, y 36.7) -> 축이 바뀌어도 따라감
for n, a_, b_ in (('오른쪽', (0, 1, 0), SB_[0]), ('왼쪽', (0, -1, 0), SB_[0]), ('위', (0, 0, 1), SB_[1]), ('아래', (0, 0, -1), SB_[2])):   # 나사 둘레 (Ø7 고리) 에서 플러그 면 ~ 몸통 속면
    a_ = np.array(a_, float); c0 = np.array([xs, 0, H]); r_ = cyl(c0+a_*b_, c0+a_*70, 9)-cyl(c0+a_*(b_-1), c0+a_*71, 5); ax_ = int(np.abs(a_).argmax()); sg = a_.sum()
    g_ = (r_^pg).min_gap(r_^BP[0], 10); ok(f'플러그 나사 자리 틈 {n}', g_ < .3, f'{g_:.2f} mm'); sc = cyl(c0+a_*(b_), c0+a_*70, 3); ok(f'플러그 나사 길 {n}', (sc^BP[0]).volume() < 1e-3 and (cyl(c0+a_*b_, c0+a_*70, 3.8)^pg).volume() < 25, '')
# 12-24 앞 모터 (AT3520 Long Shaft, 제조사 도면·STEP): 저장된 STL 19·32·33 로 봄
import nose_mount as NM; H = p['trZ']; m0_ = lambda k, ax: man(trimesh.Trimesh(ld(one(V3, k)).vertices @ np.array(ax, float), ld(one(V3, k)).faces, process=False))
al_ = lambda m, r: m.translate([(r.bounding_box()[i]-m.bounding_box()[i]) for i in range(3)])
AD_ = al_(m0_('32_*', NM.M.UP_X), NM.adapter(H)); RI_ = al_(m0_('33_*', NM.M.DN_X), NM.ring(H, p['plugDX'])); MO_ = NM.motor(H); SM_, SS_ = NM.screws(H); v_ = lambda a, b: (a^b).volume(); L_ = NM.AD; F_ = NM.F
ok('앞 모터: 나사 구멍 Ø25 원 십자 4개 (Ø3 봉 지나감, Ø4 봉은 걸림)', max(v_(NM.rod(12.5, q, F_-1, NM.PF+1, 3, H), AD_) for q in NM.AX) < 1e-3 and min(v_(NM.rod(12.5, q, F_, F_+L_['seatM'], 4, H), AD_) for q in NM.AX) > 5, '')
t_ = L_['lenM']-L_['seatM']; ok('앞 모터: M3x8 물림 3 mm 이상, 모터 판 4 mm 를 안 넘음 (권선)', 3 <= t_ <= NM.MOT['plate']-.4, f'{t_:.1f} mm'); ok('앞 모터: 머리 자리 두께 (Ø5 고리 자리 4.5 mm 참)', min(v_(NM.rod(12.5, q, F_, F_+4.5, 5, H)-NM.rod(12.5, q, F_-1, F_+5, 3.5, H), AD_)/v_(NM.rod(12.5, q, F_, F_+4.5, 5, H)-NM.rod(12.5, q, F_-1, F_+5, 3.5, H), NM.M.box(-99, 99, -99, 99, -99, 199)) for q in NM.AX) > .97)
rot_ = NM.M.add(MO_['축'], MO_['축 고리']); g_ = rot_.min_gap(NM.M.add(AD_, pg), 9); ok('앞 모터: 도는 축·축 고리 ↔ 어댑터·플러그 1 mm 이상', g_ >= 1, f'{g_:.2f} mm')
bt_ = NM.M.box(NM.M.TRIM['xmin'], 100, -25, 25, 15, 62); g_ = rot_.min_gap(bt_, 30); ok('앞 모터: 축 끝 ↔ 배터리 5 mm 이상, 사이에 막힌 벽 2.5 mm 이상', g_ >= 5 and v_(NM.M.cyl((NM.PB-2.5, 0, H), (NM.PB, 0, H), 13.5), pg) > .98*np.pi/4*13.5**2*2.5, f'{g_:.2f} mm')
ok('앞 모터: 어댑터 ↔ 플러그 겹침 없음, 앞면이 맞닿음', v_(AD_, pg) < .5 and AD_.min_gap(pg, 5) < .05, f'{v_(AD_, pg):.2f}'); ok('앞 모터: 플러그 나사 4개 자리 (어댑터 Ø3 지나감, 플러그 구멍 Ø4 길이 8 이상)', max(v_(s_, AD_) for s_ in SS_) < 1e-3 and max(v_(NM.rod(L_['rS'], q, NM.PF-1, NM.PF+8, 3.8, H), pg) for q in NM.DG) < 1e-2)
ok('앞 모터: 나사 ↔ 모터 바닥·통 겹침 없음 (어댑터 나사 머리)', max(v_(s_, NM.M.add(MO_['바닥'], MO_['통'])) for s_ in SS_) < 1e-3)
MV_ = NM.M.add(AD_, MO_['바닥'], MO_['통'], MO_['축'], MO_['축 고리'], MO_['앞 어댑터'], *SM_, *SS_); BN_ = NM.M.add(BP[0], RI_); mx_ = max(v_(MV_.translate([-d, 0, 0]), BN_) for d in np.arange(0, 80, 2.)); ok('앞 모터: 다 붙인 뒤 앞에서 끼우고 빼기 (어댑터 + 모터 + 나사, 고리 붙음)', mx_ < 1e-3, f'겹침 {mx_:.3f}, 다 끼운 틈 {MV_.min_gap(BN_, 9):.2f} mm')
KY_ = NM.key(H); ok('앞 모터: 긴 2.5 mm 육각렌치가 모터 옆으로 곧게 들어감', max(v_(k_, NM.M.add(BN_, AD_, MO_['바닥'], MO_['통'], MO_['앞 어댑터'])) for k_ in KY_) < 1e-3, f"통까지 {min(k_.min_gap(MO_['통'], 9) for k_ in KY_):.2f}, 고리·입술까지 {min(k_.min_gap(BN_, 9) for k_ in KY_):.2f} mm")
ok('앞 모터: 도는 통 ↔ 고리·몸통 3 mm 이상', MO_['통'].min_gap(BN_, 20) >= 3, f"{MO_['통'].min_gap(BN_, 20):.2f} mm"); ok('코 연장 고리 ↔ 입술 맞닿음, 겹침 없음', v_(RI_, BP[0]) < 1e-2 and RI_.min_gap(BP[0], 5) < .05)
ok('앞 모터: 바람 창 4개 + 전선 창 2개가 어댑터·플러그를 뚫고 지나감 (Ø7 봉)', max(v_(NM.rod(14.5, q, F_-1, NM.PB+1, 7, H), NM.M.add(AD_, pg)) for q in NM.DG) < 1e-3 and max(v_(NM.rod(21.5, q, F_-1, NM.PB+1, 7, H), NM.M.add(AD_, pg)) for q in (0, 180)) < 1e-3)
# 12-24 다리 (카본 ⊓ 틀 2개 + 스프링 서스펜션) · 타공판 · 짐판: 저장된 STL 을 비행기 자리로. 예전 스펀지·아치 다리 자리만 보던 검사 (발판 밑 = 땅 + 24, 발판 넓이) 는 발캡·틀 치수로 바꿈: 발 모양이 바뀌었기 때문, 한계값은 그대로
import legs2 as L2; RO_ = getattr(L2, 'ROD', None); ST_ = L2.SUS['st']; A_ = NM.M.add; LG_ = {n: man(t) for n, t in L2.placed(V3)}; PLT_, PP_ = LG_['타공판'], LG_['짐판']; Dd_, _ = L2.make(p, BD)
ENDS_ = [(k, s, f'{L2.KO[k]} {L2.KO[s]}') for k in ('front', 'rear') for s in (1, -1)]; FX_ = {k: A_(LG_[f'다리 받침 {L2.KO[k]}'], LG_[f'다리 가로대 {L2.KO[k]}'], *[LG_[f'다리 모서리 {L2.KO[k]} {L2.KO[s]}'] for s in (1, -1)]) for k in ('front', 'rear')}
PG_ = L2.unlay(ld(one(V3, '36_*')), np.eye(3), Dd_['plug']).translate([0, 0, -(L2.UG if RO_ else L2.UT)]); MV_ = {(k, s, sl): A_(L2.tube(k, s, sl), L2.put(PG_, k, s, sl), L2.rubber(k, s, sl)) for k, s, _ in ENDS_ for sl in (0., ST_/2, ST_)}
LF_, LR_ = [A_(FX_[k], *[MV_[k, s, 0.] for s in (1, -1)]) for k in ('front', 'rear')]; LL_ = A_(LF_, LR_); LC_ = A_(*FX_.values(), *[MV_[k, s, L2.SUS['st']] for k, s, _ in ENDS_])      # 다 펴짐 / 다 눌림
ok('다리·타공판·짐판 STL = 설계 모양', max(v_(a, a)+v_(b, b)-2*v_(a, b) for a, b in ((LG_['다리 받침 앞'], Dd_['saddle']), (LG_['다리 모서리 앞 오른쪽'], L2.put(Dd_['corner'], 'front', 1)), (PLT_, Dd_['plate']), (PP_, Dd_['payload']))) < 5)
ov_ = max([v_(LC_, PLT_), v_(LL_, PLT_), v_(LL_, PP_), v_(LC_, PP_), v_(PLT_, PP_), v_(LF_, LR_)]+[v_(m, BD) for m in (LL_, LC_, PLT_, PP_)]); ok('다리·타공판·짐판·몸통 서로 겹침 0 (다 펴짐·다 눌림 둘 다)', ov_ < .5, f'{ov_:.3f} mm3')
FT_ = L2.unlay(ld(one(V3, '36_*' if RO_ else '38_*')), np.eye(3), Dd_['foot']); ok('발 (36, 마개와 한 조각) STL = 설계' if RO_ else '발캡 38 STL = 설계', v_(FT_, FT_)+v_(Dd_['foot'], Dd_['foot'])-2*v_(FT_, Dd_['foot']) < 2)      # 12-26 긴 다리 (행정 56): 발캡 38 없음, 발 원판 Ø34 가 마개 36 과 한 조각
if RO_: fb_ = FT_.bounding_box(); ok('발 원판 Ø34 x 4 가 다리 관 밑에 있고 관 속 마개가 Ø12 구멍에 들어감', abs(fb_[3]-fb_[0]-34) < .1 and abs(L2.RUB['D']-34) < 1e-6 and v_(FT_, cyl((0, 0, 1.6), (0, 0, 3.9), 33.5)) > .985*np.pi/4*33.5**2*2.3 and max(v_(MV_[k, s, 0.], FX_[k]) for k, s, _ in ENDS_) < 1e-2 and max(v_(L2.put(PG_, k, s), L2.tube(k, s)) for k, s, _ in ENDS_) < 1e-2, f'{fb_[3]-fb_[0]:.1f} x 원판 {L2.RUB["t"]:.0f}, 전체 {fb_[5]-fb_[2]:.1f} mm')
q_ = [L2.put(FT_.translate([0, 0, -L2.UG]), k, s).bounding_box() for k, s, _ in ENDS_]; tp_ = L2.tip(216.4, 59.); ok(f'네 발 밑 z = 땅 {L2.ZG:.2f} (행정 {ST_:.0f} mm), 발 간격 앞뒤 163 x 옆 243 (12-24 밤: 다리를 곧게 세워 204 -> 163), 넘어짐 각 뒤 20도·앞 25도·옆 30도 넘음 (빈 기체)', max(abs(b[2]-L2.ZG) for b in q_) < .02 and abs(L2.ZG+ST_+100.75) < .01 and abs(L2.LEG['rear']['foot']-L2.LEG['front']['foot']-163) < .1 and L2.FY == 121.5 and tp_['뒤'] > 20 and tp_['앞'] > 25 and tp_['옆'] > 30, f"{L2.LEG['rear']['foot']-L2.LEG['front']['foot']:.1f} x {2*L2.FY:.0f}, {tp_}")
FR_ = L2.free(); ok('짐 자리: 받침 사이 118 x 75 넘게 비고 (다리·몸통 겹침 0), 장착 나사 머리도 안 나옴', L2.FREE['x'][1]-L2.FREE['x'][0] >= 118 and L2.FREE['y']*2 >= 75 and v_(NM.M.box(*L2.FREE['x'], -37.5, 37.5, L2.ZG, -.2), LL_) < 1e-2 and v_(FR_, A_(LL_, BD, PLT_)) < 1e-2, f"{L2.FREE['x'][1]-L2.FREE['x'][0]:.0f} x {L2.FREE['y']*2:.0f}")
hs_ = [(x, s*10*j) for x in np.arange(167.5, 238, 10) for j in range(4) for s in (1, -1)]; ok('짐 자리 M3 격자 (10 mm) 가 밑에서 곧게 닿음', max(v_(cyl((x, y, L2.ZG, ), (x, y, 5), 3.8), A_(LL_, PLT_)) for x, y in hs_) < 1e-2, f'{len(set(hs_))}개')
sc_ = [(x, s*y) for q in L2.LEG.values() for x, y in ((q['rows'][0], L2.YS), (q['tb'], L2.YB)) for s in (1, -1)]; EA_ = NM.M.EAR; EO_ = NM.M.EARO; SCL_ = getattr(L2, 'SCR', dict(L=20.))['L']; e1_ = L2.TOP-L2.SEAT+SCL_; ins_ = lambda x: EO_['ins'] if x in EO_['x'] else EA_['ins']
ok(f'다리 나사 8개 모두 M3x{SCL_:.0f}: 자리가 몸통 덩이와 같고, 드라이버 (Ø6) 가 밑에서 곧게, 받침·타공판·몸통 구멍이 한 줄', {(x, abs(y)) for x, y in sc_} == {(x, EA_['y']) for x in EA_['x']} | {(x, EO_['y']) for x in EO_['x']} and max(v_(cyl((x, y, L2.ZG), (x, y, L2.TOP-L2.SEAT-.05), 6), LL_)+v_(cyl((x, y, L2.TOP-L2.SEAT-1), (x, y, e1_), 3), A_(LL_, PLT_, BD)) for x, y in sc_) < 1e-2)
ok('다리 나사: 인서트 (Ø4 구멍, 길이 4) 에 3.5 mm 넘게 물리고, 둘레 살 Ø8 이 꽉 차고, 인서트 밑 턱 2 mm 넘음, 폰 밑면보다 낮음', min(e1_-ins_(x) for x, y in sc_) > 3.5 and min(v_(cyl((x, y, ins_(x)+.2), (x, y, ins_(x)+4), 8.)-cyl((x, y, 0), (x, y, 30), 4.05), BD)/(np.pi/4*(8.**2-4.05**2)*3.8) for x, y in sc_) > .97 and min(v_(cyl((x, y, ins_(x)-2), (x, y, ins_(x)-.1), 7)-cyl((x, y, 0), (x, y, 30), 3.5), BD)/(np.pi/4*(7**2-3.5**2)*1.9) for x, y in sc_) > .97 and max(EA_['top'], e1_) < BOS-.5, [round(e1_-ins_(x), 1) for x, _ in sc_])
ok('안쪽 나사 자리: 타공판과 틈 0.1 안', max(v_(cyl((x, y, EA_['post']-.15), (x, y, EA_['post']-.001), 6), PLT_) for x, y in sc_ if x in EA_['x']) > .5)
ok('다리 나사 머리 밑 살 6 mm 이상', min(v_(cyl((x, y, L2.TOP-L2.SEAT), (x, y, L2.TOP-.4), 6)-cyl((x, y, -20), (x, y, 5), 3.6), LL_)/(np.pi/4*(36-3.6**2)*(L2.SEAT-.4)) for x, y in sc_) > .95)
J2_ = NM.M.J23; jy_, jz_ = J2_['rod']; jx_ = J2_['hx']; jr_ = lambda s, a, b, d: cyl((a, s*jy_, jz_), (b, s*jy_, jz_), d)
r23_ = {s: (v_(jr_(s, jx_[0]+.1, jx_[1]-.1, 4.15), BD), v_(jr_(s, jx_[0]+.5, jx_[1]-.5, 6.5)-jr_(s, 0, 400, 4.5), BD)/(np.pi/4*(6.5**2-4.5**2)*(jx_[1]-jx_[0]-1))) for s in (1, -1)}; ok('이음 2-3 맞춤 봉 (카본 Ø4 x 29, 좌우) 자리를 저장된 STL 로 잼: Ø4.15 가 조각 2·3 을 한 줄로 지나고, 둘레 살 1 mm 가 꽉 차고, 봉보다 1 mm 깊음, 뚜껑 나사 인서트와 안 닿음', max(v[0] for v in r23_.values()) < .02 and min(v[1] for v in r23_.values()) > .97 and jx_[1]-jx_[0]-J2_['L'] >= 1 and min(np.hypot(max(jx_[0]-x, x-jx_[1], 0), jy_-y) for x, y in NM.M.HATCH['scr'] if NM.M._ztop(NM.M._outer(), x, y)-9 < jz_+2.2) > 2.3+.5, {k: [round(float(q), 3) for q in v] for k, v in r23_.items()})
ok('두 다리 틀 받침이 모두 몸통 조각 2 하나에만 앉음 (이음선 1-2, 2-3 을 안 걸침: 접착면을 벌리지 않게)', all(CUT[1]+5 < q['pad'][0] and q['pad'][1] < CUT[2]-2 for q in L2.LEG.values()), [q['pad'] for q in L2.LEG.values()]+CUT[1:3])
def bore_(x, y, z0, z1, d, m=None): return v_(cyl((x, y, z0), (x, y, z1), d), m or BD), v_(cyl((x, y, z0), (x, y, z1), d+1.2)-cyl((x, y, z0-1), (x, y, z1+1), d+.25), m or BD)/(np.pi/4*((d+1.2)**2-(d+.25)**2)*(z1-z0))
hl_ = {f'타공판 {x:.1f},{y:.0f}': (bore_(x, y, 9.8, 13.5, 3.9), bore_(x, y, -1, 17, 3.0)) for x, y in L2.MOUNT}; hl_.update({f'다리 {x:.1f},{y:.0f}': (bore_(x, y, ins_(x)+.1, ins_(x)+4, 3.9), bore_(x, y, ins_(x)-1.9, e1_, 3.0)) for x, y in sc_}); R['바닥 나사 구멍 12개'] = {k: [round(float(b[0]), 3) for b in v]+[round(float(v[0][1]), 2)] for k, v in hl_.items()}
ok('몸통 바닥 나사 구멍 12개를 저장된 STL 로 잼 (타공판 4 + 다리 8): 인서트 자리 Ø3.9 와 나사 길 Ø3 이 뚫려 있고 둘레 살이 있음', max(max(v[0][0], v[1][0]) for v in hl_.values()) < .02 and min(v[0][1] for v in hl_.values()) > .9, {k: [round(float(v[0][0]), 2), round(float(v[1][0]), 2), round(float(v[0][1]), 2)] for k, v in hl_.items()})
ok('장착 나사 접시 머리 (Ø6 x 1.7) 가 타공판 안', max(v_(m3.Manifold.cylinder(1.7, 3., 1.5, 48).translate([x, y, 0]), PLT_) for x, y in L2.MOUNT) < .05)
pr_ = NM.M.add(*[cyl((x, s*Yb, -300), (x, s*Yb, 105), 457.2) for x in p['liftX'] for s in (1, -1)]); g_ = LL_.min_gap(pr_, 900); ok('다리 ↔ 리프트 프롭 (위에서 본 거리) 겹침 0', v_(LL_, pr_) < 1e-3, f'{g_:.1f} mm'); g_ = cyl((NM.XPROP-10, 0, H), (NM.XPROP+10, 0, H), 254).min_gap(LL_, 900); ok('앞 프롭 ↔ 다리 50 mm 이상', g_ > 50, f'{g_:.1f} mm')
# 서스펜션 (12-24 새 검사): 저장된 08·36 으로
CO_ = {(k, s): LG_[f'다리 모서리 {L2.KO[k]} {L2.KO[s]}'] for k, s, _ in ENDS_}; RD_ = {(k, s): L2.put(PG_, k, s) for k, s, _ in ENDS_}
ok(f'서스펜션: 다리 관이 0·{ST_/2:.0f}·{ST_:.0f} mm 눌려도 이음·받침과 겹침 0', max(v_(MV_[k, s, sl], FX_[k]) for k, s, sl in MV_) < 1e-2, f'{max(v_(MV_[k, s, sl], FX_[k]) for k, s, sl in MV_):.4f} mm3')
ok('서스펜션: 관이 옆으로 노는 틈 0.2 (한쪽), 0.35 밀면 닿음', all(v_(L2.tube(k, s, ST_/2).translate([0, d_, 0]), CO_[k, s]) < 1e-2 for k, s, _ in ENDS_ for d_ in (.19, -.19)) and all(v_(L2.tube(k, s, ST_/2).translate([0, d_, 0]), CO_[k, s]) > .1 for k, s, _ in ENDS_ for d_ in (.35, -.35)))
if RO_:      # 12-26 긴 다리: 지붕에 M3x16 으로 매단 안내봉 속을 빠짐 멈춤 볼트 M3x80 (마개에 박힘) 이 오르내림. 지붕 위로 솟는 것 없음
    SL_ = 22*L2.SPR["wire"]; GD_ = {(k, s): L2.guide(k, s) for k, s, _ in ENDS_}; PB_ = {(k, s, sl): L2.pullbolt(k, s, sl) for k, s, _ in ENDS_ for sl in (0., ST_/2, ST_)}
    ok('서스펜션: 지붕 볼트 M3x16 이 지붕 구멍을 지나 안내봉 위 속마개에 5 mm 넘게 물림', max(v_(L2.stopbolt(k, s), CO_[k, s]) for k, s, _ in ENDS_) < 1e-2 and min(16-L2.SUS['roof'], RO_['cap']) >= 5, f"물림 {min(16-L2.SUS['roof'], RO_['cap']):.1f} mm")
    ok('서스펜션: 빠짐 멈춤 볼트 M3x80 이 마개 인서트 자리 (깊이 14.5) 에 5 mm 넘게 물리고 바닥에 안 닿음', 5 <= 80-RO_['stop'] <= L2.PLG['ins'] and max(v_(PB_[k, s, 0.], RD_[k, s]) for k, s, _ in ENDS_) < np.pi/4*9*3, f"물림 {80-RO_['stop']:.1f} mm")
    ok('서스펜션: 볼트 머리가 안내봉 밑 고리에 걸려 다리가 안 빠짐 (사이 O링 2 mm, 2.5 더 빠지면 닿음), 눌리는 동안은 안내봉과 안 닿음', all(v_(PB_[k, s, sl], GD_[k, s]) < 1e-2 for k, s, sl in PB_) and all(v_(L2.pullbolt(k, s, -1.9), GD_[k, s]) < 1e-2 and v_(L2.pullbolt(k, s, -2.5), GD_[k, s]) > 1 for k, s, _ in ENDS_), f'겹침 {max(v_(PB_[q], GD_[q[:2]]) for q in PB_):.4f} mm3')
    ok('서스펜션: 안내봉 ↔ 마개 36·다리 관 (0 ~ 다 눌림) 겹침 0', max(v_(MV_[k, s, sl], GD_[k, s]) for k, s, sl in MV_) < 1e-2, f'{max(v_(MV_[k, s, sl], GD_[k, s]) for k, s, sl in MV_):.4f} mm3')
    ok('서스펜션: 스프링 (안지름 8.4) 속에 안내봉이 들어가고 다 눌린 길이가 붙은 길이보다 김', L2.SPR['D']-2*L2.SPR['wire'] > RO_['D']+.3 and L2.SPR['L']-ST_-L2.SPR['mid'] > 2*SL_, f"틈 {(L2.SPR['D']-2*L2.SPR['wire']-RO_['D'])/2:.2f}, 다 눌림 {L2.SPR['L']-ST_-L2.SPR['mid']:.1f} > 붙은 길이 {2*SL_:.1f} mm (감은 수 20 + 끝 2, 추정)")
else:
    ok('서스펜션: 멈춤 볼트 M3x80 이 지붕 구멍을 지나 마개 인서트 (깊이 9) 에 5 mm 넘게 물림', max(v_(L2.stopbolt(k, s, sl), A_(CO_[k, s], LG_[f'다리 가로대 {L2.KO[k]}'])) for k, s, _ in ENDS_ for sl in (0., 25.)) < 1e-2 and 80-(L2.SUS['roof']+L2.SPR['L']) >= 5 and max(v_(L2.stopbolt(k, s), RD_[k, s]) for k, s, _ in ENDS_) < np.pi/4*9*3, f"물림 {80-(L2.SUS['roof']+L2.SPR['L']):.1f} mm")
    ok('서스펜션: 볼트 머리가 25 mm 올라와도 몸통·붐·날개와 5 mm 이상', min(L2.stopbolt(k, s, 25.).min_gap(A_(BD, w, sy(w)), 60) for k, s, _ in ENDS_) > 5, f'{min(L2.stopbolt(k, s, 25.).min_gap(A_(BD, w, sy(w)), 60) for k, s, _ in ENDS_):.1f} mm')
ok('서스펜션: 다 눌려도 땅 ↔ 이음 5 mm 이상, 배 밑·짐 (30 mm) 남음', all(CO_[k, s].bounding_box()[2]-(L2.ZG+L2.SUS['st']) > 5 for k, s, _ in ENDS_), f"{min(CO_[k, s].bounding_box()[2]-(L2.ZG+L2.SUS['st']) for k, s, _ in ENDS_):.1f} mm")
GO_ = ('35_*', '37_*')+(('38_*',) if RO_ else ()); ok('틀: 앞뒤·좌우 같은 STL (07 2개, 08 4개, 36 4개'+('' if RO_ else ', 38 4개')+'), 없앤 부품 '+'·'.join(g[:2] for g in GO_)+' 은 없음', all(len(list(V3.glob(g))) == 1 for g in ('07_*', '08_*', '36_*')+(() if RO_ else ('38_*',))) and not [f for g in GO_ for f in V3.glob(g)])
# 전선: 몸통 커넥터 구멍 -> 날개 뿌리 -> 붐 옆 나오는 구멍 / 서보 주머니 (구슬을 이어 붙인 관)
def tube_(pts, d): 
    sp_ = [m3.Manifold.sphere(d/2, 32).translate(list(q)) for q in pts]; return m3.Manifold.batch_boolean([m3.Manifold.batch_hull([a_, b_]) for a_, b_ in zip(sp_, sp_[1:])], m3.OpType.Add)
import rootconn as RC; RY = RC.FB+RC.MAL['fl']+RC.MAL['tail']+.5     # 12-20: 선은 날개 쪽 커넥터 (수) 뒤에서 시작 (예전: 몸통 속 y 44 에서 옆벽 구멍으로)
WR = {'전원 (커넥터 뒤~붐) Ø9.5': tube_([(RC.CX-7.5, RY, RC.CZ), (213, RY+4, 75.45), (213, Yb-32.5, 75.45), (213, Yb-23.5, 62), (213, Yb-23.5, 52)], 9.5), '신호 (커넥터 뒤~붐) Ø6': tube_([(RC.CX, RY, RC.CZ), (235.5, RY+5, 74.35), (235.5, Yb-31.5, 74.35), (235.5, Yb-23.5, 62), (235.5, Yb-23.5, 52)], 6),
      '서보 (커넥터 뒤~서보 주머니) Ø6': tube_([(RC.CX, RY, RC.CZ), (235.5, RY+5, 74.35), (235.5, SY0+3.62, 74.35), (250, SY0+4.12, 73.5)], 6)}
w2 = w-servo; hard = m3.Manifold.batch_boolean([tubes['안쪽 스파 Ø20'], tubes['바깥 스파 Ø14'], tubes['핀 Ø10'], bl, tubes['붐 Ø25']], m3.OpType.Add)
for n, t in WR.items(): v_ = (t^(w2+BD)).volume(); ok('전선 길 '+n, v_ < .05 and (t^hard).volume() < 1e-3, f'겹침 {v_:.3f}, 스파·핀·블록·붐까지 {t.min_gap(hard, 60):.1f} mm')
# 서스펜션이 다 눌려 볼트 머리가 25 mm 솟을 때 (12-24 새 검사): 날개·허브·붐·ESC, 접은 붐 (0~90도), 리프트 프롭·앞 프롭, 전선
import fold as FO_; SB_ = {(k, s): L2.stopbolt(k, s, 25.) for k, s, _ in ENDS_}; bt_ = lambda m: m+sy(m); dfold_ = [FO_.turn(p, k, NM.M.add(FO_.cx(p, *FO_.tubes(p, k)[1], 25), FO_.half(p, k), FO_.ring(p, k, 36), FO_.motor(p, k), FO_.blade(p, k)), d) for k in (0, 1) for d in range(0, 91, 10)]
TG_ = {'날개·허브·붐·ESC': bt_(w+bl+tubes['붐 Ø25']+A_(*ESCs)), '접은 붐 (프롭 단 채 0~90도)': bt_(A_(*dfold_)), '리프트 프롭 (위에서 본 원판)': pr_, '앞 프롭': cyl((NM.XPROP-10, 0, H), (NM.XPROP+10, 0, H), 254), '전선 길': bt_(A_(*WR.values()))}
gp_ = {n: round(min(b_.min_gap(t_, 300) for b_ in SB_.values()), 1) for n, t_ in TG_.items()}; ok('서스펜션: 솟은 볼트 머리 (+25) ↔ 날개·붐·접은 붐·프롭·전선 5 mm 이상', min(gp_.values()) > 5, gp_)
CG_ = NM.XPROP, H-127-(L2.ZG+L2.SUS['st']*L2.CT); ok('서스펜션: 네 발이 다 눌려도 앞 프롭 ↔ 땅 15 mm 이상 (기체 수평, 틀 휨 빼고)', CG_[1] > 15, f'{CG_[1]:.1f} mm')
R['전선 길 살'] = {}
for y in (80, 190, 280, int(Yb-42.5), int(Yb+37.5), int(SY0-4.88)):      # 예전 (80, 190, 280, 360, 410) 을 붐·서보 주머니 따라 옮김 (360 = 블록 주머니 바깥 30 mm 에 있던 자리)
    L = sec(wt, y); out = max(L, key=lambda q: q.area)
    for n, c_ in (('전원', (213, 75.45)), ('신호', (235.5, 74.35))):
        h = [q for q in L if q is not out and q.contains(Point(c_))]
        if h: R['전선 길 살'][f'{n} y{y}'] = [round(h[0].distance(out.exterior), 2), round(min(h[0].distance(q) for q in L if q is not out and q is not h[0]), 2)]
print('전선 길: 겉면까지 살 / 다른 구멍까지', R['전선 길 살']); ok('전선 길 살 3 mm 넘음', min(v[0] for v in R['전선 길 살'].values()) > 3 and min(v[1] for v in R['전선 길 살'].values()) > 2)
bu = ld(one(V3, '21_*')); ok('부싱 크기', np.allclose(bu.extents, [17.7, 17.7, 100], atol=.05), np.round(bu.extents, 2))
# 출력 자세에서 공중에 뜨는 아래면 (45도보다 누운 면, 바닥 빼고)
for f in new:
    if '한덩어리' in f.name: continue
    t = ld(f); n, z, a_ = t.face_normals[:, 2], t.triangles_center[:, 2], t.area_faces; bd_ = (n < -.99) & (z < .05); R['처짐 '+f.name] = [float(a_[bd_].sum()), float(a_[(n < -.75) & ~bd_].sum())]; print('바닥 / 뜬 면 mm2', f.name[:30], np.round(R['처짐 '+f.name]))
# ---- 날개 클램프 (STL 을 다시 읽어 닫힌 자리에 놓음)
CLW_ = make_v3.CLW
bat0 = cube(LB, WB, HB, p['batX0'], p['batZ0']+.05); ph0 = cube(PL_, PW_, PT_, make_v3.TRIM['phone'], BOS); wires = un(list(WR.values())); wires = wires+sy(wires); fix = BD+SP+RCB
if CLW_:      # 12-26 볼트 안 (clamp_seat): 0 = 끼운 상태, 115 = 볼트를 뺀 상태 (받침만)
    import clamp_seat as CS_; ST = 0; Rr_ = ld(one(V3, '22_날개볼트_받침_오른쪽*')); Rl_ = ld(one(V3, '22_날개볼트_받침_왼쪽*')); rc_ = CS_.receiver(CLW_); q = Rr_.vertices; t = trimesh.Trimesh(np.c_[q[:, 0], -q[:, 2], q[:, 1]], Rr_.faces, process=False); t.apply_translation(np.array(rc_.bounding_box()[:3])-t.bounds[0]); KR = [man(t)]
    ok('날개 볼트 받침 STL = 설계, 왼쪽 = 거울', (KR[0]-rc_).volume()+(rc_-KR[0]).volume() < 1 and abs(Rl_.volume-Rr_.volume) < .5 and np.allclose(sorted(Rl_.extents), sorted(Rr_.extents), atol=2e-3))
    HWc = un(list(CS_.hardware().values())); K2 = lambda a: (lambda k: k+sy(k))(KR[0] if a > 90 else KR[0]+HWc); lv = lambda a: m3.Manifold(); gpin = cyl((C['x'], 46.2-CS_.DY, C['z']), (C['x'], 120.2, C['z']), 10); gup = gpin
    ok('받침 ↔ 볼트·와셔·스프링·핀 겹침 0', (KR[0]^(HWc+gpin)).volume() < .05, f'{(KR[0]^(HWc+gpin)).volume():.3f}'); ok('클램프 볼트 안: 몸통·스파·배터리·폰·전선과 겹침 0', max((K2(0)^x).volume() for x in (fix, bat0, ph0, wires)) < .05, {n: round((K2(0)^x).volume(), 3) for n, x in (('몸통', BD), ('스파·커넥터', SP+RCB), ('배터리', bat0), ('폰', ph0), ('전선', wires))})
    ok('받침이 몸통 벽 자리에 닿음 (0.3 밖으로 밀면 걸림)', (KR[0].translate([0, .3, 0])^BD).volume() > 20, f"{(KR[0].translate([0, .3, 0])^BD).volume():.1f}")
    ins_ = [max((KR[0].translate([0, -d, -dz])^(BD+SP+RCB)).volume() for d, dz in [(d, 0) for d in np.arange(0, 12.1, .5)]+[(12, z) for z in np.arange(0, -60, -2.)])]; ok('받침 넣는 길: 뒤 뚜껑 자리로 곧게 내려와 벽으로 12 mm 밀기 (배터리·폰 뺀 상태)', max(ins_) < .05, f'{max(ins_):.3f}')
    hx_ = max((cyl((C['x'], 12.2-CS_.DY-k, C['z']), (C['x'], 12.2-CS_.DY, C['z']), 4)^(BD+SP+RCB)).volume() for k in (30,)); ok('볼트 머리에 3 mm 육각 렌치가 곧게 닿음 (안쪽 30 mm, 폰·배터리 뺀 상태)', hx_ < .05, f'{hx_:.3f}')
    ok('열림: 볼트를 빼면 핀이 받침·몸통을 그냥 빠져나감', max((gpin.translate([0, d, 0])^(KR[0]+BD)).volume() for d in np.arange(0, 20, .5)) < .05)
else:
    KR = []
    for n, m0 in zip(('받침', '턱', '레버'), make_v3.clamp()):
        t = ld(one(V3, f'22_날개클램프_{n}_오른쪽*')); q = t.vertices; v = np.c_[q[:, 0], -q[:, 2], q[:, 1]] if n != '레버' else q[:, [1, 2, 0]]
        t = trimesh.Trimesh(v, t.faces, process=False); t.apply_translation(np.array(m0.bounding_box()[:3])-t.bounds[0]); KR.append(man(t))
        L_ = ld(one(V3, f'22_날개클램프_{n}_왼쪽*')); ok(f'클램프 {n} 왼쪽 = 거울', abs(L_.volume-t.volume) < .5 and np.allclose(sorted(L_.extents), sorted(t.extents), atol=2e-3))
    AX = (C['x'], 0, C['z']-C['drop']); un = lambda l: m3.Manifold.batch_boolean(l, m3.OpType.Add)
    lv = lambda a: KR[2].translate([-v for v in AX]).rotate([0, -a, 0]).translate(AX); JZ = make_v3.jaw_dz; jw = lambda a, f=False: KR[1].translate([0, 0, JZ(a, f)]); cd = lambda a: C['e']*(1-math.cos(math.radians(a)))
    bolt = cyl((AX[0], 32.8, AX[2]), (AX[0], 48.8, AX[2]), 3)+cyl((AX[0], 30.9, AX[2]), (AX[0], 32.8, AX[2]), 5.7); kl = lambda a: un([KR[0], jw(a), lv(a), bolt]); K2 = lambda a: kl(a)+sy(kl(a))
    ok('M3x16 축 ↔ 레버·턱·받침', max((bolt^(lv(a)+jw(a)+KR[0])).volume() for a in (0, 60, 115)) < .05, '')
    gpin = cyl((C['x'], C['y0'], C['z']), (C['x'], 120.2, C['z']), 10)-(cyl((C['x'], C['g0'], C['z']), (C['x'], C['g1'], C['z']), 12)-cyl((C['x'], 30, C['z']), (C['x'], 60, C['z']), 7)); gup = gpin.translate([0, 0, C['lift']])
    ST = C['stop']
    for a in (ST, 0, 10, 20, 40, 60, 80, 100, 115):
        k = kl(a); ok(f'클램프 {a}도: 몸통·스파·배터리·폰·전선과 겹침 0', max((k^x).volume() for x in (fix, bat0, ph0, wires)) < .01, f'몸통 {(k^fix).volume():.3f} 폰 {(k^ph0).volume():.3f} 전선 {(k^wires).volume():.3f}')
        ok(f'클램프 {a}도: 부품끼리 겹침 0', max((lv(a)^KR[1].translate([0, 0, z_])).volume() for z_ in (-cd(a)+C['pre']-.001, -cd(a)+C['pre']+C['slack']-.02)) < .02 and (lv(a)^KR[0]).volume() < .02 and max((jw(a, f_)^KR[0]).volume() for f_ in (0, 1)) < .02, '용수철 판이 안 눌린 자리 기준')
    ok('닫힘: 턱 ↔ 핀 겹침 거의 0', (jw(0)^gup).volume() < .1, f'{(jw(0)^gup).volume():.3f}'); ok('닫힘: 핀을 1 mm 당기면 걸림', (jw(0)^gup.translate([0, 1, 0])).volume() > 5, [round((jw(0)^gup.translate([0, d_, 0])).volume(), 2) for d_ in (.2, .5, 1)])
    cl_ = lambda d, g=gup: (KR[1].translate([0, 0, d])^g).volume()
    def touch(g):      # 턱을 올리다가 핀에 처음 닿는 높이 (0.005 mm 씩)
        return next(d for d in np.arange(-1.6, .6, .005) if cl_(d, g) > .004)
    T0 = touch(gup); ok('닫힘: 턱 원뿔이 핀에 닿음 (높이 오차 0.06 안)', abs(T0) < .06, f'{T0:.3f}')
    fl = KR[1].translate([0, 0, 0])^cyl((C['x'], 43.6, C['z']+C['lift']), (C['x'], 44.4, C['z']+C['lift']), 7); ok('닫힘: 홈 바닥은 안 닿음 (원뿔만 힘을 받음)', fl.volume() < 1e-3 and KR[1].min_gap(cyl((C['x'], 43.6, C['z']+C['lift']), (C['x'], 44.4, C['z']+C['lift']), 7), 3) > .2, f"틈 {KR[1].min_gap(cyl((C['x'], 43.6, C['z']+C['lift']), (C['x'], 44.4, C['z']+C['lift']), 7), 3):.2f}")
    R['턱 당김'] = {}
    for dy in (-.2, -.1, 0, .1, .2, .3, .5):      # 핀 (날개) 이 바깥으로 dy 만큼 어긋났을 때: 닿는 턱 높이와 그때 레버 각
        h = touch(gup.translate([0, dy, 0])); D_ = C['pre']-h; R['턱 당김'][dy] = [round(float(h), 3), round(math.degrees(math.acos(max(-1, 1-D_/C['e']))), 1) if D_ >= 0 else None, round(float(D_), 3)]
    print('핀이 바깥으로 어긋난 양: [닿는 턱 높이, 닿기 시작하는 레버 각, 닫을 때 눌리는 양]', R['턱 당김']); ok('핀이 안 -0.05 ~ 바깥 +0.15 어긋나도 닫으면 눌리고 용수철 틈 (0.6) 안', all(0 < C['pre']-touch(gup.translate([0, y_, 0])) < .6 for y_ in (-.05, 0, .05, .1, .15)))
    R['30도에서 굳히면 눌림'] = cd(30)-cd(0); ok('레버 30도에서 핀을 굳히면 닫을 때 눌림 0.2~0.4', .2 < cd(30) < .4, f'{cd(30):.3f} mm')
    # 멈춤: 레버가 -5도에서 받침에 닿고 더 못 내려감
    sv_ = {a: (lv(a)^KR[0]).volume() for a in (ST+.5, ST, ST-1, ST-3, -20, -40, -60)}; ok('닫힘 멈춤', sv_[ST] < .02 and sv_[ST-1] > .5 and all(sv_[a] > .5 for a in (-20,)), {k: round(v, 2) for k, v in sv_.items()})
    ok('멈춤까지 오는 동안 꼭대기를 넘은 뒤 풀림 0.01 안', cd(ST) < .01, f'{cd(ST):.4f} mm')
    tip = 32.8+16; ok('볼트 끝 ↔ 몸통 벽 0.5 넘음', cyl((AX[0], 40, AX[2]), (AX[0], tip, AX[2]), 3).min_gap(BD, 5) >= .5, f"{cyl((AX[0], 40, AX[2]), (AX[0], tip, AX[2]), 3).min_gap(BD, 5):.2f}")
    # 받침 각도: 핀 구멍 둘레로 돌려 천장에 닿는 각 (위로 0.1 밀어 붙인 상태 / 그냥 놓은 상태)
    rotb = lambda a, dz: KR[0].translate([-C['x'], 0, -C['z']]).rotate([0, a, 0]).translate([C['x'], 0, C['z']+dz])
    for dz in (0, .1):
        an = [next((a for a in np.arange(.1, 8, .1) if (rotb(sg*a, dz)^BD).volume() > .02), 99) for sg in (1, -1)]; R[f'받침 도는 각 (위로 {dz})'] = [float(v) for v in an]; print('받침이 돌 수 있는 각', dz, np.round(an, 1))
    ok('받침을 천장에 대면 각도 1.5도 안', max(R['받침 도는 각 (위로 0.1)']) <= 1.5, R['받침 도는 각 (위로 0.1)'])
    hold = (jw(0)^cyl((C['x'], 39.2, C['z']+C['lift']), (C['x'], 60, C['z']+C['lift']), 10)-cyl((C['x'], 39.2, C['z']+C['lift']), (C['x'], 44, C['z']+C['lift']), 10)).volume()/1.0; R['턱 걸림 넓이'] = hold; ok('턱이 핀 홈에 걸린 넓이 > 10 mm2', hold > 10, f'{hold:.1f} mm2')
    ok('열림: 핀이 받침·턱을 그냥 빠져나감', max((g_.translate([0, d, 0])^(KR[0]+jw(115, True)+lv(115)+BD)).volume() for g_ in (gpin, gpin.translate([0, 0, -.14])) for d in np.arange(0, 20, .5)) < 1e-3)
v_ = (SCU_^un([K2(ST), K2(0), RCB, ph0, SP, bat0])).volume(); ok('뒤 뚜껑 나사 ↔ 클램프·커넥터·폰·배터리·스파 겹침 0', v_ < 1e-3, f'{v_:.3f}'); ok('닫힌 뚜껑 ↔ 닫힌 클램프 겹침 0', max((LDc^K2(a)).volume() for a in (ST, 0)) < 1e-3, f'틈 {LDc.min_gap(K2(ST), 20):.2f}')
if not CLW_:
    ok('레버가 열려 있으면 뚜껑이 안 닫힘', (LDc^K2(115)).volume() > 5)
    mx = max(a for a in range(0, 60) if (LDc^(lv(a)+sy(lv(a)))).volume() < 1e-3); lo = JZ(mx, False); R['뚜껑 닫힌 채 레버가 움직이는 각'] = [mx, lo]; eng = min((KR[1].translate([0, 0, lo])^gg.translate([0, .7, 0])).volume() for gg in (gup, gpin.translate([0, 0, 0])))
    print('뚜껑이 닫혀 있을 때 레버가 풀릴 수 있는 각', mx, '도, 그때 턱 (다 떨어져도)', round(lo, 3), 'mm'); ok('뚜껑이 레버를 잠금 (턱이 0.3 mm 안으로만 내려가고 핀은 그대로 걸림)', lo > -.3 and eng > 1, f'걸림 {eng:.2f}')
# 날개 빼기: 오른쪽 = 스파에서 미끄러짐, 왼쪽 = 스파를 달고 빠짐
bush = cyl((X, E-100, Z), (X, E, Z), 17.7)-cyl((X, E-105, Z), (X, E+5, Z), make_v3.BUSH[1]); hol = lambda a_: a_-cyl((X, -E-5, Z), (X, E+5, Z), 18.2)      # 12-19: 스파 속 빈 길이를 스파 끝 따라 (예전 손값 +-400 은 스파 810 에서 끝 5 mm 를 막음)
rod = cyl((X, E-96, Z), (X, E+100, Z), AL_); otb = tubes['바깥 스파 Ø14']-cyl((X, E-5, Z), (X, 700, Z), p['oSparD']-2); SPt = hol(SP)+bush+sy(bush)
AR = un([w, bl, tubes['붐 Ø25'], gpin, otb, rod]); ALw = un([sy(un([w, bl, tubes['붐 Ø25'], gpin, otb, rod])), SPt]); st_ = un([BD, K2(115)]); LDn = LDc
dd = [0.3, 1, 2, 5, 10, 15, 20, 30, 45, 60, 90, 130, 180, 240, 300, 340, 420]
q = [(AR.translate([0, d, 0])^(st_+SPt)).volume() for d in dd]; ok('오른쪽 날개 빼기 (스파는 왼쪽에 남음)', max(q) < .5, np.round(q, 2).tolist())
AL0 = sy(AR); q = [(AL0.translate([0, -d, 0])^(st_+SPt)).volume() for d in dd]; ok('왼쪽 날개만 빼기 (스파도 안 붙임, 12-19)', max(q) < .5, np.round(q, 2).tolist()); ok('스파가 옆으로 안 빠짐: 날개 구멍 턱 (양쪽 1 mm 밀면 걸림)', all((SP.translate([0, k*1.5, 0])^(w+sy(w))).volume() > 1 for k in (1, -1)) and (SP^(w+sy(w))).volume() < 1e-3)
q = [(ALw.translate([0, -d, 0])^st_).volume() for d in dd+[480]]; ok('왼쪽 날개 + 스파 빼기', max(q) < .5, np.round(q, 2).tolist())
# 배터리 / 폰 넣기: 레버 닫힘·열림
for a in (0, 115):      # 12-20: 높이 50 배터리는 폰 (바닥, 배터리 뒤) 위로 못 지나감 (스파 통 밑 64.5 - 폰 위 25.2 = 39 mm 뿐) -> 폰을 먼저 빼야 함. 예전 검사 (폰 둔 채로 빼기) 는 결과만 적음 (보고서 7l)
    r_ = way(LB, WB, HB, p['batX0'], p['batZ0'], ph0+K2(a)) is not None; R[f'배터리 빼기 폰 둔 채로 레버 {a}도'] = r_; print(f'INFO 배터리를 폰 둔 채로 빼기, 레버 {a}도:', r_)
    ok(f'배터리 길 (폰 뺀 뒤, 레버 {a}도)', way(LB, WB, HB, p['batX0'], p['batZ0'], K2(a)) is not None)
EC_ = make_v3.ELEC; EL_ = m3.Manifold.cube([EC_['L'], EC_['W'], EC_['H']]).translate([EC_['x0'], EC_.get('y0', -EC_['W']/2), EC_['z0']]); ok('전장 상자 (임시 자리, 12-23 오른쪽 옆벽) ↔ 몸통·배터리·클램프·커넥터 겹침 0', (EL_^un([BD, bat0, K2(ST), RCB, SP])).volume() < 1e-3, f'몸통까지 {EL_.min_gap(BD, 10):.1f}, 배터리까지 {EL_.min_gap(bat0, 10):.1f} mm')
PK_ = cube(BA_['pack'], WB, HB, p['batX0'], p['batZ0']); PXf = p['batX0']+BA_['pack']+3; sl_ = max((cube(147, 70.6, 7.6, x_, BOS+.4)^(fix+K2(ST)+PK_+EL_)).volume() for x_ in list(np.arange(PXf, 176, 2))+[PXf])
ok(f"폰 (임시 자리: {BA_['pack']:.0f} mm 배터리 끝 + 3 = x {PXf:.1f}) 까지 바닥에서 앞으로 밀기", sl_ < 1e-3, f'겹침 {sl_:.3f}')
ok('배터리 길 (전장 있음, 폰 뺀 뒤, 레버 닫힘)', way(LB, WB, HB, p['batX0'], p['batZ0'], K2(ST)+EL_) is not None)
# ---- 12-23 배터리 윗뚜껑 (사용자 A안): 코 뒤 ~ 스파 통 앞 윗면을 뚜껑으로, 배터리를 위로 뺌 (폰은 그대로). 저장된 STL 을 비행기 자리로 되돌려 잼
LI = make_v3.LID; lid0 = make_v3.battery_lid(p, V2); t_ = ld(one(V3, '29_*')); q_ = t_.vertices; t_ = trimesh.Trimesh(np.c_[-q_[:, 2], q_[:, 1], q_[:, 0]], t_.faces, process=False); t_.apply_translation(np.array(lid0.bounding_box()[:3])-t_.bounds[0]); LT = man(t_)      # DN_X 되돌림
ok('윗뚜껑 = 설계', (LT-lid0).volume()+(lid0-LT).volume() < 1, f'{np.round(t_.extents, 1)} {t_.volume/1000:.1f} cm3')
LS_ = make_v3.LS; MG1, MG2 = (m3.Manifold(), m3.Manifold()) if LS_ else make_v3.magnets(p); LTm = LT+MG1; OB_ = BD+pg      # 뚜껑 + 뚜껑 쪽 자석 / 몸통 + 코 플러그
v_ = (LTm^OB_).volume(); ok('닫힌 윗뚜껑 (자석 포함) ↔ 몸통·코 플러그 겹침 0', v_ < .01, f'{v_:.4f} mm3')
SK_ = BD ^ (O-make_v3.loft(p, p['wall'], LI['xf']-30, LI['xb']+30)); g_ = LT.min_gap(SK_, 3); ok('윗뚜껑 둘레 틈 (몸통 겉껍질과) 0.25 mm 넘음', g_ >= .25, f'{g_:.2f} mm')
Lp_, C_, band_, side_ = make_v3.lid_shapes(); sit = {n: (LT.translate([0, 0, -.3])^BD^m3.Manifold.cube([b_[1]-b_[0], b_[3]-b_[2], 200]).translate([b_[0], b_[2], 0])).volume() for n, b_ in (('왼 턱', (0, 150, -40, -LI['chy'])), ('오른 턱', (0, 150, LI['chy'], 40)), ('뒤 받침', (LI['cb'], LI['xb'], -40, 40)))}
ok('윗뚜껑이 옆 턱 2곳 + 뒤 받침에 얹힘 (0.3 mm 내리면 닿음)', min(sit.values()) > 5, {k: round(v, 1) for k, v in sit.items()})
if LS_:      # 12-26 나사 4개로 묶은 뚜껑
    v_ = [(LT.translate([0, 0, z_])^(OB_+K2(ST))).volume() for z_ in np.r_[np.arange(0, 6, .25), np.arange(6, 61, 1.)]]; ok('윗뚜껑: 나사 4개를 풀면 곧게 위로 60 mm 빠짐 (날개·레버 그대로)', max(v_) < .01, f'{max(v_):.4f} mm3')
    ok('윗뚜껑 앞 끝 ↔ 코 플러그 0.3 mm 넘음', LT.min_gap(pg, 5) > .3, f'{LT.min_gap(pg, 5):.2f} mm')
    for x_, y_, zh_, zs_ in make_v3.lid_scr(p):
        hd_ = cyl((x_, y_, zh_-.01), (x_, y_, zh_), 6.2); rod_ = cyl((x_, y_, zh_-8), (x_, y_, zh_), 3.); sk_ = min(make_v3._ztop(O, x_+3.1*math.cos(t), y_+3.1*math.sin(t)) for t in np.linspace(0, 6.2, 13))-zh_; drv_ = cyl((x_, y_, zh_+.02), (x_, y_, zh_+90), 6.); w_ = cyl((x_, y_, zs_-4.), (x_, y_, zs_-.05), 8.)-cyl((x_, y_, zs_-9), (x_, y_, zs_+1), make_v3.LID['sc'][4]); fr_ = (w_^BD).volume()/w_.volume(); n_ = ((rod_+hd_)^LT).volume(); d2_ = (drv_^(BD+LT+SP)).volume()
        ok(f'윗뚜껑 나사 M3x8 ({x_:.0f}, {y_:.0f}): 머리가 겉면 아래 · 뚜껑과 겹침 0 · 드라이버 Ø6 곧은 길 · 인서트 (길이 4) 둘레 살 2 mm · 끝이 배터리 길 밖', sk_ >= 0 and n_ < .01 and d2_ < .01 and fr_ > .97 and abs(y_)-1.5 > make_v3.TRIM['W']/2 or (x_ > make_v3.LID['cb'] and sk_ >= 0 and n_ < .01 and d2_ < .01 and fr_ > .97), f'겉면 아래 {sk_:.2f}, 겹침 {n_:.3f}, 드라이버 {d2_:.3f}, 살 {fr_:.3f}')
else:
    up_ = (LT.translate([0, 0, 1])^BD^m3.Manifold.cube([30, 200, 200]).translate([-40, -100, 0])).volume(); ok(f"앞 혀 물림: 1 mm 들면 몸통 속면에 걸림 (혀가 겉껍질 밑으로 {LI['xf']-LI['tg'][0]:.1f} mm)", up_ > 10 and LI['xf']-LI['tg'][0] >= 4, f'{up_:.1f} mm3')
    ok('앞 혀 끝 ↔ 코 플러그 0.3 mm 넘음', LT.min_gap(pg, 5) > .3, f'{LT.min_gap(pg, 5):.2f} mm')
    d_, h_, mx_, my_, mi_, mg_ = LI['mag']; wall_ = []
    for x_, y_, z_ in make_v3.lid_mag(p):
        sh_ = cyl((x_, y_, z_-(h_-mi_)-mg_-h_-1), (x_, y_, z_-(h_-mi_)-mg_), d_+2.2)-cyl((x_, y_, z_-20), (x_, y_, z_+20), d_+.2); wall_.append(round((sh_-BD).volume(), 2))
        top_ = (LT ^ cyl((x_, y_, z_), (x_, y_, z_+10), d_)).volume()/(math.pi*d_**2/4); wall_.append(round(top_, 2))      # 자석 구멍 (z ~ z+mi) 은 비어 있으므로 이 부피 = 구멍 위 살 두께
    ok('자석: 몸통 쪽 둘레 살 1 mm (빈 곳 0) · 뚜껑 쪽 위 살 0.8 mm 넘음 · 자석끼리 틈 0.2', max(wall_[0::2]) < .5 and min(wall_[1::2]) > .8 and (MG2^BD).volume() < .01 and (MG1^LT).volume() < .01, f'둘레 빈 곳 {wall_[0::2]} mm3, 위 살 {wall_[1::2]} mm')
    PVL = (LI['xf']+LI['gap'], 0.0, make_v3._ztop(LT, LI['xf']+LI['gap']+.1, 0)); obsL = OB_+K2(ST)
    def lidmv(a_, dx_, dz_): return LTm.translate([-PVL[0], 0, -PVL[2]]).rotate([0, -a_, 0]).translate([PVL[0]+dx_, 0, PVL[2]+dz_])
    def lidway():      # 앞 위 모서리를 축으로 뒤를 A 도 들고 → 뒤로 비스듬히 (phi 도) 9 mm (혀가 빠짐) → 위로 60 mm. 0.5 도 / 0.25 mm / 1 mm 씩
        for A_ in (6, 8, 10, 12, 15):
            for ph_ in (14, 17, 20, 25, 30):
                c_, s_ = math.cos(math.radians(ph_)), math.sin(math.radians(ph_)); w_ = []
                for a_ in np.arange(0, A_+.01, .5): w_.append((lidmv(a_, 0, 0)^obsL).volume())
                if max(w_) > .05: break
                for d_ in np.arange(0, 9.01, .25): w_.append((lidmv(A_, d_*c_, d_*s_)^obsL).volume())
                for z_ in np.arange(0, 60.1, 1): w_.append((lidmv(A_, 9*c_, 9*s_+z_)^obsL).volume())
                if max(w_) < .05: return A_, ph_, max(w_)
        return None
    lw_ = lidway(); R['윗뚜껑 빼는 길'] = lw_; ok('윗뚜껑 빼기 (손으로): 앞 위 모서리 축으로 뒤를 들고 → 뒤로 비스듬히 9 mm → 위로 60 mm (레버 닫힘)', lw_ is not None, lw_ and f'{lw_[0]}도 들고 {lw_[1]}도 방향 9 mm, 겹침 {lw_[2]:.3f}')
SL_ = [man(trimesh.Trimesh(np.c_[(lambda v: v)(ld(f_).vertices)[:, 1], ld(f_).vertices[:, 2], ld(f_).vertices[:, 0]], ld(f_).faces, process=False)) for f_ in (one(V3, '30_*앞*'), one(V3, '30_*뒤*'))]
SL0 = make_v3.strap_legs(p); SL_ = [q.translate(list(np.array(r_.bounding_box()[:3])-np.array(q.bounding_box()[:3]))) for q, r_ in zip(SL_, SL0)]
ok('배터리 끈 다리 2개 = 설계, 몸통과 겹침 0, 윗면 z 12 (배터리 밑 3 mm)', all((a_-b_).volume()+(b_-a_).volume() < .5 for a_, b_ in zip(SL_, SL0)) and max((q^BD).volume() for q in SL_) < .01 and all(abs(q.bounding_box()[5]-make_v3.STRAP['top']) < .01 for q in SL_), [round(q.min_gap(BD, 2), 2) for q in SL_])
SLU = un(SL_); EX_ = un([EL_, K2(ST), RCB, pg, ph0, SLU])      # 배터리를 뺄 때 그대로 있는 것 (뚜껑은 뗌, 커넥터는 배터리와 같이 / 옆으로 젖힘)
def lift(L_, W_, H_, x_=p['batX0']):      # 제자리에서 곧게 위로 (1 mm 씩, 120 mm)
    b_ = cube(L_, W_, H_, x_, p['batZ0']); return max((b_.translate([0, 0, z_])^(BD+SP+EX_)).volume() for z_ in np.arange(0, 121, 1.))
for L_, W_, H_, n_ in ((BA_['pack'], WB, HB, '6S 5000~5200 셈 크기'), (157, 44, 43, 'Gens Ace 6S 5000 45C')):
    v_ = lift(L_, W_, H_, make_v3.TRIM['load'] if L_ == 157 else p['batX0']); ok(f'배터리 {L_:.0f}x{W_:.0f}x{H_:.0f} ({n_}) 를 윗뚜껑 자리로 곧게 들어 뺌 (전장·폰·클램프·플러그·끈 다리 그대로)', v_ < 1e-3, f'{v_:.4f} mm3')
ok(f'배터리 {BA_["pack"]:.0f}x50x50 윗뚜껑 길 (way 방식, 2 mm·4도 격자)', way(BA_['pack'], WB, HB, p['batX0'], p['batZ0'], EX_) is not None)
R['윗뚜껑으로 빼는 길 (길이 mm: 있음)'] = {L_: way(L_, WB, HB, p['batX0'], p['batZ0'], EX_) is not None for L_ in (164, 166, 168, 170)}; print('INFO 윗뚜껑으로 기울여 빼는 길 (50x50):', R['윗뚜껑으로 빼는 길 (길이 mm: 있음)'])
PK0 = cube(BA_['pack'], WB, HB, p['batX0'], p['batZ0']); ok('닫힌 윗뚜껑 (옆 턱·혀) ↔ 배터리 틈 1 mm 넘음', LT.min_gap(PK0, 10) > 1, f'{LT.min_gap(PK0, 10):.2f} mm')
TM_ = make_v3.TRIM; FE_ = make_v3.FESC; FEb = m3.Manifold.cube([FE_['L'], FE_['W'], FE_['H']]).translate([FE_['x0'], FE_['y0'], FE_['z0']])      # 12-24 배터리 앞뒤 조절, 앞 ESC 왼쪽 옆벽
xm_ = max(TM_['xmax'], TM_['load']); swp_ = cube(TM_['L']+xm_-TM_['xmin'], TM_['W'], TM_['H'], TM_['xmin'], p['batZ0']+.05); obT_ = un([BD, pg, LTm, SLU, EL_, K2(ST), RCB, SP, ph0, FEb]); v_ = (swp_^obT_).volume()
ok(f"배터리 {TM_['L']:.0f}x{TM_['W']:.0f}x{TM_['H']:.0f} 를 앞뒤로 {TM_['xmax']-TM_['xmin']:.1f} mm 밀기 (뚜껑 닫힘, 폰·전장·앞 ESC 그대로) 겹침 0, 앞뒤 틈 1 mm 넘음", v_ < 1e-3 and swp_.min_gap(pg, 10) > 1 and swp_.min_gap(ph0, 10) > 1, f'{v_:.3f} mm3, 코 플러그까지 {swp_.min_gap(pg, 10):.2f}, 폰까지 {swp_.min_gap(ph0, 10):.2f}')
ok('배터리 넣는 자리: 뚫린 자리 안, 곧게 내린 뒤 앞으로 밀기 (뒤 끝이 뚫린 자리 안 0.5 넘음)', TM_['xmin'] <= TM_['load'] and TM_['load'] >= LI['cf'] and TM_['load']+TM_['L'] <= LI['cb']-.5, f"앞 끝 {TM_['load']}, 뒤 끝 {TM_['load']+TM_['L']}")
v_ = (FEb^un([BD, pg, LTm, SLU, bat0, swp_])).volume(); ok('앞 ESC (왼쪽 옆벽, 크기 추정) ↔ 몸통·코 플러그·뚜껑·끈 다리·배터리 (움직이는 자리 모두) 겹침 0', v_ < 1e-3, f'몸통까지 {FEb.min_gap(BD, 10):.1f}, 배터리까지 {FEb.min_gap(swp_, 10):.1f}')
R12_ = fit(one(V3, '01_몸통_이음고리_조각1-2*'), X12_)[0]; v_ = (R12_^un([SLU, EL_, FEb, LTm, swp_])).volume(); ok('이음고리 1-2 (길이 22) ↔ 끈 다리·전장·앞 ESC·뚜껑·배터리 겹침 0', v_ < .01, f'{v_:.3f} mm3, 끈 다리까지 {R12_.min_gap(SLU, 10):.2f}')
SB0, SV0 = make_v3.battery_stop(p); SBf = ld(one(V3, '31_*받침*')); SVf = ld(one(V3, '31_*꽂는판*')); ok('배터리 뒤 멈춤 STL = 설계 (부피)', abs(SBf.volume-SB0.volume()) < 1 and abs(SVf.volume-SV0.volume()) < 1, f'{SBf.volume:.0f}, {SVf.volume:.0f} mm3')
v_ = (SB0^un([BD, SLU, EL_, FEb, LT, ph0, swp_, PK0])).volume(); ok('배터리 뒤 멈춤 받침 ↔ 몸통·끈 다리·전장·폰·뚜껑·배터리 (움직이는 자리 모두, 큰 배터리 160x50x50 도) 겹침 0', v_ < .01, f'{v_:.3f} mm3')
for x_ in TM_['stops']:
    b_ = SV0.translate([x_-TM_['x'], 0, 0]); q_ = cube(TM_['L'], TM_['W'], TM_['H'], x_, p['batZ0']+.05); up_ = max((b_.translate([0, 0, z_])^un([BD, SB0, ph0, q_])).volume() for z_ in range(0, 17)); ok(f'배터리 뒤 멈춤 판, 배터리 앞 끝 x {x_}: 홈에 꽂힘·위로 16 mm 빼기 겹침 0, 배터리 뒤와 틈 0.1 안, 폰까지 1 넘음', up_ < .01 and b_.min_gap(q_, 5) < .1 and b_.min_gap(ph0, 10) > 1 and (b_.translate([1, 0, 0])^SB0).volume() > 1, f'{up_:.3f} mm3, 폰까지 {b_.min_gap(ph0, 15):.2f}')
ST_ = make_v3.STRAP; XT_ = make_v3.XT90; XB_ = m3.Manifold.cube([XT_['L'], XT_['W'], XT_['H']]).translate([XT_['x0'], -XT_['W']/2, XT_['z0']])
zf_ = lambda c_: (BD^m3.Manifold.cube([ST_['w'], 49, 15]).translate([c_-ST_['w']/2, -24.5, -1])).bounding_box()[5]+.2      # 끈 밑 = 바닥 속면 가장 높은 곳 + 0.2
strap_ = un([s_ for c_ in ST_['x'] for s_ in (cube(ST_['w'], 49, 9.2-zf_(c_), c_-ST_['w']/2, zf_(c_)),
                cube(ST_['w'], 2, 67.2-9.2, c_-ST_['w']/2, 9.2).translate([0, 25.2+1, 0]), cube(ST_['w'], 2, 67.2-9.2, c_-ST_['w']/2, 9.2).translate([0, -25.2-1, 0]), cube(ST_['w'], 54.4, 2, c_-ST_['w']/2, 65.2))])
INU_ = un([cyl((x, y, 3.), (x, y, e1_), 3) for x, y in sc_]); v_ = {n: round((INU_^m).volume(), 3) for n, m in {'끈 다리': SLU, '전장': EL_, '앞 ESC': FEb, '배터리 (움직이는 자리)': swp_, '폰': ph0, '뒤 멈춤': SB0, '끈': strap_, '배터리': PK0, '클램프 0~115도': un([K2(a) for a in range(0, 116, 23)]), '전선': wires}.items()}; ok('다리 나사 8개 끝 (몸통 안으로 나온 곳) ↔ 배터리·폰·전장·ESC·끈·클램프·전선 겹침 0', max(v_.values()) < .01, str(v_))
v_ = (strap_^un([BD, SLU, EL_, LT, PK0, XB_, FEb])).volume(); ok('배터리 끈 길 (폭 20, 두께 2): 다리 굴 밑 → 배터리 옆 → 위 ↔ 몸통·다리·전장·닫힌 뚜껑·배터리·커넥터·앞 ESC 겹침 0', v_ < .01, f'{v_:.3f} mm3, 앞 ESC 까지 {strap_.min_gap(FEb, 10):.2f}')
v_ = (XB_^un([BD, LT, PK0, EL_])).volume(); ok('배터리 커넥터 XT90 한 쌍 (배터리 위, 크기 추정) ↔ 몸통·닫힌 뚜껑·배터리·전장 겹침 0', v_ < .01, f'{v_:.3f} mm3, 뚜껑까지 {XB_.min_gap(LT, 10):.1f}')
xa_ = XT_['x0']; bw_ = {'기체 쪽 선 Ø6 (XT90 앞 → 옆 테두리 밑 → 전장 위)': tube_([(xa_-1, 0, XT_['z0']+8), (xa_-4, 0, 70.5), (xa_-4, 20, 70.5), (xa_-4, 36, 70.5), (xa_-4, 36, EC_['z0']+EC_['H']+3.2)], 6),
       '배터리 선 Ø6 (배터리 뒤 → XT90 뒤)': tube_([(BA_['x0']+BA_['pack']+3.2, 0, 58), (BA_['x0']+BA_['pack']+3.2, 0, 72), (XT_['x0']+XT_['L']+1, 0, 73)], 6)}
for n_, t2_ in bw_.items(): v_ = (t2_^un([BD, LT, PK0, EL_, strap_, SLU])).volume(); ok('전선 길 '+n_+' ↔ 몸통·닫힌 뚜껑·배터리·전장·끈 겹침 0', v_ < .05, f'{v_:.3f} mm3')
R['윗뚜껑'] = dict(자른자리=[LI['xf'], LI['xb'], 2*LI['hy']], 뚫린자리=[LI['cf'], LI['cb'], 2*LI['chy']], 뚜껑크기=np.round(t_.extents, 1).tolist(), 뚜껑부피cm3=round(t_.volume/1000, 2), 혀물림=0 if LS_ else LI['xf']-LI['tg'][0], 앞끝_코플러그뒷면=round(LI['xf']-pg.bounding_box()[3], 2))
def rollway(ob, x0):      # 폰을 앞에서 본 (y-z-기울기) 길 : 바닥 자리 -> 위 (길이 방향은 그대로)
    pr = (ob^m3.Manifold.cube([PL_, 200, 200]).translate([x0, -100, -20])).transform(np.array([[0, 1, 0, 0], [0, 0, 1, 0], [1, 0, 0, 0]], float)).project(); g = None
    for q in pr.to_polygons(): k = Polygon(q).buffer(0); g = k if g is None else g.symmetric_difference(k)
    shapely.prepare(g); gy, gz, ga = np.arange(-30, 31, 1.), np.arange(14, 150, 1.), np.arange(-88, 89, 4.); yy, zz = np.meshgrid(gy, gz, indexing='ij'); fr = np.zeros((len(gy), len(gz), len(ga)), bool)
    for k, a_ in enumerate(ga): r = np.array(rotate(shapely.box(-PW_/2, -PT_/2, PW_/2, PT_/2), a_).exterior.coords); fr[:, :, k] = ~shapely.intersects(g, shapely.polygons(r[None]+np.stack([yy.ravel(), zz.ravel()], 1)[:, None])).reshape(yy.shape)
    i0 = (30, int(np.ceil(BOS+PT_/2+.2))-14, 22)
    if not fr[i0]: return None, '시작 자리 막힘'
    seen = {i0}; dq = deque([i0])
    while dq:
        s_ = dq.popleft()
        if gz[s_[1]] > 135: return True, ''
        for d_ in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)):
            n_ = tuple(int(v) for v in np.add(s_, d_))
            if all(0 <= n_[i] < fr.shape[i] for i in range(3)) and n_ not in seen and fr[n_]: seen.add(n_); dq.append(n_)
    return False, f'z {max(gz[q[1]] for q in seen)} 까지'
lev_off = KR[0] if CLW_ else un([KR[0], KR[1]]); lev_off = lev_off+sy(lev_off)
for n, k in (('레버 닫힘', K2(0)), ('레버 열림', K2(115)), ('레버 뺌', lev_off)):
    res = {x0: rollway(fix+k+bat0, x0) for x0 in (217.5, 219, 221)}; sl = {x0: max((cube(PL_, PW_, PT_, x, BOS+.4)^(fix+k+bat0)).volume() for x in np.arange(175.9, x0+.1, 3)) for x0 in res}
    R['폰 넣기 '+n] = [str(res), str(sl)]; print('폰을 기울여 넣기 (배터리·클램프 있음)', n, res, '바닥에서 앞으로 밀기 겹침', {k_: round(v_, 2) for k_, v_ in sl.items()})
ok('맨 폰은 레버가 닫혀 있어도 들어감', any(v_[0] for v_ in {x0: rollway(fix+K2(ST)+bat0, x0) for x0 in (217.5, 219, 221)}.values()))
PL_, PW_, PT_ = 150, 74, 10      # 케이스 낀 폰
for n, k in (('레버 닫힘', K2(ST)), ('레버 열림', K2(115)), ('레버 뺌', lev_off)): res = {x0: rollway(fix+k+bat0, x0) for x0 in (214.8, 215.5, 216.5, 218)}; R['케이스 폰 '+n] = str(res); print('케이스 낀 폰 150x74x10 넣기', n, res)
# 힘 (손 계산): 모터 하나 최대, 스파를 안 붙인 쪽
LIFT_N = 4.644*9.80665; Tq = LIFT_N*(p['liftX'][1]-X);      # 12-19: MN501-S + P18x6.1 100 % (표 4644 g), 뒤 모터 팔. 예전 17.66 N x 0.354 m
arm = C['x']-X; tb = trimesh.Trimesh(*(lambda g_: (g_.vert_properties[:, :3].astype(float), g_.tri_verts))(bl.to_mesh()), process=False)
pts, fi = trimesh.sample.sample_surface(tb, 20000, seed=1); pn_ = pts+tb.face_normals[fi]*.45; inw = ld(one(V3, '02_날개_오른쪽*')).contains(pn_); rr = np.hypot(pts[:, 0]-X, pts[:, 2]-Z); dA = tb.area/20000; IrA = (rr[inw]*dA).sum()
so = max(sec(wt, 200), key=lambda q: q.area); As, Ps = so.area, so.exterior.length
R['힘'] = dict(토크Nmm=Tq, 팔mm=arm, 핀힘N=Tq/arm, 블록접착넓이=float(inw.sum()*dA), 블록접착응력MPa=float(Tq/IrA), 날개껍질전단MPa=Tq/(2*As*.5), 비틀림도=float(np.degrees(Tq*270*Ps/(4*As**2*800*.5))), 핀굽힘MPa=float(Tq/arm*5/(np.pi*10**3/32)), 핀구멍벽MPa=float(Tq/arm/(10*6.9))); print('힘', {k: round(v, 2) for k, v in R['힘'].items()})
R['블록 부피'] = bl.volume(); R['블록 크기'] = bt.extents.tolist()
l_ = ld(one(V3, '20_*왼쪽*')); ok('허브 왼쪽 = 거울', abs(l_.volume-bt.volume) < 1 and np.allclose(sorted(l_.extents), sorted(bt.extents), atol=2e-3)); print('블록', np.round(bt.extents, 1), round(bl.volume()/1000, 2), 'cm3')
# ---- 12-19 피토관 (오른쪽만)
up_, dn_ = PI.holder(); cv_ = PI.cover(raw); KT = PI.kit(); hold_ = up_+dn_; sp_ = un([tubes['바깥 스파 Ø14'], tubes['안쪽 스파 Ø20']])
for n_, g_, m_ in (('위', '26_*위*', up_), ('아래', '26_*아래*', dn_), ('덮개', '27_*', cv_)): t_ = ld(one(V3, g_)); ok(f'피토 부품 {n_} = 설계', abs(t_.volume-m_.volume()) < 1, f'{np.round(t_.extents, 1)} {t_.volume*.00124:.1f} g')
ok('피토 꽂이·덮개 ↔ 날개·스파·서로 겹침 0', max((a_^b_).volume() for a_, b_ in ((hold_, w), (cv_, w), (hold_, cv_), (hold_, sp_), (cv_, sp_))) < .05, f'꽂이 틈 {hold_.min_gap(w, 3):.2f} 덮개 틈 {cv_.min_gap(w, 3):.2f}')
for n_, m_, _ in KT: ok(f'{n_} ↔ 날개·스파·꽂이·덮개 겹침 0', (m_^un([w2, sp_, hold_, cv_])).volume() < .5, f'{(m_^un([w2, sp_, hold_, cv_])).volume():.2f}')
ok('피토 앞으로 빼기 (덮개·튜브 뺀 뒤, 2 mm 씩)', max(((hold_+KT[0][1]).translate([-d, 0, 0])^w).volume() for d in range(0, 70, 2)) < .05); ok('센서 보드 밑으로 빼기 (덮개·꽂이 뺀 뒤)', max((KT[1][1].translate([0, 0, -d])^w).volume() for d in range(0, 30, 2)) < .05)
YC_ = make_v3.CUTS[2]; PY, tx = PI.PT['y'], PI.tip_x(); dsk = math.hypot(tx-p['liftX'][0], PY-Y)-457.2/2; ysp = p['b']/2; R['피토'] = dict(y=PY, 끝x=tx, 앞전앞=146.6-tx, 정압구멍앞=146.6-tx-PI.PT['hole'], 리프트원판까지=dsk, 날개끝까지=ysp-PY, 트랙터원판까지=PY-127, 조각경계=PY-YC_, 선길이mm=PI.run_mm()); print('피토', {k: round(v, 1) for k, v in R['피토'].items()})
ok('피토: 리프트 원판 100 mm 넘게 밖, 날개 끝 60 넘게 안, 정압 구멍이 앞전 앞 40 넘게', dsk > 100 and ysp-PY > 60 and 146.6-tx-PI.PT['hole'] > 40); ok('피토 칸이 조각 경계에서 4 mm 넘게', PI.BAY['y0']-PI.LIPY-PI.COV-YC_ > 4 and make_v3.CUTS[3]-PI.BAY['y1']-PI.LIPY-PI.COV > 4, round(PI.BAY['y0']-PI.LIPY-PI.COV-YC_, 2))
ok('피토 선 길 ↔ 스파·핀·서보 주머니', (PI.cuts(raw)^sp_).volume() < 1e-3, f"스파까지 {M_.min_gap(sp_, 20):.2f} mm" if (M_ := PI.cuts(raw)) else '')
PW_ = PI.cuts(raw).min_gap(cyl((X, E+5, Z), (X, ob[1], Z), p['oSparD']+.4), 20); ok('피토 칸·선 길 ↔ 바깥 스파 구멍 벽 1.2 mm 넘음', PW_ >= 1.2, f'{PW_:.2f}'); R['피토 벽'] = PW_
sk_ = []
for q_ in np.vstack([np.linspace(PI.CH['a'], PI.CH['b'], 12)[1:], [[182.6, 602.5, 69]]]):      # 선 길 겉 ~ 날개 겉면
    s_ = rt.section(plane_origin=[0, q_[1], 0], plane_normal=[0, 1, 0]); o_ = max((Polygon(l_[:, [0, 2]]) for l_ in s_.discrete), key=lambda k: k.area); sk_.append(o_.exterior.distance(Point(q_[0], q_[2]))-(PI.CH['d']/2 if q_[0] > 190 else 2))
R['피토 선 길 살'] = [round(float(v_), 2) for v_ in sk_]; ok('피토 선 길 살 1.5 mm 넘음', min(sk_) > 1.5, R['피토 선 길 살'])
# ---- 12-23 V 꼬리: 꼬리관 (몸통 ~ 가운데 블록), 블록·판 검사는 check_vtail. 예전 ㅗ 꼬리 페어링·선 길 검사는 없앰 (부품이 없어짐)
import vtail as VTL, check_vtail as CVT; T0_ = p['L']-p['tbIn']; XT1 = VTL.VT['x1T']; t22 = cyl((T0_, 0, ZT), (XT1, 0, ZT), 22)-cyl((T0_-1, 0, ZT), (XT1+1, 0, ZT), 20); VB_ = VTL.block(); WW_ = un([w, sy(w), bl, sy(bl), BD]); RO_ = make_v3.rods(p)
def bore_(ax, q, u, v, d, P):      # 저장된 STL 에서 잰 빈 길이: 축을 따라 앞뒤로 60 mm 더 긴 얇은 통 (관 겉면 자리) 에서 부품을 빼고, 관 가운데가 든 덩어리의 길이
    e = 'xyz'.index(ax); a_, b_ = list(q), list(q); a_[e], b_[e] = u-60, v+60; mid = (u+v)/2; g = [k for k in (cyl(a_, b_, d+.1)-cyl(a_, b_, d-1)-P).decompose() if k.volume() > 5]; h = [k.bounding_box() for k in g]; h = [(k[e], k[e+3]) for k in h if k[e] < mid < k[e+3]]; return max(h, key=lambda k: k[1]-k[0])
R['관 자를 길이'] = {}; RC_ = {**{n: (*r_, WW_) for n, r_ in RO_.items()}, '꼬리관 Ø22/20': ('x', (0, 0, ZT), T0_, XT1, 22, un([BD, RG, VB_]))}
for n_, (ax_, q_, u_, v2_, d_, P_) in RC_.items():
    b_ = bore_(ax_, q_, u_, v2_, d_, P_); L_ = v2_-u_; R['관 자를 길이'][n_] = dict(관=round(L_, 2), 구멍=[round(v_, 2) for v_ in b_], 구멍길이=round(b_[1]-b_[0], 2)); print(n_, R['관 자를 길이'][n_])
    lim = [b_[0], b_[1]]
    if '바깥' in n_: lim[0] = max(lim[0], E+3.75)      # 안쪽 스파 끝 + 3.75 = 바깥 관이 앉는 자리 (더 안쪽은 굵은 구멍)
    ok(f'{n_}: 관이 구멍보다 짧음 (0.5~5 mm), 겹침 0', u_ >= lim[0]+(.2 if '꼬리관' not in n_ else -.01) and v2_ <= lim[1]-(.2 if '꼬리관' not in n_ else -.01) and (n_ == '꼬리관 Ø22/20' or .5 <= lim[1]-lim[0]-L_ <= 5), f'관 {L_:.1f}, 구멍 {lim[1]-lim[0]:.2f}')
YR_ = p['oA'][1]; rg_ = cyl((X, YR_+.1, Z), (X, YR_+.1+make_v3.RING_O[1], Z), 16); ok('바깥 관 끝 고리 Ø16 x 15 자리', (rg_^w).volume() < 1e-3 and rg_.min_gap(w, 3) > .05, f'틈 {rg_.min_gap(w, 3):.2f}')
hardF = un([BD, RG, K2(ST), bat0, ph0, SP])
for n_ in 'RL':
    q_ = BM.tail_path(p, n_); b_ = BM.bead(q_[:10], 6); ok(f'꼬리 선 Ø6 전장 ~ 관 앞 끝 {n_} (배터리·폰·클램프 있음)', (b_^un([hardF, t22])).volume() < .05, f'{(b_^un([hardF, t22])).volume():.3f}')
    a_ = BM.bead(q_[9:], 6); ok(f'꼬리 선 Ø6 관 속 ~ 블록 플러그 {n_}', (a_^un([t22, VB_])).volume() < .05, f'{(a_^un([t22, VB_])).volume():.3f}')
CVT.run(ok, R, V3, BD, p)
# ---- 12-20 날개 뿌리 자동 커넥터 (JX-9 = VTOL MPX 9+2, 몸통 = 암, 날개 = 수 (±0.4~0.5 놂)). 치수 일부는 판매 그림에서 비율로 잰 가정 (rootconn.py)
for g_, m_ in (('28_*몸통*', HBd), ('28_*날개*', HWd)): t_ = ld(one(V3, g_)); ok(f'커넥터 꽂이 {g_[4:6]} = 설계', abs(t_.volume-m_.volume()) < .5, f'{np.round(t_.extents, 1)} {t_.volume*.00124:.1f} g')
for n_, a_, b_ in (('몸통 꽂이+암 ↔ 몸통', BS, BD), ('날개 꽂이+수 ↔ 날개', WS, w), ('암 ↔ 수 (다 끼운 자리)', FE, MA), ('몸통 쪽 ↔ 날개', BS, w), ('날개 쪽 ↔ 몸통', WS, BD), ('커넥터 ↔ 스파·핀', BS+WS, SP+gpin),
                   ('몸통 쪽 ↔ 배터리·폰 제자리', RCB, bat0+ph0), ('커넥터 ↔ 닫힌 뚜껑', RCB+RCW, LDc), ('왼쪽 커넥터 ↔ 왼쪽 날개·몸통', sy(BS)+sy(WS), (wl^sy(BS))+(BD^sy(WS)))):
    v_ = (a_^b_).volume(); ok(f'커넥터 겹침 0: {n_}', v_ < .01, f'{v_:.3f} mm3, 틈 {a_.min_gap(b_, 5):.2f}')
ok('커넥터 ↔ 클램프 (모든 레버 각)', max((K2(a)^(RCB+RCW)).volume() for a in (ST, 0, 30, 60, 90, 115)) < .01, f'틈 {min(K2(a).min_gap(RCB, 30) for a in (ST, 60, 115)):.1f} mm')
fl_ = [(dx, dz) for dx in (-.4, 0, .4) for dz in (-.45, 0, .45)]; ok('수 커넥터가 꽂이 안에서 ±0.4 (앞뒤) / ±0.45 (위아래) 놂 (날개·꽂이·몸통 벽에 안 닿음)', max((MA.translate([dx, 0, dz])^(HWd+w+BD)).volume() for dx, dz in fl_) < .01)
WA_ = un([AR, WS]); dm_ = sorted(set(np.round(np.arange(0, 20, .5), 2).tolist()+dd)); q_ = [(WA_.translate([0, d, 0])^(st_+SPt+BS)).volume() for d in dm_]
ok('날개 끼우는 길 (커넥터·핀·스파 포함, 0.5 mm 씩, 레버 열림)', max(q_) < .5, f'최대 {max(q_):.2f} mm3')
d_pin = 52.5-C['y0']; d_sh = RC.F+RC.FEM['nose'][2]-RC.MY; d_ct = RC.CONTACT; R['커넥터 물리는 차례 (날개 틈 mm)'] = dict(핀=d_pin, 커넥터통=d_sh, 접점=d_ct, 다끼움틈=RC.GAPY)
ok('끼울 때 차례: 스파 (처음부터) → 핀 → 커넥터 통 → 접점, 다 닫아도 커넥터 바닥 틈 0.3 (힘은 클램프가)', d_pin > d_sh+2 and d_sh > d_ct > 1 and RC.GAPY > .2, R['커넥터 물리는 차례 (날개 틈 mm)'])
cw_ = M_cut = RC.wing_cut(); sk2 = []
for y_ in np.arange(53.5, 78, 1.5):
    so_ = max(sec(rt, y_), key=lambda k: k.area); cs_ = trimesh.Trimesh(*(lambda g_: (g_.vert_properties[:, :3].astype(float), g_.tri_verts))(M_cut.to_mesh()), process=False).section(plane_origin=[0, y_, 0], plane_normal=[0, 1, 0])
    if cs_ is None: continue
    for l_ in cs_.discrete:
        c_ = Polygon(l_[:, [0, 2]]).buffer(0)
        if so_.intersects(c_): sk2.append((round(float(y_), 1), round(float(so_.exterior.distance(c_)), 2)))
R['커넥터 자리 날개 살'] = sk2; ok('커넥터 자리 날개 살 2 mm 넘음 (날개 겉면까지)', min(v_ for _, v_ in sk2) > 2, f'최소 {min(v_ for _, v_ in sk2):.2f} mm (y {min(sk2, key=lambda q: q[1])[0]})')
sw_ = trimesh.Trimesh(*(lambda g_: (g_.vert_properties[:, :3].astype(float), g_.tri_verts))(BD.to_mesh()), process=False).section(plane_origin=[0, 51.0, 0], plane_normal=[0, 1, 0]); pw_ = [Polygon(l_[:, [0, 2]]).buffer(0) for l_ in sw_.discrete]
hc_ = [q for q in pw_ if abs(q.centroid.x-RC.CX) < 25 and abs(q.centroid.y-RC.CZ) < 10 and q.area < 400]; ho_ = [q for q in pw_ if q not in hc_]; wall_ = max(ho_, key=lambda q: q.area)
lig_ = min(min(a_.distance(b_) for b_ in ho_ if b_ is not wall_) if len(ho_) > 1 else 99 for a_ in hc_); edge_ = min(wall_.exterior.distance(a_) for a_ in hc_)
R['몸통 벽 커넥터 구멍'] = dict(구멍수=len(hc_), 다른구멍까지=round(lig_, 2), 벽가장자리까지=round(edge_, 2)); ok('몸통 옆벽: 커넥터·나사 구멍 둘레 살 2 mm 넘음', len(hc_) == 3 and min(lig_, edge_) > 2, R['몸통 벽 커넥터 구멍'])
sc_ = [cyl((RC.CX+s_*RC.PS, RC.FB+.5, RC.CZ), (RC.CX+s_*RC.PS, RC.FB+8.5, RC.CZ), 4.6)-cyl((RC.CX+s_*RC.PS, RC.FB, RC.CZ), (RC.CX+s_*RC.PS, RC.FB+9, RC.CZ), 2.1) for s_ in (-1, 1)]; vs_ = [round((q-w).volume(), 2) for q in sc_]
ok('날개 쪽 꽂이 나사 M2.5 둘레 Ø4.6 x 8 이 모두 날개 살 (전선 길·빈곳으로 안 뚫림)', max(vs_) < .5, f'빈 곳 {vs_} mm3')
bw_ = tube_([(RC.CX, RC.F-RC.FEM['fl']-RC.FEM['tail']-.5, RC.CZ), (RC.CX, 40, RC.CZ-4), (RC.CX, 40, 48)], 6); ok('몸통 쪽 선 Ø6: 암 뒤 → 옆벽 따라 아래로 (배터리·폰·클램프·뚜껑과 겹침 0)', (bw_^un([BD, bat0, ph0, K2(ST), LDc])).volume() < .05, f'{(bw_^un([BD, bat0, ph0, K2(ST), LDc])).volume():.3f}')
nd_ = {a: round((p['trZ']-127-L2.ZG-L2.SUS['st'])*math.cos(math.radians(a))-(L2.LEG['front']['foot']-L2.RUB['D']/2-NM.XPROP+6)*math.sin(math.radians(a)), 1) for a in (0, 3, 5)}; R['코 숙임: 앞 프롭 (날이 아래로 섬) ↔ 땅, 앞다리 다 눌림'] = nd_
ok('코 3도 숙이고 앞다리가 다 눌려도 앞 프롭 ↔ 땅 5 mm 이상 (5도는 닿음 → 코 숙인 착지 한계 3도)', nd_[3] >= 5, f'{nd_} mm')
# ---- 12-25 끼우는 길: 다 끼운 자리만 보면 놓치는 것 (이음고리 끝이 좁은 입구를 못 지나갔음) -> 저장된 STL 을 0.5 mm 씩 밀어 봄. (부품, 걸리는 것, 빼는 방향, 거리)
RG_ = {n: fit(one(V3, f'01_몸통_이음고리_조각{n}*'), x_)[0] for n, x_ in (('1-2', X12_), ('3-4', 461))}; R1_, R3_ = RG_['1-2'], RG_['3-4']; B1, B2, B3, B4 = BP; ALLB = un([BD, R1_, R3_])
CO_, SD_, BR_, TU_, PL_36 = LG_['다리 모서리 앞 오른쪽'], LG_['다리 받침 앞'], LG_['다리 가로대 앞'], LG_['다리 관 앞 오른쪽'], LG_['다리 마개 앞 오른쪽']; FO_38 = L2.put(FT_.translate([0, 0, -L2.UG]), 'front', 1)
SW = [('이음고리 1-2 ↔ 몸통 1 (뒤에서)', R1_, B1, (1, 0, 0), 30), ('이음고리 1-2 ↔ 몸통 2 (앞에서)', R1_, B2, (-1, 0, 0), 30), ('몸통 2 를 고리 붙은 몸통 1 에', B2, un([B1, R1_, pg]), (1, 0, 0), 30),
      ('몸통 3 을 몸통 2 의 입술에', B3, B2, (1, 0, 0), 30), ('이음고리 3-4 ↔ 몸통 3 (뒤에서)', R3_, B3, (1, 0, 0), 30), ('이음고리 3-4 ↔ 몸통 4 (앞에서)', R3_, B4, (-1, 0, 0), 30), ('몸통 4 를 고리 붙은 몸통 3 에', B4, un([B3, R3_]), (1, 0, 0), 30),
      ('코 플러그 19 ↔ 몸통 1 (뒤에서)', pg, B1, (1, 0, 0), 110), ('어댑터 32 ↔ 코 (앞에서)', AD_, un([B1, pg, RI_]), (-1, 0, 0), 40), ('코 연장 고리 33 (앞에서)', RI_, un([B1, pg]), (-1, 0, 0), 20),
      ('끈 다리 30 앞 (위에서)', SL_[0], ALLB, (0, 0, 1), 90), ('끈 다리 30 뒤 (위에서)', SL_[1], ALLB, (0, 0, 1), 90), ('뒤 멈춤 받침 31: 위로 8', SB0, ALLB, (0, 0, 1), 8), ('뒤 멈춤 받침 31: 뒤 뚜껑 자리까지', SB0.translate([0, 0, 8]), ALLB, (1, 0, 0), 90), ('뒤 멈춤 받침 31: 위로', SB0.translate([90, 0, 8]), ALLB, (0, 0, 1), 90),
      ('허브 20 ↔ 날개 (밑에서)', bl, w, (0, 0, -1), 40), ('꼬리 블록 11 ↔ 꼬리관·몸통 (뒤에서)', VB_, un([t22, BD]), (1, 0, 0), 80), ('타공판 06 ↔ 배 밑 (밑에서)', PLT_, BD, (0, 0, -1), 30), ('다리 받침 07 ↔ 배 밑·타공판 (밑에서)', SD_, un([BD, PLT_]), (0, 0, -1), 30), ('짐판 34 (밑에서)', PP_, un([BD, PLT_, LL_]), (0, 0, -1), 60),
      ('가로대 ↔ 받침 07 (옆에서)', BR_, SD_, (0, 1, 0), 260), ('모서리 08 ↔ 가로대·받침 (옆에서)', CO_, un([BR_, SD_]), (0, 1, 0), 60), ('다리 관 ↔ 모서리 08 (밑에서)', TU_, CO_, (0, 0, -1), 80), *([('발·마개 36 ↔ 다리 관 (밑에서)', FO_38, TU_, (0, 0, -1), 30)] if RO_ else [('마개 36 ↔ 다리 관 (위에서)', PL_36, TU_, (0, 0, 1), 30), ('발 38 ↔ 다리 관 (밑에서)', FO_38, TU_, (0, 0, -1), 30)])]
SWR = {n: max((round((a.translate([d*v for v in u])^b).volume(), 3), float(d)) for d in np.arange(0, L_+.1, .5)) for n, a, b, u, L_ in SW}; R['끼우는 길 (최대 겹침 mm3, 뺀 거리 mm)'] = SWR
for n, (v_, d_) in SWR.items(): ok('끼우는 길 0.5 mm 씩: '+n, v_ < .05, f'최대 {v_:.3f} mm3'+(f' (뺀 거리 {d_})' if v_ >= .05 else ''))
ok('이음고리 ↔ 몸통 접착 틈이 이음 앞뒤 모두 0.2 안 (고리 겉을 0.25 밀면 닿음)', min(min((g^box_).translate([0, s_*.25, 0]).__xor__(b).volume() for s_ in (1, -1)) for g, box_, b in ((R1_, NM.M.box(67, 79, -60, 60, 10, 70), B1), (R1_, NM.M.box(81, 87, -60, 60, 10, 70), B2), (R3_, NM.M.box(461, 465, -60, 60, 30, 50), B3), (R3_, NM.M.box(465, 472, -60, 60, 30, 50), B4))) > .5)
print('실패', bad); R['실패'] = bad
if len(A) > 2: json.dump(R, open(A[2], 'w', encoding='utf8'), ensure_ascii=False, indent=1, default=float)
