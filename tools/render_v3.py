"""v3 단면·모습 그림 (창 없음). python tools/render_v3.py [v3 폴더] [그림 폴더]"""
import sys, pathlib, numpy as np, trimesh, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import v3_params, make_v3; CP = make_v3.CP
plt.rcParams['font.family'] = 'Malgun Gothic'; plt.rcParams['axes.unicode_minus'] = False
V3 = pathlib.Path(sys.argv[1]); O = pathlib.Path(sys.argv[2]); O.mkdir(exist_ok=True); p = v3_params.read()
one = lambda g: trimesh.load(next(V3.glob(g)))
w = one('02_날개_오른쪽*'); b0 = one('20_*오른쪽*'); X, Z, Y, BZ = p['sparX'], p['sparZ'], p['boomY'], p['boomZ']; E = p['sparEnd']; DD = make_v3.design(p); WY = DD['wireY']; SY0 = WY['sig'][0]-make_v3.SIG_END[0]   # 12-19: 붐·스파 끝·전선 자리는 계산
HB = make_v3.HUB; b = trimesh.Trimesh(b0.vertices[:, [1, 2, 0]], b0.faces, process=False); b.apply_translation([make_v3.hub_x()[2]-b.bounds[0][0], Y-HB['yin']-b.bounds[0][1], BZ-HB['pad']-b.bounds[0][2]])      # 12-19 허브
def cut(ax, m, ax_i, at, c, i, j):
    from matplotlib.path import Path; from matplotlib.patches import PathPatch
    n = [0, 0, 0]; n[ax_i] = 1; o = [0, 0, 0]; o[ax_i] = at; s = m.section(plane_origin=o, plane_normal=n); V = []; C = []
    if s is None: return
    for l in s.discrete:
        q = l[:, [i, j]]; V += list(q); C += [Path.MOVETO]+[Path.LINETO]*(len(q)-2)+[Path.CLOSEPOLY]
    import shapely; from shapely.geometry import Polygon
    g = None
    for l in s.discrete: q = Polygon(l[:, [i, j]]).buffer(0); g = q if g is None else g.symmetric_difference(q)
    for q in getattr(g, 'geoms', [g]):
        V = []; C = []
        for r in [q.exterior, *q.interiors]: k = np.array(r.coords); V += list(k); C += [Path.MOVETO]+[Path.LINETO]*(len(k)-2)+[Path.CLOSEPOLY]
        ax.add_patch(PathPatch(Path(V, C), fc=c, ec='k', lw=.6))
W, B, K = '#cfe0f5', '#7ee0b5', '#444'
fig, A = plt.subplots(2, 1, figsize=(13, 9)); a = A[0]
cut(a, w, 1, Y, W, 0, 2); cut(a, b, 1, Y+10, B, 0, 2); a.add_patch(Circle((X, Z), 10, fc=K)); a.add_patch(Rectangle((p['boomX0'], BZ-12.5), p['boomX1']-p['boomX0'], 25, fc='#888', alpha=.5)); a.set(xlim=(130, 365), ylim=(22, 100), title=f'붐 자리 옆 단면 (날개·스파는 y={Y}, 블록은 y={Y+10}): 파랑 날개, 초록 블록, 검정 스파, 회색 붐')
a = A[1]; cut(a, w, 0, X, W, 1, 2); cut(a, b, 0, X, B, 1, 2); a.add_patch(Circle((Y, BZ), 12.5, fc='#888', alpha=.6)); a.add_patch(Rectangle((40, Z-10), E-40, 20, fc=K, alpha=.45))
oa, ob = [X, p['oA'][1], Z], [X, p['oB'][1], Z]; a.fill([oa[1], ob[1], ob[1], oa[1]], [oa[2]-6, ob[2]-6, ob[2]+6, oa[2]+6], color='#222', alpha=.5)
for c in [c_ or DD['pocketY'][1] for c_ in make_v3.CUTS]: a.axvline(c, color='r', ls='--', lw=.8)
a.set(xlim=(30, 720), ylim=(20, 105), title='스파 따라 자른 단면 (앞에서 봄). 빨강 점선 = 조각 경계', aspect=2)
A[0].set_aspect('equal'); plt.tight_layout(); plt.savefig(O/'v3_단면_전체.png', dpi=110); plt.close()
fig, A = plt.subplots(1, 3, figsize=(17, 7)); a = A[0]
cut(a, w, 0, X, W, 1, 2); cut(a, b, 0, X, B, 1, 2); a.add_patch(Circle((Y, BZ), 12.5, fc='#888', alpha=.6)); a.add_patch(Rectangle((270, Z-10), E-270, 20, fc=K, alpha=.4)); a.set(xlim=(Y-30.5, Y+30.5), ylim=(24, 96), title='앞에서 본 단면 (스파 축)')
a = A[1]; cut(a, w, 0, X+13, W, 1, 2); cut(a, b, 0, X+13, B, 1, 2); a.add_patch(Circle((Y, BZ), 12.5, fc='#888', alpha=.6))
a.add_patch(Rectangle((Y-6, BZ-21.2), 12, 3, fc='#b8860b')); a.add_patch(Rectangle((Y+6, BZ-22.45), 3, 5.5, fc='#b8860b')); a.set(xlim=(Y-30.5, Y+30.5), ylim=(24, 96), title='나사 자리 단면 (x +13): M3x12 + 인서트')
a = A[2]; cut(a, w, 1, Y+10, W, 0, 2); cut(a, b, 1, Y+10, B, 0, 2); a.add_patch(Circle((X, Z), 10, fc=K)); a.set(xlim=(150, 215), ylim=(24, 96), title=f'옆에서 본 단면 y={Y+10}')
for a in A: a.set_aspect('equal'); a.grid(alpha=.3)
plt.tight_layout(); plt.savefig(O/'v3_이음블록_단면.png', dpi=110); plt.close()
def show(a, m, c, al=1, v=(22, -50)):
    n = m.face_normals; L = np.array([.3, -.6, .74]); s = .45+.55*np.clip(np.abs(n@L), 0, 1); col = np.c_[np.array(matplotlib.colors.to_rgb(c))*s[:, None], np.full(len(n), al)]
    a.add_collection3d(Poly3DCollection(m.triangles, facecolors=col, edgecolors='none')); a.view_init(*v)
def lim(a, m): c = m.bounds.mean(0); r = m.extents.max()/2; a.set_xlim(c[0]-r, c[0]+r); a.set_ylim(c[1]-r, c[1]+r); a.set_zlim(c[2]-r, c[2]+r); a.set_box_aspect((1, 1, 1))
fig = plt.figure(figsize=(17, 6)); P2 = one('02_날개조각_오른쪽_2of5*')
for k, (m, c, v, t) in enumerate([(b0, B, (20, -60), '이음 블록 (출력 자세)'), (b, B, (15, -35), '이음 블록 (비행기 자세)'), (P2, '#9fc0ea', (35, 160), '날개 조각 2 (출력 자세, 아래쪽이 보임)')]):
    a = fig.add_subplot(1, 3, k+1, projection='3d'); show(a, m, c, 1, v); lim(a, m); a.set_title(t)
plt.tight_layout(); plt.savefig(O/'v3_모습.png', dpi=110)

plt.close()
# ---- 몸통: 조각을 비행기 자리로
XC = [-63.75, *make_v3.BCUT[1:4], 630]; V2 = V3.parent/'출력_STL_075_v2' if (V3.parent/'출력_STL_075_v2').exists() else pathlib.Path.home()/'Desktop'/'출력_STL_075_v2'
zmin = [0.2, 0.02, 0.08, 20.7]; BP = []
for i, dn in enumerate((1, 0, 1, 0)):
    t = one(f'01_몸통조각_{i+1}of4*'); v = t.vertices; q = np.c_[(XC[i+1]-v[:, 2]) if dn else (XC[i]+v[:, 2]), v[:, 1] if dn else v[:, 0], v[:, 0] if dn else v[:, 1]]
    t = trimesh.Trimesh(q, t.faces, process=False); t.apply_translation([0, -t.bounds[:, 1].mean(), zmin[i]-t.bounds[0][2]]); BP.append(t)
LID = trimesh.load(next(V2.glob('10_*'))); C4 = ['#f5d9b8', '#f0c08a', '#f5d9b8', '#f0c08a']
L_, W_, H_ = p['bat']; wl = one('02_날개_왼쪽*')
fig, A = plt.subplots(3, 1, figsize=(15, 15)); a = A[0]
for t, c in zip(BP, C4): cut(a, t, 1, 0.3, c, 0, 2)
a.add_patch(Circle((X, Z), 10, fc=K)); a.add_patch(Rectangle((p['batX0'], p['batZ0']), L_, H_, fc='#8bd', alpha=.6)); a.add_patch(Rectangle((453, 35.5), 280, 22, fc='#888', alpha=.5))
a.set(xlim=(-75, 640), ylim=(-5, 110), title='몸통 가운데 단면 (옆에서 봄): 검정 스파, 파랑 배터리, 회색 꼬리관. 색 바뀌는 곳 = 조각 경계')
a = A[1]
for t, c in zip(BP, C4): cut(a, t, 1, 47, c, 0, 2)
a.add_patch(Circle((X, Z), 10, fc=K)); a.add_patch(Circle((CP['x'], CP['z']), 5, fc=K)); a.set(xlim=(60, 420), ylim=(-5, 110), title='y = 47 단면 (옆벽 근처): 스파 통, 클램프 핀')
a = A[2]
for t, c in zip(BP, C4): cut(a, t, 2, CP['z'], c, 0, 1)
for m in (w, wl): cut(a, m, 2, CP['z'], W, 0, 1)
a.add_patch(Rectangle((X-7, -120), 14, 240, fc=K, alpha=.6))
for s in (1, -1): a.add_patch(Rectangle((CP['x']-5, min(s*39.2, s*120.2)), 10, 81, fc='r'))
a.set(xlim=(90, 420), ylim=(-115, 115), title='위에서 본 단면 (클램프 핀 높이): 파랑 날개, 빨강 핀, 검정 스파')
for a in A: a.set_aspect('equal'); a.grid(alpha=.3)
plt.tight_layout(); plt.savefig(O/'v3_몸통_단면.png', dpi=100); plt.close()
fig = plt.figure(figsize=(18, 11))
for k, (g, v) in enumerate([('01_몸통조각_1of4*', (25, 130)), ('01_몸통조각_2of4*', (25, 200)), ('01_몸통조각_3of4*', (25, 60)), ('01_몸통조각_4of4*', (25, 60)), ('01_몸통_이음고리_조각1-2*', (35, -60)), ('01_몸통_이음고리_조각3-4*', (35, -60)), ('02_날개조각_오른쪽_1of5*', (15, 20)), ('02_날개조각_오른쪽_5of5*', (15, 110))]):
    m = one(g); a = fig.add_subplot(2, 4, k+1, projection='3d'); show(a, m, '#e9b87c' if k < 6 else '#9fc0ea', 1, v); lim(a, m); a.set_title(g.strip('*')+' (출력 자세)', fontsize=10)
plt.tight_layout(); plt.savefig(O/'v3_몸통_조각.png', dpi=90)

plt.close()
fig, A = plt.subplots(3, 1, figsize=(16, 13)); a = A[0]
cut(a, w, 2, 75, W, 1, 0)
for t, c in zip(BP, C4): cut(a, t, 2, 75, c, 1, 0)
a.add_patch(Rectangle((0, X-9.6), E, 19.2, fc=K, alpha=.5)); a.plot([44, Y-32.5], [213, 213], 'r', lw=3); a.plot([44, SY0+3.62, SY0+4.12], [235.5, 235.5, 245], 'b', lw=2)
a.set(xlim=(20, 480), ylim=(355, 140), title='위에서 본 단면 (z 75): 빨강 전원선, 파랑 신호선, 검정 스파. 왼쪽 주황 = 몸통')
for a, xc, pts, c, t in ((A[1], 213, [(44, 48), (44, 75.45), (Y-32.5, 75.45), (Y-23.5, 62), (Y-23.5, 52)], 'r', '전원 길 x 213'), (A[2], 235.5, [(44, 48), (44, 74.35), (Y-31.5, 74.35), (Y-23.5, 62), (Y-23.5, 52)], 'b', '신호 길 x 235.5 (더 나가서 서보 주머니까지)')):
    cut(a, w, 0, xc, W, 1, 2)
    for q, k in zip(BP, C4): cut(a, q, 0, xc, k, 1, 2)
    a.add_patch(Circle((Y, BZ), 12.5, fc='#888', alpha=.5)); a.plot(*zip(*pts), color=c, lw=2); a.set(xlim=(20, 480), ylim=(30, 110), title=t)
for a in A: a.set_aspect('equal'); a.grid(alpha=.3)
plt.tight_layout(); plt.savefig(O/'v3_전선길.png', dpi=95); plt.close()
fig, a = plt.subplots(figsize=(15, 6))
for t, c in zip(BP, C4): cut(a, t, 1, 0.3, c, 0, 2)
a.add_patch(Circle((X, Z), 10, fc=K)); a.add_patch(Rectangle((p['batX0'], p['batZ0']), L_, H_, fc='#8bd', alpha=.6))
for x0, z0, c, t in ((63.75, 12, 'r', '페이지 자리 (겹침)'), (129, 17.63, 'orange', 'A 보스 위 (배터리를 25.2 까지 올려야)'), (175.7, 17.63, 'g', 'B 배터리 뒤')): a.add_patch(Rectangle((x0, z0), 147, 7.6, fill=False, ec=c, lw=2, label=t))
a.legend(loc='upper right'); a.set(xlim=(-70, 400), ylim=(-5, 110), title='폰 (S24) 자리 비교: 파랑 배터리, 검정 스파'); a.set_aspect('equal'); a.grid(alpha=.3); plt.tight_layout(); plt.savefig(O/'v3_폰자리.png', dpi=90)

plt.close()
# ---- 날개 클램프
import math
tr = lambda m: trimesh.Trimesh(*(lambda g: (g.vert_properties[:, :3].astype(float), g.tri_verts))(m.to_mesh()), process=False)
kb, kj, kv = make_v3.clamp(); CX, CZ, AZ = CP['x'], CP['z'], CP['z']-CP['drop']
jw = lambda a: tr(kj.translate([0, 0, make_v3.jaw_dz(a)])); lv = lambda a: tr(kv.translate([-CX, 0, -AZ]).rotate([0, -a, 0]).translate([CX, 0, AZ]))
CC = ('#b8c4d6', '#f2a65a', '#6fbf73'); pinm = tr(make_v3.cyl((CX, 39.2, CZ), (CX, 120.2, CZ), 10)-(make_v3.cyl((CX, 41.5, CZ), (CX, 45.5, CZ), 12)-make_v3.cyl((CX, 30, CZ), (CX, 60, CZ), 7)))
fig, A = plt.subplots(1, 4, figsize=(21, 7.5))
for a, ang in zip(A, (CP['stop'], 115)):
    cut(a, BP[1], 1, 43.3, C4[1], 0, 2); cut(a, tr(kb), 1, 46.2, CC[0], 0, 2); cut(a, jw(ang), 1, 43.3, CC[1], 0, 2); cut(a, lv(ang), 1, 43.3, '#2f7d3a', 0, 2); cut(a, lv(ang), 1, 35, CC[2], 0, 2); cut(a, pinm, 1, 43.3, '#555', 0, 2)
    a.set(xlim=(240, 315), ylim=(8, 92), title=('닫힘 (-5도에서 멈춤)' if ang < 0 else '열림 (위로 115도)')+' — 몸통 안에서 오른쪽 벽을 봄')
a = A[2]; cut(a, BP[1], 0, CX, C4[1], 1, 2); cut(a, w, 0, CX, W, 1, 2); cut(a, LID, 0, CX, '#d7b4e8', 1, 2)
for m, c in ((tr(kb), CC[0]), (jw(0), CC[1]), (lv(CP['stop']), CC[2]), (pinm, '#555')): cut(a, m, 0, CX, c, 1, 2)
a.add_patch(Rectangle((-35.3, 17.63), 70.6, 7.6, fc='none', ec='g', lw=2)); a.set(xlim=(15, 125), ylim=(8, 98), title='앞에서 본 단면 (핀 자리, 닫힘): 보라 뚜껑, 초록 테두리 폰')
A[3].remove(); a = fig.add_subplot(1, 4, 4, projection='3d'); al = []
for m, c, d in ((tr(kb), CC[0], 0), (jw(0), CC[1], -18), (lv(CP['stop']), CC[2], -36), (pinm, '#888888', 25)): m = m.copy(); m.apply_translation([0, d, 0]); al.append(m); show(a, m, c, 1, (20, -120))
lim(a, trimesh.util.concatenate(al)); a.set_title('분해 (회색 받침, 주황 턱, 초록 레버, 핀)')
for a in A[:3]: a.set_aspect('equal'); a.grid(alpha=.3)
plt.tight_layout(); plt.savefig(O/'v3_날개클램프.png', dpi=80)
