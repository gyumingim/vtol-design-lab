"""v3 단면·모습 그림 (창 없음). python tools/render_v3.py [v3 폴더] [그림 폴더]"""
import sys, pathlib, numpy as np, trimesh, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import v3_params
plt.rcParams['font.family'] = 'Malgun Gothic'; plt.rcParams['axes.unicode_minus'] = False
V3 = pathlib.Path(sys.argv[1]); O = pathlib.Path(sys.argv[2]); O.mkdir(exist_ok=True); p = v3_params.read()
one = lambda g: trimesh.load(next(V3.glob(g)))
w = one('02_날개_오른쪽*'); b0 = one('20_*'); X, Z, Y, BZ = p['sparX'], p['sparZ'], p['boomY'], p['boomZ']
b = trimesh.Trimesh(b0.vertices[:, [2, 0, 1]], b0.faces, process=False); b.apply_translation([X-22.5-b.bounds[0][0], Y-16.5-b.bounds[0][1], BZ-24-b.bounds[0][2]])
def cut(ax, m, ax_i, at, c, i, j):
    from matplotlib.path import Path; from matplotlib.patches import PathPatch
    n = [0, 0, 0]; n[ax_i] = 1; o = [0, 0, 0]; o[ax_i] = at; s = m.section(plane_origin=o, plane_normal=n); V = []; C = []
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
cut(a, w, 1, Y, W, 0, 2); cut(a, b, 1, Y+10, B, 0, 2); a.add_patch(Circle((X, Z), 10, fc=K)); a.add_patch(Rectangle((100, BZ-12.5), 290, 25, fc='#888', alpha=.5)); a.set(xlim=(130, 365), ylim=(22, 100), title=f'붐 자리 옆 단면 (날개·스파는 y={Y}, 블록은 y={Y+10}): 파랑 날개, 초록 블록, 검정 스파, 회색 붐')
a = A[1]; cut(a, w, 0, X, W, 1, 2); cut(a, b, 0, X, B, 1, 2); a.add_patch(Circle((Y, BZ), 12.5, fc='#888', alpha=.6)); a.add_patch(Rectangle((40, Z-10), 335, 20, fc=K, alpha=.45))
oa, ob = p['oA'], p['oB']; a.fill([oa[1], ob[1], ob[1], oa[1]], [oa[2]-6, ob[2]-6, ob[2]+6, oa[2]+6], color='#222', alpha=.5)
for c in (193.5, 339.3, 461.25, 587.25): a.axvline(c, color='r', ls='--', lw=.8)
a.set(xlim=(30, 720), ylim=(20, 105), title='스파 따라 자른 단면 (앞에서 봄). 빨강 점선 = 조각 경계', aspect=2)
A[0].set_aspect('equal'); plt.tight_layout(); plt.savefig(O/'v3_단면_전체.png', dpi=110); plt.close()
fig, A = plt.subplots(1, 3, figsize=(17, 7)); a = A[0]
cut(a, w, 0, X, W, 1, 2); cut(a, b, 0, X, B, 1, 2); a.add_patch(Circle((Y, BZ), 12.5, fc='#888', alpha=.6)); a.add_patch(Rectangle((270, Z-10), 105, 20, fc=K, alpha=.4)); a.set(xlim=(292, 353), ylim=(24, 96), title='앞에서 본 단면 (스파 축)')
a = A[1]; cut(a, w, 0, X+13, W, 1, 2); cut(a, b, 0, X+13, B, 1, 2); a.add_patch(Circle((Y, BZ), 12.5, fc='#888', alpha=.6))
a.add_patch(Rectangle((Y-6, BZ-21.2), 12, 3, fc='#b8860b')); a.add_patch(Rectangle((Y+6, BZ-22.45), 3, 5.5, fc='#b8860b')); a.set(xlim=(292, 353), ylim=(24, 96), title='나사 자리 단면 (x +13): M3x12 + 인서트')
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
