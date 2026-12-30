"""앞 옆판 한 장의 판 안 휨 (평면 응력, 2 mm, 직교 이방 아님). python plate_inplane.py h [창 아래 z] : 발에서 오는 힘. x 150 뒤와 코 받침을 잡음. 배터리 받침과 껍질은 안 넣음 (나쁜 쪽)"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1])); from body_lib import *; import keel, scipy.sparse as sp, scipy.sparse.linalg as sl
from shapely.geometry import Polygon; from shapely import contains_xy
h = float(sys.argv[1]); zw = float(sys.argv[2]) if len(sys.argv) > 2 else None; t = 2.; E, nu = 54000., .3
if zw: [w.update(z=[zw, w['z'][1]]) for w in IF['keel']['windows'] if w['x'][0] == 20]
if len(sys.argv) > 4: a_, b_ = float(sys.argv[3]), float(sys.argv[4]); [w.update(x=[a_, b_], z=[zw, float(sys.argv[5])]) for w in IF['keel']['windows'] if w['x'][0] == 20]; IF['keel']['windows'] = [w for w in IF['keel']['windows'] if w['x'][1]-w['x'][0] > 1]
S = keel.shapes()['옆판_2.0'][0]; xs = np.arange(-38, 180.01, h); zs = np.arange(47, 99.01, h); cx, cz = (xs[1:]+xs[:-1])/2, (zs[1:]+zs[:-1])/2; X, Z = np.meshgrid(cx, cz, indexing='ij'); A = np.zeros(X.shape, int)
for p in S.to_polygons(): p = np.array(p); a = np.sum(p[:,0]*np.roll(p[:,1], -1)-np.roll(p[:,0], -1)*p[:,1]); A += contains_xy(Polygon(p).buffer(0), X, Z)*(1 if a > 0 else -1)
A = A > 0
for x, z in ((34, 54.), (106, 56.3), (70, 54.)): A &= np.hypot(X-x, Z-z) > 1.7
D = E/(1-nu**2)*np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1-nu)/2]]); sg = np.array([(-1, -1), (1, -1), (1, 1), (-1, 1)])
def Bm(a, b): d = np.array([[s*(1+q*b), q*(1+s*a)] for s, q in sg])/4*2/h; B = np.zeros((3, 8)); B[0, ::2] = d[:,0]; B[1, 1::2] = d[:,1]; B[2, ::2] = d[:,1]; B[2, 1::2] = d[:,0]; return B
g = 1/np.sqrt(3); Ke = t*h*h/4*sum(Bm(a, b).T@D@Bm(a, b) for a in (-g, g) for b in (-g, g)); nz = len(zs); nid = lambda i, j: i*nz+j; el = np.argwhere(A); N = np.stack([nid(el[:,0]+a, el[:,1]+b) for a, b in ((0, 0), (1, 0), (1, 1), (0, 1))], 1); ed = np.stack([2*N, 2*N+1], -1).reshape(-1, 8); n = 2*len(xs)*nz
K = sp.coo_matrix((np.tile(Ke.ravel(), len(el)), (np.repeat(ed, 8, 1).ravel(), np.tile(ed, (1, 8)).ravel())), (n, n)).tocsr(); on = np.zeros(n//2, bool); on[np.unique(N)] = True; gx, gz = [a.ravel() for a in np.meshgrid(xs, zs, indexing='ij')]
fix = on & ((gx >= 150) | (np.hypot(gx+21, gz-67) < 0)); fr = np.flatnonzero(np.repeat(on & ~fix, 2)); so = sl.splu(K[fr][:, fr].tocsc())
def ring(x, z, dn): r = np.hypot(gx-x, gz-z); return on & (r < 1.7+h) & ((gz-z)*dn > .5)      # 나사가 구멍 한쪽을 누름
low = np.where(on.reshape(len(xs), nz).any(1), zs[on.reshape(len(xs), nz).argmax(1)], 1e9).repeat(nz)
def edge(x): return on & (np.abs(gx-x) <= 12) & (gz < low+h/2)
E_ = {x: edge(x) for x in (34., 106.)}; H_ = {34.: 54., 106.: 56.3}
CASES = (('landing, pulled side, front bolt', ((34., -241), (106., -30))), ('landing, pulled side, rear bolt', ((34., -30), (106., -241))), ('landing, pushed side, front', ((34., 312), (106., 100))), ('landing, pushed side, rear', ((34., 100), (106., 312))), ('bolt break front 510', ((34., -510), (106., -64))), ('bolt break rear 510', ((34., -64), (106., -510))), ('one bolt broken, push 660 front', ((34., 660), (106., 0))), ('one bolt broken, push 660 rear', ((34., 0), (106., 660))), ('balanced: rear bolt 510, front pushed 644', ((34., 644), (106., -510))), ('balanced: front bolt 510, rear pushed 644', ((34., -510), (106., 644))), ('balanced landing: rear bolt 321, front pushed 455', ((34., 455), (106., -321))))
for nm, L in CASES:
    f = np.zeros(n)
    for x, F_ in L:
        if not F_: continue
        k = ring(x, H_[x], -1) if F_ < 0 else E_[x]; f[2*np.flatnonzero(k)+1] += F_/k.sum()
    u = np.zeros(n); u[fr] = so.solve(f[fr]); s = (D@Bm(0, 0)@u[ed].T).T; vm = np.sqrt(s[:,0]**2-s[:,0]*s[:,1]+s[:,1]**2+3*s[:,2]**2); x_, z_ = cx[el[:,0]], cz[el[:,1]]; o = []
    for nn, k in (('hole', (np.hypot(x_-34, z_-54) < 6) | (np.hypot(x_-106, z_-56.3) < 6)), ('elsewhere', ~((np.hypot(x_-34, z_-54) < 6) | (np.hypot(x_-106, z_-56.3) < 6)) & (x_ < 147))): i = np.flatnonzero(k)[vm[k].argmax()]; o += [nn, round(float(vm[i])), (round(float(x_[i]), 1), round(float(z_[i]), 1)), 'shear', round(float(np.abs(s[k, 2]).max()))]
    print(*sys.argv[1:], nm, *o, 'dz mm', round(float(np.abs(u[1::2]).max()), 2), flush=True)
