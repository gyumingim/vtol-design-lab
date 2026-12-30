"""앞 옆판 한 장의 판 안 휨 (평면 응력, 2 mm, 직교 이방 아님). python plate_inplane.py h [창 아래 z] : 발에서 오는 힘. x 150 뒤와 코 받침을 잡음. 배터리 받침과 껍질은 안 넣음 (나쁜 쪽)"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1])); from body_lib import *; import keel, scipy.sparse as sp, scipy.sparse.linalg as sl
from shapely.geometry import Polygon; from shapely import contains_xy
h = float(sys.argv[1]); zw = None; t = 2.; E, nu = 54000., .3
if zw: [w.update(z=[zw, w['z'][1]]) for w in IF['keel']['windows'] if w['x'][0] == 20]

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
import json      # 과부하: 착지를 통째로 키워 안장 (2 mm 평균) 이나 센 볼트 (510 N) 가운데 먼저 끊기는 때까지, 앞 옆판
def field(x, sgn):
    f = np.zeros(n); k = ring(x, H_[x], -1) if sgn < 0 else E_[x]; f[2*np.flatnonzero(k)+1] += sgn/k.sum(); u = np.zeros(n); u[fr] = so.solve(f[fr]); return (D@Bm(0, 0)@u[ed].T).T
Un = {(x, s_): field(x, s_) for x in (34., 106.) for s_ in (-1, 1)}; x_, z_ = cx[el[:,0]], cz[el[:,1]]; ho = (np.hypot(x_-34, z_-54) < 6) | (np.hypot(x_-106, z_-56.3) < 6); J = json.load(open(sys.argv[-1]))
for row, v in J.items():
    lc = min(min(510/max(r[0], 1), r[2]) for r in v['rec']); W = {'case': [0]*5, 'each': [0]*5}
    for r in v['rec']:
        for tag, lam in (('case', lc), ('each', min(510/max(r[0], 1), r[2]))):
            for sd in (0, 2):
                T, P = r[4][sd:sd+2], r[5][sd:sd+2]; s = lam*sum(T[j]*Un[(x, -1)]+P[j]*Un[(x, 1)] for j, x in enumerate((34., 106.))); vm = np.sqrt(s[:,0]**2-s[:,0]*s[:,1]+s[:,1]**2+3*s[:,2]**2); w = W[tag]; a, b = vm[ho].max(), vm[~ho & (x_ < 147)].max()
                w[0] = max(w[0], round(float(a))); w[1] = max(w[1], round(float(b))); w[2] = max(w[2], round(lam*max(T))); w[3] = max(w[3], round(lam*max(P)))
    print(h, row, 'load factor at first break', round(lc, 2), '| plate MPa at M3 hole, elsewhere, bolt pull N, push N: whole landing scaled', W['case'][:4], '| every instant scaled on its own', W['each'][:4], flush=True)
