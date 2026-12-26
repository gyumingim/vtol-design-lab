"""허브 (C3) 의 안쪽 스파 구멍을 입체로 풂. python spar_hub3d.py [h ...] -> out/spar_hub_h.npz (띠 단위 해), out/spar_hub.json 은 spar_beam.py 가 씀
살 = 저장된 STEP (C3I + C3O, y 391 에서 붙음) 안쪽 가운데 겉에서 0.85 (벽 두 줄) 안이거나 꽉 채운 보강 (make_hub.py mods) 안. 자이로이드는 안 셈. 스파는 풀 없이 닿음 (만드는 그대로).
잘라 온 구역: x 167~247, y 372~411, z 48~92. 옆 (x), 밑 (z 48), 안쪽 (y 372) 자른 면을 잡고 y 411 은 풀어 둠 (바깥 날개와 붙은 도움은 안 셈). 벽돌 요소 h x 1 x h."""
import sys; sys.path.insert(0, 'C:/Users/a3162/vtol_cad/joints_pylib'); from hub_ring_fe import *; import time;
try: import pyamg
except ImportError: pyamg = None
SX, SZ, R0 = 207., 73.5, 10.2; BWs = 3.
def jac(K, f, x0, res): M = sp.diags(1/K.diagonal()); x, i = sl.cg(K, f, x0=x0, rtol=1e-5, maxiter=20000, M=M, callback=lambda q: res.append(0.)); res.append(np.linalg.norm(K@x-f)); return x
def ke(hx, hy, hz, nu=.36):
    g = 1/np.sqrt(3); N = np.array([[a, b, c] for a in (-1, 1) for b in (-1, 1) for c in (-1, 1)], float); l, G_ = nu/(1+nu)/(1-2*nu), 1/(2*(1+nu)); D = np.zeros((6, 6)); D[:3, :3] = l; D[range(3), range(3)] += 2*G_; D[range(3, 6), range(3, 6)] = G_
    def B(p):
        d = N/4*np.stack([(1+p[1]*N[:, 1])*(1+p[2]*N[:, 2])/hx, (1+p[0]*N[:, 0])*(1+p[2]*N[:, 2])/hy, (1+p[0]*N[:, 0])*(1+p[1]*N[:, 1])/hz], 1); M = np.zeros((6, 24)); i = np.arange(8)*3
        M[0, i], M[1, i+1], M[2, i+2] = d.T; M[3, i], M[3, i+1] = d[:, 1], d[:, 0]; M[4, i+1], M[4, i+2] = d[:, 2], d[:, 1]; M[5, i], M[5, i+2] = d[:, 2], d[:, 0]; return M
    return sum(B((a, b, c)).T@D@B((a, b, c)) for a in (-g, g) for b in (-g, g) for c in (-g, g))*hx*hy*hz/8, D@B((0, 0, 0))
def mask(h):
    hy = 1.; ex, ey, ez = np.arange(167, 247+h/2, h), np.arange(372, 411.5, hy), np.arange(48, 92+h/2, h); ax = [q[:-1]+np.diff(q)/2 for q in (ex, ey, ez)]; X, Z = np.meshgrid(ax[0], ax[2], indexing='ij'); V = np.zeros([len(a) for a in ax], bool); r = np.hypot(X-SX, Z-SZ); P = {}
    for n in ('C3I_R', 'C3O_R'): m = load(n); P[n] = trimesh.Trimesh(m.vertices[:, [1, 0, 2]], m.faces, process=False)
    from make_wing import osp as o_
    for j, y in enumerate(ax[1]):
        S = cut(P['C3I_R' if y < 391 else 'C3O_R'], float(y)+.013); K = shapely.contains_xy(S, X, Z); sk = K & ~shapely.contains_xy(S.buffer(-.85), X, Z); c = o_(y); s = sk | (K & (((r < 13.4) & (y > 382) & (y < 409)) | (abs(y-391) < .8) | (y > 407) & ~shapely.contains_xy(S.buffer(-1.7), X, Z) | ((abs(X-SX) < 9) & (Z > 59) & (Z < 66) & (abs(y-391) < 9)) | ((np.hypot(X-c[0], Z-c[2]) < 11.3) & (y > 380)))); V[:, j] = s & (r > R0)
    from scipy.ndimage import label; lb = label(V)[0]; q = lb[np.broadcast_to((r < 12)[:, None, :], V.shape) & V]; return lb == np.bincount(q).argmax(), (ex, ey, ez), ax, hy
def run(h):
    V, e, ax, hy = mask(h); I, J_, K_ = np.nonzero(V); print('h', h, '칸', len(I), flush=True); S = [len(a) for a in e]; n = np.stack([((I+a)*S[1]+J_+b)*S[2]+K_+c for a in (0, 1) for b in (0, 1) for c in (0, 1)], 1); us, n = np.unique(n, return_inverse=True); n = n.reshape(-1, 8); ix, iy, iz = us//(S[1]*S[2]), us//S[2] % S[1], us % S[2]; gone = (ix == 0) | (ix == S[0]-1) | (iz == 0) | (iy == 0); N = len(us); id_ = np.where(gone, -1, np.cumsum(~gone)-1); nf = int((~gone).sum()); Kq, DB = ke(h, hy, h); Kq = Kq*2700; K_s = None
    m = id_[n]; bl = np.broadcast_to(Kq.reshape(8, 3, 8, 3).transpose(0, 2, 1, 3), (1, 8, 8, 3, 3))
    for k0 in range(0, len(n), 30000):
        q = m[k0:k0+30000]; i_, j_ = np.repeat(q[:, :, None], 8, 2), np.repeat(q[:, None, :], 8, 1); ok = (i_ >= 0) & (j_ >= 0); d_ = np.broadcast_to(bl, (len(q), 8, 8, 3, 3))[ok]; A_ = sp.coo_matrix((d_.ravel(), ((i_[ok][:, None, None]*3+np.arange(3)[None, :, None]).repeat(3, 2).ravel(), (j_[ok][:, None, None]*3+np.arange(3)[None, None, :]).repeat(3, 1).ravel())), (3*nf, 3*nf)).tocsr(); K_s = A_ if K_s is None else K_s+A_
    xyz = np.c_[e[0][ix], e[1][iy], e[2][iz]][~gone]; x0, y0, z0 = (xyz-xyz.mean(0)).T; Bn = np.zeros((3*nf, 6)); Bn[0::3, 0] = Bn[1::3, 1] = Bn[2::3, 2] = 1; Bn[0::3, 3], Bn[1::3, 3] = -y0, x0; Bn[1::3, 4], Bn[2::3, 4] = -z0, y0; Bn[0::3, 5], Bn[2::3, 5] = z0, -x0
    ml = pyamg and pyamg.smoothed_aggregation_solver(K_s.tobsr((3, 3)), Bn, strength=('symmetric', dict(theta=.08)), max_coarse=400, coarse_solver='splu'); act = np.repeat(~gone, 3); d = (n[:, :, None]*3+np.arange(3)).reshape(-1, 24); cx, cy, cz = ax[0][I], ax[1][J_], ax[2][K_]; rr = np.hypot(cx-SX, cz-SZ); Yc = np.arange(381+BWs/2, 411, BWs); o = dict(Yc=Yc, P=np.c_[cx, cy, cz, rr])
    for sg, nm in ((1, 'u'), (-1, 'd')):
        L_, G_ = [], []; u = np.zeros(3*N)
        for y in Yc:
            k = (rr < R0+1.2*h) & ((cz-SZ)*sg > 0) & (abs(cy-y) < BWs/2); c = (cz[k]-SZ)*sg/rr[k]; q = c/(c*abs(cz[k]-SZ)/rr[k]).sum(); f = np.zeros(3*N)
            for a in range(8): np.add.at(f, 3*n[k, a], q*(cx[k]-SX)/rr[k]/8); np.add.at(f, 3*n[k, a]+2, q*(cz[k]-SZ)/rr[k]/8)
            res = []; x_ = ml.solve(f[act], x0=u[act], tol=1e-5, maxiter=300, accel='cg', residuals=res) if ml else jac(K_s, f[act], u[act], res); u = np.zeros(3*N); u[act] = x_; L_.append((f, u.copy())); G_.append((u[d]@DB.T*2700).astype(np.float32)); print(' ', nm, y, len(res), f'{res[-1]/np.linalg.norm(f):.0e}', flush=True)
        o['C'+nm] = np.array([[fi@uj for _, uj in L_] for fi, _ in L_]); o['S'+nm] = np.stack(G_)
    np.savez_compressed(HERE/f'out/spar_hub_{h:g}.npz', **o); print('저장', h, flush=True)
if __name__ == '__main__': [run(float(h)) for h in sys.argv[1:] or ('.6', '.4')]
