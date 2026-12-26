"""먼 받침 구멍 둘레의 그물 줄이기 검사: 덩어리만 (x 274~298, y 181~205, 옆면 고정) 떼어 0.5 / 0.35 / 0.25 mm 요소로 같은 힘을 풀어 최댓값이 어디로 가는지 봄. -> out/pin_mesh.json
힘: 첫 띠 4 mm 에만 350 N (선 접촉) 과, 24 mm 에 고르게 350 N. 값 = 구멍에서 a mm 떨어진 고리의 가장 큰 주응력 (a = 0.25, 0.5, 0.75, 1.0). python pin_mesh.py"""
import sys, json, time, datetime; sys.path.insert(0, 'C:/Users/a3162/vtol_cad/joints_pylib'); from pin_seat_3d import *; import pyamg, scipy.sparse as sp, gc
from pin_seat_3d import ke as _ke
def run(h):
    import pin_seat_3d as q; hy = 2*h; q.h, q.hy = h, hy; ax = [np.arange(274, 298, h)+h/2, np.arange(181, 205, hy)+hy/2, np.arange(55, 92, h)+h/2]; X, Z = np.meshgrid(ax[0], ax[2], indexing='ij'); r = np.hypot(X-PX, Z-PZ); V = np.zeros([len(a) for a in ax], bool)
    for j, y in enumerate(ax[1]): V[:, j] = shapely.contains_xy(sec(y), X, Z) & (r > 7.)
    from scipy.ndimage import label; lb = label(V)[0]; V = lb == np.bincount(lb[lb > 0]).argmax(); I, J_, K_ = np.nonzero(V); S = [len(a)+1 for a in ax]; n = np.stack([((I+a)*S[1]+J_+b)*S[2]+K_+c for a in (0, 1) for b in (0, 1) for c in (0, 1)], 1); used, n = np.unique(n, return_inverse=True); n = n.reshape(-1, 8); N = len(used); ix, iy, iz = used//(S[1]*S[2]), used//S[2] % S[1], used % S[2]; gone = (ix == 0) | (ix == S[0]-1); id_ = np.where(gone, -1, np.cumsum(~gone)-1); nf = int((~gone).sum()); Ka, DA = _ke(h); Ka = Ka*E1; KK = None; bl0 = Ka.reshape(8, 3, 8, 3).transpose(0, 2, 1, 3)
    for k0 in range(0, len(n), 40000):
        m = id_[n[k0:k0+40000]]; i_, j_ = np.repeat(m[:, :, None], 8, 2), np.repeat(m[:, None, :], 8, 1); ok = (i_ >= 0) & (j_ >= 0); bl = np.broadcast_to(bl0, (len(m), 8, 8, 3, 3))[ok]; uq, iv = np.unique(i_[ok].astype(np.int64)*nf+j_[ok], return_inverse=True); dat = np.stack([np.bincount(iv, bl[:, p, w], len(uq)) for p in range(3) for w in range(3)], 1).reshape(-1, 3, 3); b_ = sp.bsr_matrix((dat, uq % nf, np.r_[0, np.cumsum(np.bincount(uq//nf, minlength=nf))]), shape=(3*nf, 3*nf)); KK = b_ if KK is None else KK+b_
    del bl, dat, b_, i_, j_, ok, uq, iv; gc.collect(); P = np.c_[ix*h, iy*hy, iz*h][~gone].astype(float); P -= P.mean(0); x0, y0, z0 = P.T; B = np.zeros((3*nf, 6)); B[0::3, 0] = B[1::3, 1] = B[2::3, 2] = 1; B[0::3, 3], B[1::3, 3] = -y0, x0; B[1::3, 4], B[2::3, 4] = -z0, y0; B[0::3, 5], B[2::3, 5] = z0, -x0
    ml = pyamg.smoothed_aggregation_solver(KK, B, strength=('symmetric', dict(theta=.08)), smooth=None, max_coarse=400, coarse_solver='splu'); act = np.repeat(~gone, 3); cx, cy, cz = ax[0][I], ax[1][J_], ax[2][K_]; rr = np.hypot(cx-PX, cz-PZ); d = (n[:, :, None]*3+np.arange(3)).reshape(-1, 24); o = {}
    for nm, L_ in (('선 접촉 4 mm', 4.), ('고르게 24 mm', 24.)):
        k = (rr < 7+1.2*h) & (cz > PZ) & (cy < 181+L_); c = (cz[k]-PZ)/rr[k]; w = c/(c*c).sum()*350.; f = np.zeros(3*N)
        for m in range(8): np.add.at(f, 3*n[k, m], w*(cx[k]-PX)/rr[k]/8); np.add.at(f, 3*n[k, m]+2, w*(cz[k]-PZ)/rr[k]/8)
        res = []; u = np.zeros(3*N); u[act] = ml.solve(f[act], tol=1e-5, maxiter=900, accel='cg', residuals=res); s = u[d]@DA.T*E1; M = np.zeros((len(s), 3, 3)); M[:, 0, 0], M[:, 1, 1], M[:, 2, 2] = s[:, :3].T; M[:, 0, 1] = M[:, 1, 0] = s[:, 3]; M[:, 1, 2] = M[:, 2, 1] = s[:, 4]; M[:, 0, 2] = M[:, 2, 0] = s[:, 5]; e = np.linalg.eigvalsh(M); v = np.abs(e).max(1)
        o[nm] = {f'{a:g}': [round(float(e[:, 2][(abs(rr-7-a) < max(.13, h/2))].max()), 1), round(float(-e[:, 0][(abs(rr-7-a) < max(.13, h/2))].min()), 1)] for a in (.25, .5, .75, 1., 1.5)}; o[nm]['its'] = len(res); o[nm]['sink'] = round(float((f@u)/350), 3); print(h, len(n), nm, '거리: [당김, 눌림] MPa', o[nm], flush=True)
    return o
if __name__ == '__main__':
    o = {str(h): run(h) for h in (.5, .4, .32)}; (HERE/'out/pin_mesh.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), N=350, rows=o), ensure_ascii=False, indent=1), encoding='utf8')
