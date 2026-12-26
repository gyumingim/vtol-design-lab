"""먼 핀 받침 (C2) 의 입체 단위 해. python pin_seat_3d.py -> out/pin_unit_u.npz (핀이 위로 누름), out/pin_unit_d.npz (아래로). 핀과 잇는 것은 pin_beam.py
벽돌 요소 (핀 둘레 0.5 x 0.5, 나머지 폭 4 x 0.5, 핀 방향 1 mm): 날개 겉껍질 1.0 (y 155~243, 온 시위), 덩어리와 앞 경사, 세움판, 스파·에일러론 선 구멍과 둘레 벽. 자이로이드는 안 셈. y 155 이음 면에서 잡음. 스파에 기대는 도움은 안 셈.
구멍을 3 mm 띠로 나눠 띠마다 1 N 을 누르는 반쪽에 cos 꼴로 주고, 띠 사이의 처짐 (C) 과 둘레 응력 (SG) 을 저장. cal = 구멍 둘레 최댓값의 평면 풀이 0.125 와 0.5 mm 의 비율."""
import sys, time; sys.path.insert(0, 'C:/Users/a3162/vtol_cad/joints_pylib'); from jwing import *; from pin_ring_fe import sec, fe; from shapely.geometry import box as sb; import shapely, datetime
E1, E2, nu, h, hy = 2700., 53700., .36, .5, 1.; PX, PZ = 286., 72.; YB = float(np.mean(json.load(open(HERE.parent/'body/params.json', encoding='utf8'))['pin']['y'])); T = json.load(open(HERE.parents[1]/'layout.json', encoding='utf8'))['loads']['joint_loads']['3.6']['T']; F = T*1e3/79; AIL = np.array(C['wing']['ail'], float); W = C['wing']; HX = 4.; BW = 3.
def ke(hx):
    g = 1/np.sqrt(3); N = np.array([[a, b, c] for a in (-1, 1) for b in (-1, 1) for c in (-1, 1)], float); l, G = nu/(1+nu)/(1-2*nu), 1/(2*(1+nu)); D = np.zeros((6, 6)); D[:3, :3] = l; D[range(3), range(3)] += 2*G; D[range(3, 6), range(3, 6)] = G
    def B(p):
        d = N/4*np.stack([(1+p[1]*N[:, 1])*(1+p[2]*N[:, 2])/hx, (1+p[0]*N[:, 0])*(1+p[2]*N[:, 2])/hy, (1+p[0]*N[:, 0])*(1+p[1]*N[:, 1])/h], 1); M = np.zeros((6, 24)); i = np.arange(8)*3
        M[0, i], M[1, i+1], M[2, i+2] = d.T; M[3, i], M[3, i+1] = d[:, 1], d[:, 0]; M[4, i+1], M[4, i+2] = d[:, 2], d[:, 1]; M[5, i], M[5, i+2] = d[:, 2], d[:, 0]; return M
    return sum(B((a, b, c)).T@D@B((a, b, c)) for a in (-g, g) for b in (-g, g) for c in (-g, g))*hx*h*hy/8, D@B((0, 0, 0))
def coup(X, y, Z):      # 시편 (make_coupon.py C2) 의 단면: 진짜 날개 단면에서 덩어리 폭 + 껍질, 양옆 이음 살, 발
    Q = C['coupon']; P = sec(y); K = shapely.contains_xy(P, X, Z); s = K & ~shapely.contains_xy(P.buffer(-1.), X, Z) & (X > Q['foot'][0]) & (X < Q['foot'][3]); b = W['far_box']; ry, rw = W['far_ramp']; hw = (b[1]-b[0])/2 if y > b[2] else rw/2+((b[1]-b[0])/2-rw/2)*max(y-ry, 0)/(b[2]-ry)
    s |= K & (((abs(X-PX) < hw) & (y > ry)) | ((np.hypot(X-PX, Z-PZ) < 8.5) & (y < b[2])))
    if Q['web'][0] < y < Q['web'][1]: s |= K & (X > Q['foot'][0]) & (X < Q['foot'][3])
    f = ((X > Q['foot'][0]) & (X < Q['foot'][1])) | ((X > Q['foot'][2]) & (X < Q['foot'][3])); return (s | (f & (abs(Z-PZ) < Q['h']) & (Q['foot_y'][0] < y < Q['foot_y'][1]))) & (y > Q['y'][0]) & (y < Q['y'][1])
def unit(b, bx, web, sgn, cp=False):
    ex = np.r_[np.arange(100, 268, HX), np.arange(268, 304, h), np.arange(304, 345, HX)] if not cp else np.r_[np.arange(252, 268, HX), np.arange(268, 304, h), np.arange(304, 321, HX)]; wx = np.diff(ex); ax = [ex[:-1]+wx/2, np.arange(155, 243, hy)+hy/2, np.arange(50, 98, h)+h/2]; X, Z = np.meshgrid(ax[0], ax[2], indexing='ij'); r = np.hypot(X-PX, Z-PZ); rs = np.hypot(X-207, Z-73.5); V = np.zeros([len(a) for a in ax], bool)
    for j, y in enumerate(ax[1]):
        if cp: V[:, j] = coup(X, y, Z) & (r > (7. if y < b[1] else 7.5)); continue
        P = sec(y); K = shapely.contains_xy(P, X, Z); s = K & ~shapely.contains_xy(P.buffer(-1.), X, Z); ra = np.hypot(X-np.interp(y, AIL[5:, 1], AIL[5:, 0]), Z-np.interp(y, AIL[5:, 1], AIL[5:, 2])); s |= K & ((rs < 11.2) | (ra < 5) | ((r < 8.5) & (y < b[1])))
        if b[0] < y < b[1]: s |= K & (X > bx[0]) & (X < bx[1])
        ry, rw = W['far_ramp']; hw = rw/2+((bx[1]-bx[0])/2-rw/2)*(y-ry)/(b[0]-ry)
        if ry < y <= b[0]: s |= K & (abs(X-PX) < hw)
        if web[0] < y < web[1]: s |= K & (X > 194) & (X < 299)
        V[:, j] = s & (r > (7. if y < b[1] else 0)) & (rs > 10.2) & (ra > 4)
    from scipy.ndimage import label; lb = label(V)[0]; V = lb == np.bincount(lb[lb > 0]).argmax(); I, J_, K_ = np.nonzero(V); w2 = wx[I] > 1; S = [len(a)+1 for a in ax]; n = np.stack([((I+a)*S[1]+J_+b_)*S[2]+K_+c for a in (0, 1) for b_ in (0, 1) for c in (0, 1)], 1); used, n = np.unique(n, return_inverse=True); n = n.reshape(-1, 8); N = len(used); iy = used//S[2] % S[1]
    d = (n[:, :, None]*3+np.arange(3)).reshape(-1, 24); gone = (iy == 0) if not cp else ((np.abs(50+used % S[2]*h-(PZ+sgn*C['coupon']['h'])) < .3)); fr = np.repeat(~gone, 3); (Ka, DA), (Kb, DB) = ke(h), ke(HX); a_, b_ = np.nonzero(~w2)[0], np.nonzero(w2)[0]; dc = np.vstack([d[a_], d[b_]]).ravel(); na = len(a_)
    def A(u): U = u[dc].reshape(-1, 24); return np.bincount(dc, np.concatenate([(U[:na]@Ka).ravel(), (U[na:]@Kb).ravel()])*E1, 3*N)*fr
    import pyamg, scipy.sparse as sp, gc; t = time.time(); id_ = np.where(gone, -1, np.cumsum(~gone)-1); nf = int((~gone).sum()); xyz = np.c_[ex[used//(S[1]*S[2])], 155+iy*hy, 50+used % S[2]*h][~gone]; K_s = None
    for k0 in range(0, len(n), 30000):      # 3x3 덩이로 나눠 더함
        c0 = slice(k0, k0+30000); m = id_[n[c0]]; Kx = np.where(w2[c0][:, None, None], Kb, Ka)*E1; bl = Kx.reshape(-1, 8, 3, 8, 3).transpose(0, 1, 3, 2, 4); i_, j_ = np.repeat(m[:, :, None], 8, 2), np.repeat(m[:, None, :], 8, 1); ok = (i_ >= 0) & (j_ >= 0); i_, j_, bl = i_[ok], j_[ok], bl[ok]; key = i_.astype(np.int64)*nf+j_; uq, iv = np.unique(key, return_inverse=True); dat = np.stack([np.bincount(iv, bl[:, p, q], len(uq)) for p in range(3) for q in range(3)], 1).reshape(-1, 3, 3); ri = uq//nf; q_ = sp.bsr_matrix((dat, uq % nf, np.r_[0, np.cumsum(np.bincount(ri, minlength=nf))]), shape=(3*nf, 3*nf)); K_s = q_ if K_s is None else K_s+q_
    del bl, i_, j_, key, uq, iv, dat, q_, ok, Kx; gc.collect(); x0, y0_, z0 = (xyz-xyz.mean(0)).T; Bn = np.zeros((3*nf, 6)); Bn[0::3, 0] = Bn[1::3, 1] = Bn[2::3, 2] = 1; Bn[0::3, 3], Bn[1::3, 3] = -y0_, x0; Bn[1::3, 4], Bn[2::3, 4] = -z0, y0_; Bn[0::3, 5], Bn[2::3, 5] = z0, -x0; print('  행렬', 3*nf, K_s.nnz, round(time.time()-t), flush=True)
    ml = pyamg.smoothed_aggregation_solver(K_s, Bn, strength=('symmetric', dict(theta=.08)), max_coarse=400, coarse_solver='splu'); print('  AMG', round(ml.operator_complexity(), 2), [q.A.shape[0] for q in ml.levels], round(time.time()-t), 's', flush=True); act_ = np.repeat(~gone, 3)
    cx, cy, cz = ax[0][I], ax[1][J_], ax[2][K_]; rr = np.hypot(cx-PX, cz-PZ); Yc = np.arange(b[0]+BW/2, b[1], BW); sel = (rr < 26) | ((cy > web[0]-3) & (cy < web[1]+3)); L_, SG, u = [], [], np.zeros(3*N)
    for y in Yc:
        k = (rr < 7+1.2*h) & ((cz-PZ)*sgn > 0) & (abs(cy-y) < BW/2); c = (cz[k]-PZ)*sgn/rr[k]; q = c/(c*abs(cz[k]-PZ)/rr[k]).sum(); f = np.zeros(3*N)
        for m in range(8): np.add.at(f, 3*n[k, m], q*(cx[k]-PX)/rr[k]/8); np.add.at(f, 3*n[k, m]+2, q*(cz[k]-PZ)/rr[k]/8)
        res = []; t = time.time(); x_ = ml.solve(f[act_], x0=u[act_], tol=1e-5, maxiter=300, accel='cg', residuals=res); it = len(res); u = np.zeros(3*N); u[act_] = x_
        L_.append(f); s = np.where(w2[:, None], u[d]@DB.T, u[d]@DA.T)[sel]*E1; SG.append(s.astype(np.float32)); L_[-1] = (f, u.copy()); print('  띠 y', y, '풀이', it, f'{res[-1]/np.linalg.norm(f):.0e}', round(time.time()-t), 's', flush=True)
    G_ = np.array([[fi@uj for _, uj in L_] for fi, _ in L_]); return Yc, G_, np.stack(SG), np.c_[cx, cy, cz, rr][sel]
if __name__ == '__main__':
    PL = sec(200).intersection(sb(276, 0, 296, 200)); cal = fe(PL, 100., 10., 1, h=.125)[0]/fe(PL, 100., 10., 1, h=.5)[0]; b, bx, web = tuple(W['far_box'][2:]), tuple(W['far_box'][:2]), tuple(W['far_web']); print('F', round(F, 1), 'M0', round(F*(115-YB)), 'cal', round(cal, 2), '덩어리', b, bx, '판', web, flush=True); o = {}; nb = int((b[1]-b[0])/BW)
    cp = 'coupon' in sys.argv
    for s in (1, -1):
        U = unit(b, bx, web, s, cp); np.savez_compressed(HERE/f"out/{'coupon' if cp else 'pin'}_unit_{'u' if s > 0 else 'd'}.npz", Yc=U[0], C=U[1], SG=U[2], P=U[3], cal=cal, box=np.r_[b, bx, web, W['far_ramp']]); print('저장', s, flush=True)
