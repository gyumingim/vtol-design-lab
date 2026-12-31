"""뒤 안장이 미는 자리의 배 껍질 (B2, 부풀린 자리 포함) 과 L 발 바닥의 휨. 자리마다 껍질 두께를 재서 만든 벽돌 요소 (껍질 4 겹 + 풀 0.15 + 발 3).
  python leg_twist/shell_pad.py 칸mm case.json
keel (없음 | real | fill): 옆판 밑 풀 두께를 CAD 틈에서 재고 발과 같은 기울기를 줌. 없음 = 첫 모델 (어디나 0.15, 기울기 없음)
case: P N, cx, cy (미는 가운데), foot [[x, y, uz] ...] (발 바닥이 옆판에 견주어 움직인 mm, rear9.py 의 move 에서), pad [u0,u1,y0,y1]
잡음: 껍질의 잘린 가장자리와 x 303 앞의 옆판 밑변은 옆판과 같이 움직임. 발 윗면 (y 28.3~35.3) 은 판에 잡힘. 안장과 껍질 사이 마찰 없음. 두께는 CAD 보다 0.10 얇게 (잰 인쇄 두께)"""
import sys, json, time; sys.path.insert(0, '.')
from skin_fe import Slab; from body_lib import *; import legparts as LG, scipy.sparse as sp; from pypardiso import PyPardisoSolver; from scipy.ndimage import uniform_filter as uf
h = float(sys.argv[1]); C = json.load(open(sys.argv[2])); t0 = time.time(); NL = 4
xs = np.arange(284, 358.01, h); ys = np.arange(14, 58.01, h); nx, ny = len(xs), len(ys); ry = Slab(load('B2')); zb = np.full((nx, ny), np.nan); zt = zb.copy()
for i, x in enumerate(xs):
    for j, y in enumerate(ys):
        q = [k for k in ry.walls((float(x)+.003, float(y)+.004, 40.), (0., 0., 1.)) if k[1]-k[0] > .3]
        if q and F(np.array([[x, y, 40+q[0][0]]]))[0] > -.8: zb[i, j], zt[i, j] = 40+q[0][0]+.10, 40+min(q[0][1], q[0][0]+4.)
n_, t_ = LG.tilt(328.); zf = LG.FEET[328.]['z']+(xs-328.)*t_[2]/t_[0]; cx, cy = (xs[1:]+xs[:-1])/2, (ys[1:]+ys[:-1])/2; X, Y = np.meshgrid(cx, cy, indexing='ij'); hole = np.hypot(X-328.+.1, Y-31.5)
bad = np.isnan(zb); r_ = np.hypot(xs[:, None]-327.9, ys[None]-31.5) < 3.2; bad |= r_      # 볼트 구멍: 옆 값으로 메운 뒤 칸을 뺌
from scipy.interpolate import NearestNDInterpolator as NN; g = np.argwhere(~bad); 
for a in (zb, zt): a[bad] = NN(g, a[~bad])(np.argwhere(bad))
foot = (X > 304) & (X < 340) & (Y > 28.3) & (Y < 38.4)
fn = np.zeros((nx, ny), bool)
for a in (0, 1):
    for b in (0, 1): fn[a:nx-1+a, b:ny-1+b] |= foot
zt = np.where(fn, zf[:, None]-.15, zt); ok_ = zt-zb; print('얇은 곳', [(round(float(xs[a]), 1), round(float(ys[b]), 1), round(float(ok_[a, b]), 2)) for a, b in np.argwhere(ok_ < .7)][:8]); print('껍질 두께 (0.10 뺀 값): 발 밑', np.percentile((zt-zb)[fn], [0, 5, 50, 100]).round(2), '둘레', np.percentile((zt-zb)[~fn], [0, 5, 50]).round(2), f'{time.time()-t0:.0f}s', flush=True)
ZL = [zb+(zt-zb)*k/NL for k in range(NL+1)]+[zf[:, None]+0*zb, zf[:, None]+1.5+0*zb, zf[:, None]+3.+0*zb]; Zn = np.stack(ZL, 2); nz = Zn.shape[2]; P = np.stack([np.broadcast_to(xs[:, None, None], Zn.shape), np.broadcast_to(ys[None, :, None], Zn.shape), Zn], 3).reshape(-1, 3); nid = lambda i, j, k: (i*ny+j)*nz+k
el = []; mt = []
for k in range(nz-1):
    ok = (hole > 2.25) if k < NL else foot & (hole > (2.25 if k == NL else 1.65)); q = np.argwhere(ok); el.append(np.c_[q, np.full(len(q), k)]); mt.append(np.full(len(q), 0 if k < NL else 1 if k == NL else 2)); q = np.argwhere((k >= NL) & (C.get('keel') == 'fill') & (X > 303.05) & (X < 304) & (Y > 28.3) & (Y < 38.4) & (np.maximum.reduce([(zt-zf[:, None])[i:nx-1+i, j:ny-1+j] for i in (0, 1) for j in (0, 1)]) < -.05)).reshape(-1, 2); el.append(np.c_[q, np.full(len(q), k)]); mt.append(np.full(len(q), 1))      # fill: 발 앞 1 mm 틈도 풀로 참
el = np.concatenate(el); mt = np.concatenate(mt); E = np.array([2700., 3000., 69000.])[mt]; cn = np.array([[a, b, c] for a in (0, 1) for b in (0, 1) for c in (0, 1)]); en = np.stack([nid(el[:, 0]+a, el[:, 1]+b, el[:, 2]+c) for a, b, c in cn], 1); ed = (3*en[:, :, None]+np.arange(3)).reshape(len(en), 24); sg = 2*cn-1; nu = .35; mu = 1/(2*(1+nu)); D = np.zeros((6, 6)); D[:3, :3] = nu/((1+nu)*(1-2*nu)); D[range(3), range(3)] += 2*mu; D[range(3, 6), range(3, 6)] = mu
def BJ(p):
    q = 1+sg*p; dN = np.stack([sg[:, 0]*q[:, 1]*q[:, 2], sg[:, 1]*q[:, 0]*q[:, 2], sg[:, 2]*q[:, 0]*q[:, 1]], 1)/8; J = np.einsum('ai,eaj->eij', dN, P[en]); G = np.einsum('eij,aj->eai', np.linalg.inv(J), dN); B = np.zeros((len(en), 6, 24)); a = 3*np.arange(8)
    for r, c, d in ((0, 0, 0), (1, 1, 1), (2, 2, 2), (3, 0, 1), (3, 1, 0), (4, 1, 2), (4, 2, 1), (5, 0, 2), (5, 2, 0)): B[:, r, a+c] = G[:, :, d]
    return B, np.linalg.det(J)
Ke = np.zeros((len(en), 24, 24)); v_ = np.array([-1, 1])/np.sqrt(3)
for a in v_:
    for b in v_:
        for c in v_: B, dJ = BJ(np.array([a, b, c])); assert dJ.min() > 0; Ke += np.einsum('eji,jk,ekl,e->eil', B, D, B, dJ*E, optimize=True)
N = len(P)*3; K = sp.csr_matrix((Ke.ravel(), (np.repeat(ed, 24, 1).ravel(), np.tile(ed, (1, 24)).ravel())), (N, N)); on = np.zeros(len(P), bool); on[en] = 1; F_ = np.zeros(N); u0, u1, y0, y1 = C['pad']; pd = (X > 328+u0) & (X < 328+u1) & (Y > y0) & (Y < y1) & (hole > 2.25); a_, x_, y_ = np.ones(pd.sum()), X[pd]-C['cx'], Y[pd]-C['cy']; w = np.zeros(pd.sum()); act = np.ones(len(w), bool)
for _ in range(40):      # 고르게 기운 압력, 음수는 0, 가운데가 cx, cy
    A = np.c_[a_, x_, y_]*act[:, None]; k = np.linalg.lstsq(np.c_[a_, x_, y_].T@A, np.array([1., 0, 0]), rcond=None)[0]; w = (np.c_[a_, x_, y_]@k)*act; n2 = np.c_[a_, x_, y_]@k > 0
    if (n2 == act).all(): break
    act = n2
q = np.argwhere(pd); w = np.maximum(w, 0)*C['P']; print('누르는 압력 MPa 가장 큰', round(float(w.max()/h**2), 1), '가운데', round(float((w*X[pd]).sum()/w.sum()), 1), round(float((w*Y[pd]).sum()/w.sum()), 1), '합', round(float(w.sum())))
for a in (0, 1):
    for b in (0, 1): np.add.at(F_, 3*nid(q[:, 0]+a, q[:, 1]+b, 0)+2, w/4)
ix, iy, iz = np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz), indexing='ij'); ix, iy, iz = ix.ravel(), iy.ravel(), iz.ravel(); U = np.zeros(N); fx = np.zeros(N, bool); sh = iz <= NL; edge = on & sh & ((ix == 0) | (ix == nx-1) | (iy == 0) | (iy == ny-1)); keel_ = on & (iz == NL) & (xs[ix] < 303) & (ys[iy] > 28.2) & (ys[iy] < 35.3); top = on & (iz == nz-1) & (ys[iy] < 35.31) & (xs[ix] > 303.99-h/2)
def keelgap(x, y, z):
    """옆판·덧판 아랫변과 껍질 사이 틈 (풀 두께). KEEL 없음 = 어디나 0.15 (옛 가정, 너무 뻣뻣함), real = CAD 틈이 1 mm 를 넘는 곳은 안 붙음, fill = 넘는 곳도 에폭시로 채움"""
    if not C.get('keel'): return .15
    import keel; S_ = keel.shapes(); g = np.arange(280, 306, .5); o = np.zeros(len(x)); T_ = {}
    for n in ('덧판_안_2.0', '옆판_2.0', '덧판_뒤밖_2.5'): T_[n] = [(lambda q: q.bounds()[1] if q.area() > 0 else np.nan)(S_[n][0]^CrossSection.square((.1, 300)).translate((v-.05, 0))) for v in g]
    for n, a, b in (('덧판_안_2.0', 0, 30.35), ('옆판_2.0', 30.35, 32.65), ('덧판_뒤밖_2.5', 32.65, 99)): m = (y >= a) & (y < b); o[m] = np.interp(x[m], g, T_[n])-z[m]
    o = np.maximum(o, .15); print('판 밑 틈 mm (y 31.5)', [(float(a), round(float(v), 2)) for a, v in sorted({round(float(p), 1): q for p, q, r in zip(x, o, y) if abs(r-31.5) < h/2+.01}.items())][::3]); return np.where(o > 1., 1e9, o) if C['keel'] == 'real' else o
M = np.array(C['foot'], float); pl = np.linalg.lstsq(np.c_[np.ones(len(M)), M[:, :2]], M[:, 2], rcond=None)[0]
for d in range(3): fx[3*np.flatnonzero(edge | top)+d] = 1
k = np.flatnonzero(keel_ & ~edge); uz = np.interp(xs[ix[k]], *zip(*C.get('plate', [[0, 0], [1, 0]]))); kz = 3000/keelgap(xs[ix[k]], ys[iy[k]], zt[ix[k], iy[k]])*h*h; dg = np.zeros(N); dg[3*k] = dg[3*k+1] = kz/2.7; dg[3*k+2] = kz; uz = uz+(pl[2]*(ys[iy[k]]-31.75) if C.get('keel') else 0.); K = (K+sp.diags(dg)).tocsr(); F_[3*k+2] += kz*uz      # 옆판 밑변: 풀 0.15 (탄성) 로 붙고 판이 휜 만큼 움직임
k = np.flatnonzero(top); U[3*k+2] = pl[0]+pl[1]*xs[ix[k]]+pl[2]*ys[iy[k]]; fr = np.flatnonzero(np.repeat(on, 3) & ~fx); A = sp.triu(K[fr][:, fr]).tocsr(); A.sort_indices(); so = PyPardisoSolver(mtype=2, size_limit_storage=0); U[fr] = np.ravel(so.solve(A, (F_-K@U)[fr])); print('요소', len(en), f'{time.time()-t0:.0f}s')
B, _ = BJ(np.zeros(3)); S = np.einsum('ij,ejk,ek->ei', D, B, U[ed])*E[:, None]; sh_ = np.full((nx-1, ny-1, nz-1, 6), 0.); sh_[tuple(el.T)] = S; have = np.zeros((nx-1, ny-1)); have[hole > 2.25] = 1; nw = max(1, int(round(2/h)))
av = lambda v: uf(v*have[..., None], (nw, nw, 1))/np.maximum(uf(have, nw), 1e-9)[..., None]*have[..., None]
def pr(s): m = s[..., [0, 3, 5, 3, 1, 4, 5, 4, 2]].reshape(*s.shape[:-1], 3, 3); return np.linalg.eigvalsh(m)[..., 2]
lim = (X > 288) & (X < 354) & (Y > 18) & (Y < 54)
for nm, s in (('밖', 1.5*sh_[:, :, 0]-.5*sh_[:, :, 1]), ('안', 1.5*sh_[:, :, NL-1]-.5*sh_[:, :, NL-2]), ('가운데', (sh_[:, :, 1]+sh_[:, :, 2])/2)):
    for wh, m in (('발 밑', foot), ('발 둘레', lim & ~foot)):
        z = av(s); o = []
        for lab, v, L in (('당김', pr(z), 20.), ('층 사이', z[..., 0], 11.4), ('층 미끄럼', np.hypot(z[..., 3], z[..., 5]), 11.4), ('칸 당김', pr(s), 20.), ('칸 층', s[..., 0], 11.4)): r = np.where(m, v, -9); i = np.unravel_index(r.argmax(), r.shape); o.append((lab, round(float(r[i]), 2), 'MPa SF', round(L/max(float(r[i]), .01), 2), (round(float(X[i]), 1), round(float(Y[i]), 1))))
        print(nm, wh, o)
g_ = sh_[:, :, NL]; z = uf(g_*foot[..., None], (max(1, int(round(5/h))),)*2+(1,)); print('발-껍질 풀 5x5 평균: 당김', round(float(np.where(foot, z[..., 2], -9).max()), 2), '전단', round(float(np.where(foot, np.hypot(z[..., 4], z[..., 5]), 0).max()), 2)); vf = sh_[:, :, NL+1:]; s = vf; vm = np.sqrt(.5*((s[..., 0]-s[..., 1])**2+(s[..., 1]-s[..., 2])**2+(s[..., 2]-s[..., 0])**2)+3*(s[..., 3:]**2).sum(-1)); print('발 vM', round(float(vm.max()), 1), 'MPa', '껍질 움직임 mm', round(float(np.abs(U.reshape(-1, 3)[on & sh][:, 2]).max()), 3))
