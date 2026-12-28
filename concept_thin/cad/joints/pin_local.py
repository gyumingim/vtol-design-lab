"""C45 가로 핀 구멍 둘레만 둥근 그물로 다시 풂 (네모 칸 격자는 둥근 구멍에 계단이 생겨 격자마다 값이 다름) -> out/pin_local_<이름>.json
python pin_local.py 이름 V=N M=Nmm [gap=.1] [n=1] [E=70000] [flare=empty|fill|none] [d=10]
핀 (속 찬 봉) 은 관 벽 안쪽 y 8 에서 힘 V 와 휨을 받음 (전체 풀이가 y 13.5 에서 준 V, M). 살은 y = 관 겉면 ~ 28.4, 반지름 5.1~20, 바깥은 고정. 풀 없음, 누름만, 마찰 0.
힘 방향 (z) 에 대칭이라 반만. gap 은 한쪽 틈. flare: 관 쪽 입구 나팔꼴 (0.6 x 4) 이 빈 채 (empty), 갈라진 풀이 남음 (fill), 없음"""
import os, sys, json, time; [os.environ.setdefault(a, '1') for a in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS')]
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl, pathlib; from scipy.spatial import cKDTree
H = pathlib.Path(__file__).resolve().parent; kv = dict(a.split('=') for a in sys.argv[2:]); f_ = lambda k, d: float(kv.get(k, d))
V, M, gap, n, Ep, d = f_('V', 480), f_('M', 1500), f_('gap', .1), f_('n', 1), f_('E', 70000), f_('d', 10); fl = kv.get('flare', 'empty'); R = d/2; Y1 = 28.4; RO = 20.
nt = int(32*n); th = np.linspace(0, np.pi, nt+1)      # 0 = 힘 방향
ny = int(26*n); eta = np.linspace(0, 1, ny+1)**1.35; na = max(3, int(4*n)); m = int(16*n); rr = R+(RO-R)*(np.exp(3.2*np.linspace(0, 1, m+1))-1)/(np.exp(3.2)-1)
CL = f_('clip', 9)      # 관 겉면을 이 높이까지 따라감 (더 위는 평평)
ys = lambda r, t: np.sqrt(14.15**2-np.clip(r*np.cos(t), -CL, CL)**2)
def hexes(a, b, c, off=0): I, J, K = np.meshgrid(np.arange(a-1), np.arange(b-1), np.arange(c-1), indexing='ij'); g = lambda i, j, k: (((I+i)*b+J+j)*c+K+k).ravel()+off; return np.stack([g(0, 0, 0), g(1, 0, 0), g(1, 1, 0), g(0, 1, 0), g(0, 0, 1), g(1, 0, 1), g(1, 1, 1), g(0, 1, 1)], 1)
# 살: (r, th, y)
A, B, C = np.meshgrid(rr, th, eta, indexing='ij'); y0 = ys(A, B); XP = np.stack([A*np.sin(B), y0+(Y1-y0)*C, A*np.cos(B)], -1).reshape(-1, 3); HP = hexes(*A.shape)
# 핀: 반원을 (반지름, 각) 으로, 가운데는 작은 반지름 0.12 R 로 비움 (휨에 거의 안 듦)
rp = R*np.linspace(.12, 1, max(5, int(6*n))); yy = np.r_[np.linspace(-1, 0, na+1)[:-1], eta]; A, B, C = np.meshgrid(rp, th, yy, indexing='ij'); y0 = ys(R+0*A, B); XQ = np.stack([A*np.sin(B), np.where(C < 0, y0+(y0-8)*C, y0+(Y1-y0)*C), A*np.cos(B)], -1).reshape(-1, 3); HQ = hexes(*A.shape, off=len(XP)); X = np.r_[XP, XQ]; N1 = len(XP); N = len(X)
g = 1/np.sqrt(3); S8 = np.array([[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1], [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1]], float)
def Dm(E, nu): D = np.zeros((6, 6)); l = E*nu/(1+nu)/(1-2*nu); D[:3, :3] = l; D[range(3), range(3)] += E/(1+nu); D[range(3, 6), range(3, 6)] = E/2/(1+nu); return D
def Bq(xe, p):
    dN = S8/8*np.stack([(1+p[1]*S8[:, 1])*(1+p[2]*S8[:, 2]), (1+p[0]*S8[:, 0])*(1+p[2]*S8[:, 2]), (1+p[0]*S8[:, 0])*(1+p[1]*S8[:, 1])], 1); J = np.einsum('ai,kaj->kij', dN, xe); det = np.linalg.det(J); dn = np.einsum('kij,aj->kai', np.linalg.inv(J), dN); B = np.zeros((len(xe), 6, 24)); i = np.arange(8)*3
    for c in range(3): B[:, c, i+c] = dn[:, :, c]
    B[:, 3, i], B[:, 3, i+1] = dn[:, :, 1], dn[:, :, 0]; B[:, 4, i+1], B[:, 4, i+2] = dn[:, :, 2], dn[:, :, 1]; B[:, 5, i], B[:, 5, i+2] = dn[:, :, 2], dn[:, :, 0]; return B, det
def stiff(T, D):
    out = []
    for a in range(0, len(T), 8000):
        xe = X[T[a:a+8000]]; k = 0
        for p in [(x, y, z) for x in (-g, g) for y in (-g, g) for z in (-g, g)]: B, w = Bq(xe, p); assert (w > 0).all() or (w < 0).all(), w.min(); k = k+np.einsum('kai,ab,kbj,k->kij', B, D, B, abs(w), optimize=True)
        q = (T[a:a+8000][:, :, None]*3+np.arange(3)).reshape(-1, 24); out.append(sp.coo_matrix((k.ravel(), (np.repeat(q, 24, 1).ravel(), np.tile(q, (1, 24)).ravel())), (3*N, 3*N)).tocsr())
    return sum(out[1:], out[0])
D1 = Dm(2700., .35); K0 = stiff(HP, D1)+stiff(HQ, Dm(Ep, .33)); f = np.zeros(3*N); fix = np.zeros(3*N, bool); on = lambda c: np.nonzero(c)[0]
fix[3*on(abs(X[:, 0]) < 1e-9)] = True; o = on((np.hypot(XP[:, 0], XP[:, 2]) > RO-1e-6)); [fix.__setitem__(3*o+c, True) for c in range(3)]
# 핀 안쪽 끝 (y 8): 전단 + 휨 (y 13.5 에서 M, 살이 미는 힘의 가운데 = 13.5 + M/V)
e = on((np.arange(N) >= N1) & (abs(X[:, 1]-8) < 1e-9)); w = np.hypot(X[e, 0], X[e, 2])*np.where(abs(X[e, 0]) < 1e-9, .5, 1); f[3*e+2] = V/2*w/w.sum(); Mz = -(M+V*5.5)/2; z = X[e, 2]; f[3*e+1] += Mz*z*w/(z*z*w).sum()
# 닿음: 같은 (각, y) 점끼리
nr0 = (nt+1)*(ny+1); ip = np.arange(nr0); jj, kk = ip//(ny+1), ip % (ny+1); iq = N1+(((len(rp)-1)*(nt+1)+jj)*len(yy)+kk+na); assert np.allclose(X[ip][:, 1], X[iq][:, 1]); t_ = th[jj]; nm = np.c_[np.sin(t_), 0*t_, np.cos(t_)]; yb = X[ip, 1]; FL = .6*np.clip(1-(yb-13)/4, 0, 1)
dy = np.gradient(X[:nr0, 1].reshape(nt+1, ny+1), axis=1).ravel(); dy[kk == 0] /= 2; dy[kk == ny] /= 2; dy = dy*(yb > f_('b0', 0)); at = R*np.pi/nt*np.where((jj == 0) | (jj == nt), .5, 1)*dy; kn = 2000/.15*(.15/(.15+FL) if fl == 'fill' else 1); G = gap+(FL if fl == 'empty' else 0)
cl = np.cos(t_) > .5; u = np.zeros(3*N); fr = on(~fix); nn = np.einsum('ki,kj->kij', nm, nm)
for it in range(60):
    k = (at*kn*cl)[:, None, None]*nn; ia, ib = ip[:, None]*3+np.arange(3), iq[:, None]*3+np.arange(3); q = lambda a, b, s: sp.coo_matrix(((s*k).ravel(), (np.repeat(a, 3, 1).ravel(), np.tile(b, (1, 3)).ravel())), (3*N, 3*N)).tocsr(); K = K0+q(ia, ia, 1)+q(ib, ib, 1)+q(ia, ib, -1)+q(ib, ia, -1)+sp.eye(3*N)*1e-2
    ff = f.copy(); h_ = (at*kn*cl*G)[:, None]*nm; np.add.at(ff, ib.ravel(), h_.ravel()); np.add.at(ff, ia.ravel(), -h_.ravel()); A = K[fr][:, fr]; x, info = sl.cg(A, ff[fr], x0=u[fr], rtol=1e-6, maxiter=40000, M=sp.diags(1/A.diagonal())); u[fr] = x; U = u.reshape(-1, 3); s = ((U[iq]-U[ip])*nm).sum(1)-G; c2 = s > 0; ch = int((c2 != cl).sum()); cl = c2
    if ch <= 1: break
pr = np.maximum(s, 0)*kn; F = 2*((pr*at)[:, None]*nm).sum(0); yc = float((pr*at*nm[:, 2]*yb).sum()/(pr*at*nm[:, 2]).sum())
xe = X[HP]; B, det = Bq(xe, (0, 0, 0)); sg = np.einsum('ab,kbi,ki->ka', D1, B, u[(HP[:, :, None]*3+np.arange(3)).reshape(-1, 24)], optimize=True); T = np.zeros((len(sg), 3, 3)); T[:, 0, 0], T[:, 1, 1], T[:, 2, 2] = sg[:, :3].T; T[:, 0, 1] = T[:, 1, 0] = sg[:, 3]; T[:, 1, 2] = T[:, 2, 1] = sg[:, 4]; T[:, 0, 2] = T[:, 2, 0] = sg[:, 5]; c = xe.mean(1); vol = abs(det)*8; ew = np.linalg.eigvalsh(T); mx = abs(ew).max(1)
c2, T2, v2 = np.r_[c, c*[-1, 1, 1]], np.r_[T, T*np.array([[1, -1, -1], [-1, 1, 1], [-1, 1, 1]])], np.r_[vol, vol]; tr = cKDTree(c2); b = [(0, 0), (0, 0)]
for j in np.argsort(-mx)[:1500:2]: q = tr.query_ball_point(c[j], 1.); a = np.linalg.eigvalsh((T2[q]*v2[q][:, None, None]).sum(0)/v2[q].sum()); b[0] = max(b[0], (float(-a[0]), int(j))); b[1] = max(b[1], (float(a[2]), int(j)))
r = dict(made=time.strftime('%Y-%m-%dT%H:%M'), args=sys.argv[1:], dof=3*N, it=it, changed=ch, F_check=round(float(F[2]), 1), y_center=round(yc, 2), p_max=round(float(pr.max()), 1), cell_MPa=round(float(mx.max()), 1), cell_at=c[int(np.argmax(mx))].round(1).tolist(), push2=round(b[0][0], 1), push2_at=c[b[0][1]].round(1).tolist(), pull2=round(b[1][0], 1), pull2_at=c[b[1][1]].round(1).tolist(), sf_avg=round(20/max(b[0][0], b[1][0]), 2), sf_cell=round(20/float(mx.max()), 2), pin_move=round(float(U[e, 2].mean()), 3))
print('::', json.dumps(r, ensure_ascii=False), flush=True); (H/f'out/pin_local_{sys.argv[1]}.json').write_text(json.dumps(r, ensure_ascii=False, indent=1), encoding='utf8')
