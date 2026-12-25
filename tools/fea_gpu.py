"""격자 유한요소 (fea_grid) 의 GPU 풀이 (12-25). 환경변수 FEA_GPU=1 이면 fea_grid 가 PARDISO 대신 씀. 전체 행렬을 만들지 않음: 칸마다 60x60 강성 (float64) 을 GPU 에 두고 곱하는 켤레기울기, 하중 경우 여러 개를 한 번에. 반복의 칸 곱·예조건은 float32 (칸 첫 마디의 변위를 먼저 빼서 정확함), 답은 float64 로 더함, 나머지는 float64 로 다시 재어 모자라면 더 고침.
예조건 (float32) = 칸마다 그 자리 전체 강성 60x60 의 역 (겹치는 슈바르츠) + 덩어리마다 강체 움직임 6개로 만든 거친 문제 (역행렬을 통째로). 
FEA_GPU_GB = 이 프로세스가 쓸 그래픽 메모리 상한 (기본 6.2, CUDA 문맥 약 0.5 GB 는 따로), FEA_GPU_TOL = 나머지/힘 기준 (기본 1e-8)."""
import os, time, warnings, numpy as np, scipy.sparse as sp, torch, fea_core as C
warnings.filterwarnings('ignore', message='.*[Ss]parse.*'); VERB = os.environ.get('FEA_GPU_VERB', '0') == '1'
DEV = torch.device('cuda'); F8, F4 = torch.float64, torch.float32; TOL = float(os.environ.get('FEA_GPU_TOL', 1e-8)); GB = float(os.environ.get('FEA_GPU_GB', 6.2)); NCO = int(os.environ.get('FEA_GPU_COARSE', 10000)); INNER = float(os.environ.get('FEA_GPU_INNER', 1e-4))
_tot = torch.cuda.get_device_properties(0).total_memory; _f = torch.cuda.mem_get_info()[0]; torch.cuda.set_per_process_memory_fraction(min(1., GB*2**30/_tot)); torch.set_num_threads(2); torch.set_grad_enabled(False)
_lim = float(os.environ.get('FEA_GPU_MAXUSED', 13)); assert (_tot-_f)/2**30 < _lim, f'다른 프로그램이 그래픽 메모리를 {(_tot-_f)/2**30:.1f} GB 쓰는 중'
T = lambda a, dt=None: torch.as_tensor(np.ascontiguousarray(a), device=DEV, dtype=dt)
def _full(b): iu = np.triu_indices(60); o = np.zeros((len(b), 60, 60)); o[:, iu[0], iu[1]] = b; o[:, iu[1], iu[0]] = b; return o.reshape(-1, 3600)
def elem(g, void=2e-5):      # 칸마다 강성 (nc, 60, 60). 스프링은 따로 (칸 번호, 60x60)
    nc = len(g.ck); K = torch.empty((nc, 3600), dtype=F8, device=DEV); B = T(_full(g.base(C.C0)))
    for a in range(0, nc, 8192): K[a:a+8192] = (T(g.Ee[a:a+8192], F8)+void*g.E)@B
    for m, tb in enumerate(g.tubes):
        c = np.where((g.tb == m+1).any(1))[0]
        if len(c): K[T(c)] += T(g.tb[c] == m+1, F8)@T(_full(g.base(C.cf(tb[0]))))*g.tbs[m]
    si = np.unique(np.concatenate([q[0] for q in g.extra])) if g.extra else np.zeros(0, int); Ks = torch.zeros((len(si), 3600), dtype=F8, device=DEV)
    for i, N, D in g.extra:
        o = np.argsort(i, kind='stable'); i, N, D = T(np.searchsorted(si, i[o])), T(N[o]), T(D[o])
        for a in range(0, len(i), 20000): s = slice(a, a+20000); u, r = torch.unique_consecutive(i[s], return_inverse=True); DN = torch.einsum('mxy,mb->mxby', D[s], N[s]).reshape(-1, 180); K_ = torch.zeros((len(u), 3600), dtype=F8, device=DEV); K_.index_add_(0, r, torch.einsum('ma,mk->mak', N[s], DN).reshape(-1, 3600)); Ks[u] += K_
    return K.view(nc, 60, 60), T(si), Ks.view(-1, 60, 60)
class Solver:
    def __init__(s, g, void=2e-5):
        t0 = time.time(); L = getattr(g, 'mate', None); Gs = [g]+([L] if L is not None else []); torch.cuda.reset_peak_memory_stats(); s.nn = sum(q.nn for q in Gs); con = np.concatenate([q.con+o for q, o in zip(Gs, (0, g.nn))]); X = np.concatenate([q.X for q in Gs]); s.res = None; s.it = 0
        E = [elem(q, void) for q in Gs]; s.K = E[0][0] if L is None else torch.cat([e[0] for e in E]); s.si = torch.cat([e[1]+o for e, o in zip(E, (0, len(g.ck)))]); Ks = torch.cat([e[2] for e in E]); s.ks = Ks.to(F4); del E; s.con = T(con.astype(np.int64)); s.K[s.si] += Ks; s.nc = len(con); s.tie = None
        if L is not None: s.ties(g, L)
        t1 = time.time(); s.smoother(); torch.cuda.synchronize(); t2 = time.time(); s.coarse(X, con, min(q.h for q in Gs), g, L); s.k = s.K.to(F4); s.k[s.si] = (s.K[s.si]-Ks).to(F4); del Ks; torch.cuda.synchronize(); s.t = dict(조립=round(t1-t0, 1), 칸역=round(t2-t1, 1), 거친=round(time.time()-t2, 1)); s.setup_s = time.time()-t0
    def ties(s, g, L):
        import fea_grid as Q; g.tl = []; sh = Q.shp
        for pa, wa, pb, wb, k in g.ties:
            va = np.bincount(g.con[(i := g.locate(pa))[0]].ravel(), (sh(i[1])[0]*wa[:, None]/wa.sum()).ravel(), minlength=g.nn); vb = np.bincount(L.con[(i := L.locate(pb))[0]].ravel(), (sh(i[1])[0]*wb[:, None]/wb.sum()).ravel(), minlength=L.nn); na, nb = np.where(va)[0], np.where(vb)[0]; g.tl.append((na, va[na], nb, vb[nb], np.asarray(k, float)))
        n = np.unique(np.concatenate([np.r_[a, g.nn+b] for a, _, b, _, _ in g.tl])); V = np.zeros((len(g.tl), len(n)))
        for j, (a, va, b, vb, _) in enumerate(g.tl): V[j, np.searchsorted(n, a)] = va; V[j, np.searchsorted(n, g.nn+b)] = -vb
        s.tie = (T(n), T(V), T(np.array([q[4] for q in g.tl])))      # 마디, (나사, 마디), 단단함 (나사, 3)
    def tieadd(s, x, y): n, V, k = s.tie; y.index_add_(0, n, torch.einsum('jn,jam->nam', V, k[..., None]*torch.einsum('jn,nam->jam', V, x[n].to(F8))).to(y.dtype))
    def mul(s, x):      # x (nn, 3, m) float32. 반복용 = 칸 첫 마디에 견준 변위만 곱함 (칸 강성은 평행 이동에 힘이 0 이라, 이렇게 해야 float32 로도 정확). 스프링은 뺀 것 없이 따로
        m = x.shape[2]; y = torch.zeros_like(x); st = max(1, 200000//m)
        for a in range(0, s.nc, st): c = s.con[a:a+st]; u = x[c]; u -= u[:, :1].clone(); f = torch.bmm(s.k[a:a+st], u.view(-1, 60, m)).view(-1, 20, 3, m); f[:, 0] -= f.sum(1); y.index_add_(0, c.reshape(-1), f.view(-1, 3, m))
        if len(s.si): c = s.con[s.si]; y.index_add_(0, c.reshape(-1), torch.bmm(s.ks, x[c].view(-1, 60, m)).view(-1, 3, m))
        if s.tie: s.tieadd(x, y)
        return y
    def mul8(s, x):      # 모두 float64: 나머지 재기
        m = x.shape[2]; y = torch.zeros_like(x); st = max(1, 200000//m)
        for a in range(0, s.nc, st): c = s.con[a:a+st]; y.index_add_(0, c.reshape(-1), torch.bmm(s.K[a:a+st], x[c].reshape(-1, 60, m)).reshape(-1, 3, m))
        if s.tie: s.tieadd(x, y)
        return y
    def smoother(s):      # 칸마다 전체 강성에서 그 60 자유도만 떼어 뒤집음 (고르게 나눈 무게 1/sqrt(겹친 수))
        c = s.con; w = torch.zeros(s.nn, dtype=F8, device=DEV); w.index_add_(0, c.reshape(-1), torch.ones(c.numel(), dtype=F8, device=DEV)); w = w.pow(-.5)
        key = (c[:, :, None]*s.nn+c[:, None, :]).reshape(-1); key, inv = torch.unique(key, return_inverse=True); nk = len(key); del key; D = torch.zeros((nk, 9), dtype=F8, device=DEV); inv = inv.view(s.nc, 400).to(torch.int32)
        for a in range(0, s.nc, 4096): k = s.K[a:a+4096]; D.index_add_(0, inv[a:a+4096].reshape(-1), k.view(-1, 20, 3, 20, 3).permute(0, 1, 3, 2, 4).reshape(-1, 9))
        s.M = torch.empty((s.nc, 60, 60), dtype=F4, device=DEV); e = torch.eye(60, dtype=F8, device=DEV)
        for a in range(0, s.nc, 2048):
            q = D[inv[a:a+2048].reshape(-1)].view(-1, 20, 20, 3, 3).permute(0, 1, 3, 2, 4).reshape(-1, 60, 60); d = q.diagonal(dim1=1, dim2=2).clone().pow(-.5); q = q*d[:, :, None]*d[:, None]; l, info = torch.linalg.cholesky_ex(q+1e-9*e); assert not info.any(), '칸 역행렬'; W = (d*w[c[a:a+2048]].repeat_interleave(3, 1)); s.M[a:a+2048] = (torch.cholesky_inverse(l)*W[:, :, None]*W[:, None]).to(F4)
        del D, inv; torch.cuda.empty_cache()
    def coarse(s, X, con, h, g, L):      # 상자마다 (이어진 조각끼리) 강체 움직임 6개
        part = np.r_[np.zeros(g.nn, int), np.ones(s.nn-g.nn, int)]; lo = X.min(0)-1e-6
        for q in np.arange(3, 60, .5):
            b = np.floor((X-lo)/(q*h)).astype(np.int64); b = (b[:, 0]*4096+b[:, 1])*4096+b[:, 2]+part*(1 << 40)
            if q < 59 and (np.count_nonzero(np.diff(np.unique(b))) + 1)*6 > NCO: continue
            E = []
            for j in range(1, 20):
                for k in (0, j-1): m = b[con[:, j]] == b[con[:, k]]; E.append(np.stack([con[m, j], con[m, k]]))
            for k in range(8):      # 모서리마다 붙은 나머지
                for j in range(20): m = b[con[:, j]] == b[con[:, k]]; E.append(np.stack([con[m, j], con[m, k]]))
            E = np.concatenate(E, 1); na, ag = sp.csgraph.connected_components(sp.coo_matrix((np.ones(E.shape[1], np.int8), (E[0], E[1])), shape=(s.nn, s.nn)), directed=False)
            if na*6 <= NCO: break
        cn = np.bincount(ag, minlength=na); ce = np.stack([np.bincount(ag, X[:, a], minlength=na)/cn for a in range(3)], 1); r = T((X-ce[ag])/(q*h)); s.ag = T(ag.astype(np.int64)); s.na = na; R = torch.zeros((s.nn, 3, 6), dtype=F8, device=DEV)
        for a in range(3): R[:, a, a] = 1
        R[:, 0, 4] = r[:, 2]; R[:, 0, 5] = -r[:, 1]; R[:, 1, 3] = -r[:, 2]; R[:, 1, 5] = r[:, 0]; R[:, 2, 3] = r[:, 1]; R[:, 2, 4] = -r[:, 0]
        G = torch.zeros((na, 6, 6), dtype=F8, device=DEV); G.index_add_(0, s.ag, torch.einsum('nai,naj->nij', R, R)); lam, V = torch.linalg.eigh(G); ok = lam > 1e-6*lam[:, -1:]; V = V*torch.where(ok, lam.clamp_min(1e-300).pow(-.5), 0.)[:, None]; R = torch.einsum('nai,nij->naj', R, V[s.ag]); n = 6*na; A = torch.zeros(n*n, dtype=F8, device=DEV); s6 = torch.arange(6, device=DEV)
        for a in range(0, s.nc, 1024):
            c = s.con[a:a+1024]; Rc = R[c]; k = s.K[a:a+1024].view(-1, 20, 3, 20, 3); B = torch.einsum('eiajb,eiap->eipjb', k, Rc); B = torch.einsum('eipjb,ejbq->eipjq', B, Rc); d = (s.ag[c][:, :, None]*6+s6).reshape(len(c), 120); A.index_add_(0, (d[:, :, None]*n+d[:, None]).reshape(-1), B.reshape(-1))
        A = A.view(n, n)
        if s.tie:
            tn, V_, k_ = s.tie; Wt = torch.zeros((len(k_)*3, n), dtype=F8, device=DEV); d = (s.ag[tn][:, None]*6+s6)
            for a in range(3): w_ = torch.zeros((len(k_), n), dtype=F8, device=DEV); w_.index_add_(1, d.reshape(-1), (V_[:, :, None]*R[tn, a][None]).reshape(len(k_), -1)); Wt[a::3] = w_*k_[:, a:a+1].sqrt()
            A += Wt.T@Wt
        d = A.diagonal(); z = d <= 0; A.diagonal()[z] = 1.; sc = A.diagonal().clone().pow(-.5); A *= sc[:, None]; A *= sc[None]; A.diagonal().add_(1e-10); A, info = torch.linalg.cholesky_ex(A); assert info == 0, ('거친 문제', info); torch.cuda.empty_cache(); A = torch.cholesky_inverse(A); A *= sc[:, None]; A *= sc[None]; A[z] = 0; s.Ai = A.to(F4); del A; R = R.to(F4).reshape(-1); I = torch.arange(3*s.nn, device=DEV).repeat_interleave(6); J = (s.ag[:, None, None]*6+s6).expand(-1, 3, -1).reshape(-1); P = torch.sparse_coo_tensor(torch.stack([I, J]), R, (3*s.nn, n)).coalesce(); s.P = P.to_sparse_csr(); s.Pt = P.t().coalesce().to_sparse_csr(); del P, I, J, R; s.box = q*h; torch.cuda.empty_cache()
    def Q(s, r):      # 거친 문제 (float32). P = 강체 움직임 (3 nn x 6 na, 드문 행렬)
        m = r.shape[2]; return (s.P@(s.Ai@(s.Pt@r.reshape(-1, m)))).view(s.nn, 3, m)
    def S(s, r):
        m = r.shape[2]; y = torch.zeros_like(r); st = max(1, 200000//m)
        for a in range(0, s.nc, st): c = s.con[a:a+st]; y.index_add_(0, c.reshape(-1), torch.bmm(s.M[a:a+st], r[c].reshape(-1, 60, m)).reshape(-1, 3, m))
        return y
    def pre(s, r):      # 매끄럽게 한 뒤 거친 문제로 남은 것 (A-DEF2): z = (I - QK) S r + Q r
        z = s.S(r); return z.add_(s.Q(r-s.mul(z)))
    def __call__(s, F, x0=None, tol=None):
        F = np.asarray(F).reshape(len(F), -1); out = np.empty(F.shape); s.it = 0; s.res = 0.; s.hist = []; tol = tol or TOL; nb = int(os.environ.get('FEA_GPU_BATCH', 30)); t0 = s.t0 = time.time()
        for a in range(0, F.shape[1], nb): out[:, a:a+nb] = s.refine(T(F[:, a:a+nb]).view(s.nn, 3, -1), tol, None if x0 is None else T(x0[:, a:a+nb]).view(s.nn, 3, -1))
        s.solve_s = time.time()-t0; assert s.res < 1e-6, s.res; return out
    def refine(s, b, tol, x):      # float64 나머지 -> float32 켤레기울기로 고침 -> 되풀이 (기준에 들 때까지)
        no = lambda r: r.pow(2).sum((0, 1)).sqrt(); nb = no(b).clamp_min(1e-300); x = torch.zeros_like(b) if x is None else x; r = b-s.mul8(x) if x.any() else b.clone(); H = []
        for k in range(12):
            nr = no(r).clamp_min(1e-300); e = float((nr/nb).max()); H.append((s.it, e)); VERB and print(f'    고침 {k}: 되풀이 {s.it}, 나머지 {e:.1e}, {time.time()-s.t0:.0f}s', flush=True)
            if e < tol or (k > 2 and e > .5*H[-2][1]): break
            s.cg((r/nr).to(F4), max(INNER, .5*tol/e), x, nr); r = b-s.mul8(x)
        s.hist.append(H); s.res = max(s.res, e); return x.reshape(3*s.nn, -1).cpu().numpy()
    def cg(s, r, tol, X, nr):      # 유연한 켤레기울기, |r0| = 1. 벡터는 float32, 답 X 에만 float64 로 더함
        dot = lambda p, q: (p*q).sum((0, 1), dtype=F8); z = s.pre(r); p = z.clone(); rz = dot(r, z)
        for it in range(3000):
            q = s.mul(p); pq = dot(p, q); al = torch.where(pq > 0, rz/pq, 0.); X.addcmul_(p.to(F8), al*nr); r1 = torch.addcmul(r, q, (-al).to(F4).expand_as(q)); s.it += 1; del q
            if it % 5 == 4 and float(dot(r1, r1).max())**.5 < tol: break
            z = s.pre(r1); r -= r1; be = torch.where(rz.abs() > 0, -dot(z, r)/rz, 0.).clamp_min(0.).to(F4); r = r1; rz = dot(r, z); p.mul_(be).add_(z)
    def free(s):
        for k in ('K', 'k', 'M', 'Ai', 'P', 'Pt', 'con', 'ag', 'tie', 'ks', 'si'): s.__dict__.pop(k, None)
        torch.cuda.empty_cache()
# ---- 응력 후처리 (fea_grid.hot, fea_body.joint 가 씀). 작은 칸이 고른 격자라 '반지름 R 안의 점' 을 나무 (cKDTree) 대신 자리 번호로 바로 찾음
def _tab(g):      # 칸 자리 -> 칸 번호 표
    if getattr(g, '_gt', None) is None: t = np.full(int(np.prod(g.D)), -1, np.int64); t[g.ck] = np.arange(len(g.ck)); g._gt = (T(t), T(np.asarray(g.D), torch.int64), T(g.lo), T(g.cx), T(g.sub*g.h/2), T(g.cell.astype(np.int64)))
    return g._gt
def up(S): return S if torch.is_tensor(S) else T(S, F4)
def stress(g, u):
    import fea_grid as Q; B = T(np.einsum('ab,sbi->sai', C.C0, Q._B(Q.shp(g.sub)[1]*2/g.h))*g.E, F4).reshape(-1, 60); U = T(u); o = torch.empty((len(g.ck), len(g.sub), 6), dtype=F4, device=DEV)
    for a in range(0, len(g.ck), 8192): q = U[T(g.con[a:a+8192])]; q = (q-q[:, :1]).to(F4).view(-1, 60); o[a:a+8192] = (q@B.T).view(len(q), -1, 6)      # 첫 마디 변위를 빼도 응력은 같음 (float32 정밀도)
    return o
def ball(g, S, M, P, R):      # M (칸, n^3) 참인 점 가운데 P (k, 3) 에서 R 안의 평균 응력 (k, 6), 점 수
    t, D, lo, cx, sb, cl = _tab(g); d = g.d; n = g.n; r = int(np.ceil(R/d))+1; a = torch.arange(-r, r+1, device=DEV); O = torch.stack(torch.meshgrid(a, a, a, indexing='ij'), -1).view(-1, 3); O = O[(O.to(F8).norm(dim=1)*d) <= R+d]; out, cnt = [], []; P = T(P) if not torch.is_tensor(P) else P
    for i in range(0, len(P), max(1, 4000000//len(O))):
        p = P[i:i+max(1, 4000000//len(O))]; b = torch.floor((p-lo)/d).to(torch.int64)[:, None]+O[None]; ok = ((b >= 0) & (b < D*n)).all(-1); b = torch.where(ok[..., None], b, 0); c = b//n; s = b-c*n; c = t[(c[..., 0]*D[1]+c[..., 1])*D[2]+c[..., 2]]; s = (s[..., 0]*n+s[..., 1])*n+s[..., 2]; ok &= c >= 0; c = c.clamp_min(0); ok &= M[c, s]; q = cx[c]+sb[s]; ok &= (q-p[:, None]).pow(2).sum(-1) <= R*R; k = ok.sum(1); out.append((S[c, s]*ok[..., None]).sum(1, dtype=F8)/k.clamp_min(1)[:, None]); cnt.append(k)
    return torch.cat(out).to(F4), torch.cat(cnt)
def measure(S, nL):      # C.measure 와 같은 식
    n = np.asarray(nL, float); n = n/np.linalg.norm(n); a = np.cross(n, [1, 0, 0] if abs(n[0]) < .9 else [0, 1, 0]); a /= np.linalg.norm(a); b = np.cross(n, a); q = lambda x, y: S@T(np.array([x[i]*y[j]+(x[j]*y[i] if i != j else 0) for i, j in C.VOI]), S.dtype); aa, bb, ab, nn, na, nb = q(a, a), q(b, b), q(a, b), q(n, n), q(n, a), q(n, b); m = (aa+bb)/2; r = torch.hypot((aa-bb)/2, ab); return torch.maximum((m+r).abs(), (m-r).abs()), nn/2+torch.hypot(nn/2, torch.hypot(na, nb))
def skin(g):      # 겉벽 점: (참거짓 (칸, n^3), 번호, 자리)
    k = getattr(g, '_gs', None)
    if k is None or k[0] is not g.skin or k[1] is not g.cov: m = g.skin & (g.cov > .6); i = np.flatnonzero(m); c, s = np.divmod(i, m.shape[1]); g._gs = k = (g.skin, g.cov, T(m), T(i), g.cx[c]+g.sub[s]*g.h/2, {})
    return k
AVG = None      # 응력 읽는 법을 바꿔 끼우는 자리: f(g, S, 겉벽 참거짓, 점 (k, 3), R) -> (k, 6). None = 반지름 R 평균 (옛 방식: 얇은 벽의 휨을 지움, 12-25 독립 점검)
def hot(g, S, nL, excl, R, only, si, sl):
    _, _, M, I, P, ca = skin(g); S = up(S); key = (excl, only)      # 고른 자리는 함수가 같으면 다시 안 셈
    if key not in ca:
        m = np.ones(len(P), bool)
        for fn, inv in ((excl, True), (only, False)):
            if fn is not None: i = np.where(m)[0]; m[i] = fn(P[i]) != inv
        if len(ca) > 40: ca.clear()
        ca[key] = T(np.flatnonzero(m))
    k_ = ca[key]; o = {}
    if len(k_) == 0: return o
    a, b = measure(S.view(-1, 6)[I[k_]], nL)
    for nm, v, lim in (('층 안', a, si), ('층 사이', b, sl)):
        t, k = v.topk(min(3000, len(v))); top = float(t[0]); k = k[::max(1, len(k)//600)]; Pk = P[k_[k].cpu().numpy()]; w = measure(AVG(g, S, M, Pk, R) if AVG else ball(g, S, M, Pk, R)[0], nL)[0 if nm == '층 안' else 1]; j = int(w.argmax()); wj = float(w[j]); q = .999*(len(v)-1); f = int(q); n = len(v)-f; z = v.topk(n)[0]; lo, hi = float(z[n-1]), float(z[max(n-2, 0)])
        o[nm] = dict(MPa=round(wj, 1), 안전율=round(lim/wj, 2), 자리=Pk[j].round(1).tolist(), 한점꼭대기MPa=round(top, 1), p999=round(lo+(hi-lo)*(q-f), 1))
    return o
