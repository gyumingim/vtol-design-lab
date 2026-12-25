"""격자 유한요소 (fea_grid) 의 GPU 풀이 (12-25). 환경변수 FEA_GPU=1 이면 fea_grid 가 PARDISO 대신 씀. 전체 행렬을 만들지 않음: 칸마다 60x60 강성 (float64) 을 GPU 에 두고 곱하는 켤레기울기, 하중 경우 여러 개를 한 번에.
예조건 (float32) = 칸마다 그 자리 전체 강성 60x60 의 역 (겹치는 슈바르츠) + 덩어리마다 강체 움직임 6개로 만든 거친 문제 (역행렬을 통째로). 답의 정밀도는 float64 로 다시 잰 나머지로 확인.
FEA_GPU_GB = 이 프로세스가 쓸 그래픽 메모리 상한 (기본 5.4, CUDA 문맥 약 0.5 GB 는 따로), FEA_GPU_TOL = 나머지/힘 기준 (기본 1e-8)."""
import os, time, numpy as np, scipy.sparse as sp, torch, fea_core as C
DEV = torch.device('cuda'); F8, F4 = torch.float64, torch.float32; TOL = float(os.environ.get('FEA_GPU_TOL', 1e-8)); GB = float(os.environ.get('FEA_GPU_GB', 5.4)); NCO = int(os.environ.get('FEA_GPU_COARSE', 10000)); LOG = print
_tot = torch.cuda.get_device_properties(0).total_memory; _f = torch.cuda.mem_get_info()[0]; torch.cuda.set_per_process_memory_fraction(min(1., GB*2**30/_tot)); torch.set_num_threads(2); torch.set_grad_enabled(False)
_lim = float(os.environ.get('FEA_GPU_MAXUSED', 13)); assert (_tot-_f)/2**30 < _lim, f'다른 프로그램이 그래픽 메모리를 {(_tot-_f)/2**30:.1f} GB 쓰는 중'
T = lambda a, dt=None: torch.as_tensor(np.ascontiguousarray(a), device=DEV, dtype=dt)
def _full(b): iu = np.triu_indices(60); o = np.zeros((len(b), 60, 60)); o[:, iu[0], iu[1]] = b; o[:, iu[1], iu[0]] = b; return o.reshape(-1, 3600)
def elem(g, void=2e-5):      # 칸마다 강성 (nc, 60, 60), 스프링까지
    nc = len(g.ck); K = torch.empty((nc, 3600), dtype=F8, device=DEV); B = T(_full(g.base(C.C0)))
    for a in range(0, nc, 8192): K[a:a+8192] = (T(g.Ee[a:a+8192], F8)+void*g.E)@B
    for m, tb in enumerate(g.tubes):
        c = np.where((g.tb == m+1).any(1))[0]
        if len(c): K[T(c)] += T(g.tb[c] == m+1, F8)@T(_full(g.base(C.cf(tb[0]))))
    for i, N, D in g.extra:
        o = np.argsort(i, kind='stable'); i, N, D = T(i[o]), T(N[o]), T(D[o])
        for a in range(0, len(i), 20000): s = slice(a, a+20000); u, r = torch.unique_consecutive(i[s], return_inverse=True); DN = torch.einsum('mxy,mb->mxby', D[s], N[s]).reshape(-1, 180); K_ = torch.zeros((len(u), 3600), dtype=F8, device=DEV); K_.index_add_(0, r, torch.einsum('ma,mk->mak', N[s], DN).reshape(-1, 3600)); K[u] += K_
    return K.view(nc, 60, 60)
class Solver:
    def __init__(s, g, void=2e-5):
        t0 = time.time(); L = getattr(g, 'mate', None); Gs = [g]+([L] if L is not None else []); torch.cuda.reset_peak_memory_stats(); s.nn = sum(q.nn for q in Gs); con = np.concatenate([q.con+o for q, o in zip(Gs, (0, g.nn))]); X = np.concatenate([q.X for q in Gs]); s.res = None; s.it = 0
        s.K = elem(g, void) if L is None else torch.cat([elem(q, void) for q in Gs]); s.con = T(con.astype(np.int64)); s.nc = len(con); s.tie = None
        if L is not None: s.ties(g, L)
        t1 = time.time(); s.smoother(); torch.cuda.synchronize(); t2 = time.time(); s.coarse(X, con, min(q.h for q in Gs), g, L); torch.cuda.synchronize(); s.t = dict(조립=round(t1-t0, 1), 칸역=round(t2-t1, 1), 거친=round(time.time()-t2, 1)); s.setup_s = time.time()-t0
    def ties(s, g, L):
        import fea_grid as Q; g.tl = []; sh = Q.shp
        for pa, wa, pb, wb, k in g.ties:
            va = np.bincount(g.con[(i := g.locate(pa))[0]].ravel(), (sh(i[1])[0]*wa[:, None]/wa.sum()).ravel(), minlength=g.nn); vb = np.bincount(L.con[(i := L.locate(pb))[0]].ravel(), (sh(i[1])[0]*wb[:, None]/wb.sum()).ravel(), minlength=L.nn); na, nb = np.where(va)[0], np.where(vb)[0]; g.tl.append((na, va[na], nb, vb[nb], np.asarray(k, float)))
        n = np.unique(np.concatenate([np.r_[a, g.nn+b] for a, _, b, _, _ in g.tl])); V = np.zeros((len(g.tl), len(n)))
        for j, (a, va, b, vb, _) in enumerate(g.tl): V[j, np.searchsorted(n, a)] = va; V[j, np.searchsorted(n, g.nn+b)] = -vb
        s.tie = (T(n), T(V), T(np.array([q[4] for q in g.tl])))      # 마디, (나사, 마디), 단단함 (나사, 3)
    def mul(s, x):      # x (nn, 3, m) float64
        m = x.shape[2]; y = torch.zeros_like(x); st = max(1, 200000//m)
        for a in range(0, s.nc, st): c = s.con[a:a+st]; y.index_add_(0, c.reshape(-1), torch.bmm(s.K[a:a+st], x[c].reshape(-1, 60, m)).reshape(-1, 3, m))
        if s.tie: n, V, k = s.tie; y.index_add_(0, n, torch.einsum('jn,jam->nam', V, k[..., None]*torch.einsum('jn,nam->jam', V, x[n])))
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
        d = A.diagonal(); z = d <= 0; A.diagonal()[z] = 1.; sc = A.diagonal().clone().pow(-.5); A *= sc[:, None]; A *= sc[None]; A.diagonal().add_(1e-10); A, info = torch.linalg.cholesky_ex(A); assert info == 0, ('거친 문제', info); torch.cuda.empty_cache(); A = torch.cholesky_inverse(A); A *= sc[:, None]; A *= sc[None]; A[z] = 0; s.Ai = A.to(F4); del A; s.R = R.to(F4); s.box = q*h; torch.cuda.empty_cache()
    def Q(s, r):      # 거친 문제 (float32)
        m = r.shape[2]; b = torch.zeros((s.na, 6, m), dtype=F4, device=DEV); b.index_add_(0, s.ag, torch.einsum('nai,nam->nim', s.R, r)); e = (s.Ai@b.view(-1, m)).view(s.na, 6, m); return torch.einsum('nai,nim->nam', s.R, e[s.ag])
    def S(s, r):
        m = r.shape[2]; y = torch.zeros_like(r); st = max(1, 400000//m)
        for a in range(0, s.nc, st): c = s.con[a:a+st]; y.index_add_(0, c.reshape(-1), torch.bmm(s.M[a:a+st], r[c].reshape(-1, 60, m)).reshape(-1, 3, m))
        return y
    def pre(s, r):      # 매끄럽게 한 뒤 거친 문제로 남은 것 (A-DEF2): z = (I - QK) S r + Q r
        n = r.pow(2).sum((0, 1), keepdim=True).sqrt().clamp_min(1e-300); r = r/n; z = s.S(r.to(F4)).to(F8); return (z+s.Q((r-s.mul(z)).to(F4)).to(F8))*n
    def __call__(s, F, x0=None, tol=None):
        F = np.asarray(F).reshape(len(F), -1); out = np.empty(F.shape); s.it = 0; s.res = 0.; s.hist = []; tol = tol or TOL; nb = int(os.environ.get('FEA_GPU_BATCH', 12)); t0 = time.time()
        for a in range(0, F.shape[1], nb): out[:, a:a+nb] = s.cg(T(F[:, a:a+nb]).view(s.nn, 3, -1), tol, None if x0 is None else T(x0[:, a:a+nb]).view(s.nn, 3, -1))
        s.solve_s = time.time()-t0; assert s.res < 1e-6, s.res; return out
    def cg(s, b, tol, x):
        dot = lambda p, q: (p*q).sum((0, 1)); nb = dot(b, b).sqrt().clamp_min(1e-300); x = s.Q((b/nb).to(F4)).to(F8)*nb if x is None else x; r = b-s.mul(x); z = s.pre(r); p = z.clone(); rz = dot(r, z); H = []
        for it in range(4000):
            q = s.mul(p); pq = dot(p, q); al = torch.where(pq > 0, rz/pq, 0.); x += al*p; r -= al*q; rn = dot(r, r).sqrt()/nb; H.append(float(rn.max()))
            if H[-1] < tol: break
            z = s.pre(r); rz1 = dot(r, z); be = torch.where(rz.abs() > 0, rz1/rz, 0.); rz = rz1; p = z+be*p
            if it % 100 == 99: LOG(f'    GPU 되풀이 {it+1}: 나머지 {H[-1]:.1e}', flush=True)
        r = b-s.mul(x); s.res = max(s.res, float((dot(r, r).sqrt()/nb).max())); s.it += it+1; s.hist.append(H); return x.reshape(3*s.nn, -1).cpu().numpy()
    def free(s):
        for k in ('K', 'M', 'Ai', 'R', 'con', 'ag', 'tie'): s.__dict__.pop(k, None)
        torch.cuda.empty_cache()
