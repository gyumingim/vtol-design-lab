"""격자 유한요소 (fea_grid) 의 GPU 풀이 (12-25). 환경변수 FEA_GPU=1 이면 fea_grid 가 PARDISO 대신 씀. 전체 행렬을 만들지 않음: 칸마다 60x60 강성을 GPU 에 두고 (float32) 곱하는 켤레기울기, 하중 경우 여러 개를 한 번에. 반복의 칸 곱·예조건은 float32 (칸 첫 마디의 변위를 먼저 빼서 정확함), 답은 float64 로 더함, 나머지는 float64 로 다시 재어 모자라면 더 고침.
예조건 (float32) = 칸마다 그 자리 전체 강성 60x60 의 역 (겹치는 슈바르츠) + 덩어리마다 강체 움직임 6개로 만든 거친 문제 (역행렬을 통째로). 
FEA_GPU_GB = 이 프로세스가 쓸 그래픽 메모리 상한 (기본 6.2, CUDA 문맥 약 0.5 GB 는 따로), FEA_GPU_TOL = 나머지/힘 기준 (기본 1e-12. 12-26: 1e-8 이면 자른 면을 센 스프링으로 끄는 상자에서 변위가 2e-4, 응력이 몇 % 틀렸음)."""
import os, time, warnings, numpy as np, scipy.sparse as sp, torch, fea_core as C
warnings.filterwarnings('ignore', message='.*[Ss]parse.*'); VERB = os.environ.get('FEA_GPU_VERB', '0') == '1'
DEV = torch.device('cuda'); F8, F4 = torch.float64, torch.float32; TOL = float(os.environ.get('FEA_GPU_TOL', 1e-12)); GB = float(os.environ.get('FEA_GPU_GB', 6.2)); NCO = int(os.environ.get('FEA_GPU_COARSE', 10000)); INNER = float(os.environ.get('FEA_GPU_INNER', 1e-2))
_tot = torch.cuda.get_device_properties(0).total_memory; _f = torch.cuda.mem_get_info()[0]; torch.cuda.set_per_process_memory_fraction(min(1., GB*2**30/_tot)); torch.set_num_threads(2); torch.set_grad_enabled(False)
_lim = float(os.environ.get('FEA_GPU_MAXUSED', 13)); assert (_tot-_f)/2**30 < _lim, f'다른 프로그램이 그래픽 메모리를 {(_tot-_f)/2**30:.1f} GB 쓰는 중'
T = lambda a, dt=None: torch.as_tensor(np.ascontiguousarray(a), device=DEV, dtype=dt)
IU = np.triu_indices(60); _x = np.zeros((60, 60), int); _x[IU] = np.arange(1830); _x[IU[1], IU[0]] = np.arange(1830); IX = T(_x.reshape(-1))      # 60x60 의 자리 -> 위 삼각 1830 의 자리
PACK = int(os.environ.get('FEA_GPU_PACK', 90000))      # 칸이 이보다 많으면 칸 행렬을 위 삼각만 둠 (메모리 반, 곱할 때 펼침)
class Part:      # 격자 하나의 칸 강성을 그때그때 만드는 재료 (float64 강성은 저장하지 않음)
    def __init__(p, g, void):
        p.nc = len(g.ck); p.E = T(g.Ee); p.v = void*g.E; p.B = T(g.base(C.C0)); p.tb = []; p.tc = []; p.f4 = None
        for m, tb in enumerate(g.tubes):
            on = g.tb == m+1; c = np.where(on.any(1))[0]
            if len(c): p.tc.append((c, T(c.astype(np.int64)))); q = torch.full((p.nc,), -1, dtype=torch.int64, device=DEV); q[T(c)] = torch.arange(len(c), device=DEV); p.tb.append((q, T(on[c]), T(g.base(C.cf(tb[0]))*g.tbs[m])))
        t = np.full(int(np.prod(g.D+2)), -1, np.int64); t[np.ravel_multi_index((g.cell+1).T, g.D+2)] = np.arange(p.nc); p.t = T(t); p.D = g.D+2; p.key = T(np.ravel_multi_index((g.cell+1).T, g.D+2).astype(np.int64))      # 이웃 칸 찾는 표 (둘레 한 겹 비움)
        si = np.unique(np.concatenate([q[0] for q in g.extra])) if g.extra else np.zeros(0, int); Ks = torch.zeros((len(si), 1830), dtype=F8, device=DEV); iu = [T(q.astype(np.int64)) for q in IU]
        for i, N, D in g.extra:
            o = np.argsort(i, kind='stable'); i, N, D = T(np.searchsorted(si, i[o])), T(N[o]), T(D[o])
            for a in range(0, len(i), 20000): e = slice(a, a+20000); DN = torch.einsum('mxy,mb->mxby', D[e], N[e]).reshape(-1, 3, 60); Ks.index_add_(0, i[e], N[e][:, iu[0]//3]*DN[:, iu[0] % 3, iu[1]])
        p.si, p.Ks = T(si.astype(np.int64)), Ks
    def K4(p, a, b):      # float32 로 그때그때 (M16: 강성을 저장하지 않음)
        if p.f4 is None: p.f4 = (p.B.to(F4), [t[2].to(F4) for t in p.tb])
        k = (p.E[a:b].to(F4)+p.v)@p.f4[0]
        for (c, ct), (_, on, _), Bt in zip(p.tc, p.tb, p.f4[1]):
            i, j = np.searchsorted(c, (a, b))
            if j > i: k.index_add_(0, ct[i:j]-a, on[i:j].to(F4)@Bt)
        return k
    def K(p, a, b=None):      # 칸 a~b (또는 번호 a) 의 강성 (위 삼각, float64, 스프링 뺌)
        e = a if b is None else slice(a, b); k = (p.E[e].to(F8)+p.v)@p.B
        for q, on, Bt in p.tb:
            w = q[e]; j = torch.nonzero(w >= 0)[:, 0]
            if len(j): k[j] += on[w[j]].to(F8)@Bt
        return k
M16 = os.environ.get('FEA_GPU_M16') == '1'
class Solver:
    def __init__(s, g, void=2e-5):
        t0 = time.time(); L = getattr(g, 'mate', None); Gs = [g]+([L] if L is not None else []); torch.cuda.reset_peak_memory_stats(); s.nn = sum(q.nn for q in Gs); con = np.concatenate([q.con+o for q, o in zip(Gs, (0, g.nn))]); X = np.concatenate([q.X for q in Gs]); s.res = None; s.it = 0; s.con = T(con.astype(np.int64)); s.nc = len(con); s.tie = None; s.pack = s.nc > PACK
        s.pt = [Part(q, void) for q in Gs]; s.off = np.cumsum([0]+[p.nc for p in s.pt]); s.si = torch.cat([p.si+int(o) for p, o in zip(s.pt, s.off)]); s.ks = torch.cat([p.Ks for p in s.pt]); [p.__dict__.pop('Ks') for p in s.pt]
        s.pack |= M16; s.kt = None if M16 else torch.empty((s.nc, 1830 if s.pack else 3600), dtype=F4, device=DEV)
        if not M16:
            for a, b, k in s.K8(): s.kt[a:b] = k if s.pack else k[:, IX]
        if L is not None or getattr(g, 'bolts', None): s.ties(g, L)
        t1 = time.time(); s.coarse(X, con, min(q.h for q in Gs), g, L); torch.cuda.synchronize(); t2 = time.time(); s.smoother(); torch.cuda.synchronize(); s.ks4 = s.ks.to(F4) if M16 else s.ks[:, IX].view(-1, 60, 60).to(F4); s.gb = [round(v_/2**30, 2) for v_ in (0 if M16 else s.kt.nbytes, s.M.nbytes, s.Ai.nbytes, s.ks.nbytes+s.ks4.nbytes, torch.cuda.memory_allocated(), torch.cuda.max_memory_allocated())]; VERB and print('  그래픽 메모리 GB [강성, 앞처리, 거친, 스프링, 다 합쳐 지금, 준비 최고]', s.gb, '스프링 칸', len(s.si), flush=True); s.t = dict(조립=round(t1-t0, 1), 거친=round(t2-t1, 1), 칸역=round(time.time()-t2, 1)); s.setup_s = time.time()-t0
    def K8(s, st=4096):      # 칸 강성 float64 를 토막으로
        for p, o in zip(s.pt, s.off):
            for a in range(0, p.nc, st): b = min(a+st, p.nc); yield int(o)+a, int(o)+b, p.K(a, b)
    def K4(s, st):      # 반복용 칸 강성 (60x60, float32)
        if not M16:
            for a in range(0, s.nc, st): yield a, min(a+st, s.nc), s.get(s.kt, a, a+st)
            return
        for p, o in zip(s.pt, s.off):
            for a in range(0, p.nc, st): b = min(a+st, p.nc); yield int(o)+a, int(o)+b, p.K4(a, b)[:, IX].view(-1, 60, 60)
    def get(s, A, a, b): return (A[a:b][:, IX] if s.pack else A[a:b]).view(-1, 60, 60)
    def ties(s, g, L):
        import fea_grid as Q; g.tl = []; sh = Q.shp
        for pa, wa, pb, wb, k in (g.ties if L is not None else ()):
            va = np.bincount(g.con[(i := g.locate(pa))[0]].ravel(), (sh(i[1])[0]*wa[:, None]/wa.sum()).ravel(), minlength=g.nn); vb = np.bincount(L.con[(i := L.locate(pb))[0]].ravel(), (sh(i[1])[0]*wb[:, None]/wb.sum()).ravel(), minlength=L.nn); na, nb = np.where(va)[0], np.where(vb)[0]; g.tl.append((na, va[na], nb, vb[nb], np.asarray(k, float)))
        n = np.unique(np.concatenate([np.zeros(0, int)]+[np.r_[a, g.nn+b] for a, _, b, _, _ in g.tl])); V = np.zeros((len(g.tl), len(n)))
        for j, (a, va, b, vb, _) in enumerate(g.tl): V[j, np.searchsorted(n, a)] = va; V[j, np.searchsorted(n, g.nn+b)] = -vb
        K_ = [q[4] for q in g.tl]
        for pa, wa, pb, wb, k in getattr(g, 'bolts', None) or ():      # 같은 격자 안의 두 자리를 잇는 나사
            v = sum(e*np.bincount(g.con[(i := g.locate(p))[0]].ravel(), (sh(i[1])[0]*w[:, None]/w.sum()).ravel(), minlength=g.nn) for p, w, e in ((pa, wa, 1), (pb, wb, -1))); a = np.where(v)[0]; m = np.union1d(n, a); W = np.zeros((len(V)+1, len(m))); W[:-1, np.searchsorted(m, n)] = V; W[-1, np.searchsorted(m, a)] = v[a]; n, V = m, W; K_.append(np.asarray(k, float))
        s.tie = (T(n), T(V), T(np.array(K_)))      # 마디, (나사, 마디), 단단함 (나사, 3)
    def tieadd(s, x, y): n, V, k = s.tie; y.index_add_(0, n, torch.einsum('jn,jam->nam', V, k[..., None]*torch.einsum('jn,nam->jam', V, x[n].to(F8))).to(y.dtype))
    def step(s, m): return min(max(1, 200000//m), (4096 if M16 else 8192) if s.pack else 1 << 30)
    def mul(s, x):      # x (nn, 3, m) float32. 반복용 = 칸 첫 마디에 견준 변위만 곱함 (칸 강성은 평행 이동에 힘이 0 이라, 이렇게 해야 float32 로도 정확). 스프링은 뺀 것 없이 따로
        m = x.shape[2]; y = torch.zeros_like(x); st = s.step(m)
        for a, b, k in s.K4(st): c = s.con[a:b]; u = x[c]; u -= u[:, :1].clone(); f = torch.bmm(k, u.view(-1, 60, m)).view(-1, 20, 3, m); f[:, 0] -= f.sum(1); y.index_add_(0, c.reshape(-1), f.view(-1, 3, m))
        for a in range(0, len(s.si), 4096 if M16 else 1 << 30): b = min(len(s.si), a+(4096 if M16 else 1 << 30)); c = s.con[s.si[a:b]]; y.index_add_(0, c.reshape(-1), torch.bmm(s.get(s.ks4, a, b) if M16 else s.ks4, x[c].view(-1, 60, m)).view(-1, 3, m))
        if s.tie: s.tieadd(x, y)
        return y
    def mul8(s, x):      # 모두 float64: 나머지 재기 (강성을 그때 다시 만듦)
        m = x.shape[2]; y = torch.zeros_like(x)
        for a, b, k in s.K8(): c = s.con[a:b]; y.index_add_(0, c.reshape(-1), torch.bmm(k[:, IX].view(-1, 60, 60), x[c].reshape(-1, 60, m)).reshape(-1, 3, m))
        for a in range(0, len(s.si), 4096): c = s.con[s.si[a:a+4096]]; y.index_add_(0, c.reshape(-1), torch.bmm(s.ks[a:a+4096][:, IX].view(-1, 60, 60), x[c].reshape(-1, 60, m)).reshape(-1, 3, m))
        if s.tie: s.tieadd(x, y)
        return y
    def smoother(s):      # 칸마다 전체 강성에서 그 60 자유도만 떼어 뒤집음 (고르게 나눈 무게 1/sqrt(겹친 수)). 이웃 26 칸의 강성에서 같은 마디 몫을 더함
        import fea_grid as Q; c = s.con; w = torch.zeros(s.nn, dtype=F8, device=DEV); w.index_add_(0, c.reshape(-1), torch.ones(c.numel(), dtype=F8, device=DEV)); w = w.pow(-.5); nd = Q.ND.astype(int); look = {tuple(v): k for k, v in enumerate(nd)}; IXn = IX.cpu().numpy().reshape(60, 60); Of = []
        for o in np.ndindex(3, 3, 3):
            o = np.array(o)-1; q = [(k, look[t]) for k, v in enumerate(nd) if (t := tuple(v-2*o)) in look]
            if q: q = np.array(q); d = lambda v: (v[:, None]*3+np.arange(3)).ravel(); A, B = d(q[:, 0]), d(q[:, 1]); Of.append((o, T((A[:, None]*60+A).ravel()), T(IXn[np.ix_(B, B)].ravel()), T((B[:, None]*60+B).ravel())))
        sm = torch.full((s.nc,), -1, dtype=torch.int64, device=DEV); sm[s.si] = torch.arange(len(s.si), device=DEV); s.M = torch.empty((s.nc, 1830 if s.pack else 3600), dtype=torch.float16 if M16 else F4, device=DEV); s.Ms = torch.ones(s.nc, dtype=F4, device=DEV); s.Wd = torch.empty((s.nc, 60), dtype=F4, device=DEV) if M16 else None      # 반정밀은 대각을 1 로 맞춘 행렬만 (12-26: 빈 칸과 붙은 칸은 자유도마다 크기가 1e4 배 달라 반정밀에서 사라짐)
        e = torch.eye(60, dtype=F8, device=DEV); iu = [T(q.astype(np.int64)) for q in IU]
        bi, bm = [], []
        for p, o0 in zip(s.pt, s.off):
            o0 = int(o0)
            for a in range(0, p.nc, 2048):
                k0 = p.key[a:a+2048]; A = torch.zeros((len(k0), 3600), dtype=F8, device=DEV)
                for o, to, tri, ful in Of:
                    nb = p.t[k0+int((o[0]*p.D[1]+o[1])*p.D[2]+o[2])]; r = torch.nonzero(nb >= 0)[:, 0]; nb = nb[r]+o0; v = p.K(nb-o0)[:, tri] if M16 else s.kt[nb][:, tri if s.pack else ful].to(F8); j = sm[nb]; h = torch.nonzero(j >= 0)[:, 0]
                    if len(h): v[h] += s.ks[j[h]][:, tri]
                    A[r[:, None], to[None]] += v
                q = A.view(-1, 60, 60); d = q.diagonal(dim1=1, dim2=2).clone().pow(-.5); q = q*d[:, :, None]*d[:, None]; l, info = torch.linalg.cholesky_ex(q+3e-7*e); assert not info.any(), '칸 역행렬'; W = d*w[c[o0+a:o0+a+len(k0)]].repeat_interleave(3, 1); q = torch.cholesky_inverse(l) if M16 else torch.cholesky_inverse(l)*W[:, :, None]*W[:, None]
                if M16:      # 점 몇 개만 찬 칸은 역행렬 대각이 1e5 배까지 벌어져 반정밀에서 단단한 쪽이 사라짐 (12-26 허브 줄이 나머지 3e-3 에서 멈춘 까닭): 그런 칸만 float32 로 따로
                    dg = q.diagonal(dim1=1, dim2=2); j_ = torch.nonzero(dg.amax(1) > 100*dg.amin(1))[:, 0]; bi.append(j_+o0+a); bm.append(q[j_].to(F4)[:, iu[0], iu[1]]); q = q.clone(); q[j_] = 0
                q = q.to(F4); q = q[:, iu[0], iu[1]] if s.pack else q.reshape(-1, 3600)
                if M16: s.Ms[o0+a:o0+a+len(k0)] = m_ = q.abs().amax(1).clamp_min(1e-30); q = q/m_[:, None]; s.Wd[o0+a:o0+a+len(k0)] = W.to(F4)      # 앞처리만 반정밀 (답은 참 나머지로 재므로 그대로): 큰 칸 수에서 그래픽 메모리 1/4 줄임
                s.M[o0+a:o0+a+len(k0)] = q
        if M16: s.bi, s.bm = torch.cat(bi), torch.cat(bm); VERB and print('  float32 로 따로 둔 칸', len(s.bi), '/', s.nc, flush=True)
        torch.cuda.empty_cache()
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
        def put(c, k): Rc = R[c]; B = torch.einsum('eiajb,eiap->eipjb', k.to(F8).view(-1, 20, 3, 20, 3), Rc); B = torch.einsum('eipjb,ejbq->eipjq', B, Rc); d = (s.ag[c][:, :, None]*6+s6).reshape(len(c), 120); A.index_add_(0, (d[:, :, None]*n+d[:, None]).reshape(-1), B.reshape(-1))
        for a, b, k in s.K4(1024): put(s.con[a:b], k)
        for a in range(0, len(s.si), 1024): put(s.con[s.si[a:a+1024]], s.ks[a:a+1024][:, IX])
        A = A.view(n, n)
        if s.tie:
            tn, V_, k_ = s.tie; Wt = torch.zeros((len(k_)*3, n), dtype=F8, device=DEV); d = (s.ag[tn][:, None]*6+s6)
            for a in range(3): w_ = torch.zeros((len(k_), n), dtype=F8, device=DEV); w_.index_add_(1, d.reshape(-1), (V_[:, :, None]*R[tn, a][None]).reshape(len(k_), -1)); Wt[a::3] = w_*k_[:, a:a+1].sqrt()
            A += Wt.T@Wt
        d = A.diagonal(); z = d <= 0; A.diagonal()[z] = 1.; sc = A.diagonal().clone().pow(-.5); A *= sc[:, None]; A *= sc[None]; A.diagonal().add_(1e-10)
        if M16:      # 아낌: 거친 행렬은 CPU 에서 뒤집고, 드문 행렬 P 를 안 만듦 (강체 움직임 R 로 바로 곱함)
            a_ = A.cpu().numpy(); sc_, z_ = sc.cpu().numpy(), z.cpu().numpy(); del A; torch.cuda.empty_cache(); L_, info = __import__('scipy.linalg', fromlist=['lapack']).lapack.dpotrf(a_, lower=1); del a_; assert info == 0, ('거친 문제', info); a_, info = __import__('scipy.linalg', fromlist=['lapack']).lapack.dpotri(L_, lower=1, overwrite_c=1); assert info == 0; a_ = np.tril(a_); a_ += np.tril(a_, -1).T; a_ *= sc_[:, None]; a_ *= sc_[None]; a_[z_] = 0; s.Ai = torch.as_tensor(a_.astype(np.float32), device=DEV); s.R = R.to(F4); del R, a_, L_; s.box = q*h; torch.cuda.empty_cache(); return
        A, info = torch.linalg.cholesky_ex(A); assert info == 0, ('거친 문제', info); torch.cuda.empty_cache(); A = torch.cholesky_inverse(A); A *= sc[:, None]; A *= sc[None]; A[z] = 0; s.Ai = A.to(F4); del A; R = R.to(F4).reshape(-1); I = torch.arange(3*s.nn, device=DEV).repeat_interleave(6); J = (s.ag[:, None, None]*6+s6).expand(-1, 3, -1).reshape(-1); P = torch.sparse_coo_tensor(torch.stack([I, J]), R, (3*s.nn, n)).coalesce(); s.P = P.to_sparse_csr(); s.Pt = P.t().coalesce().to_sparse_csr(); del P, I, J, R; s.box = q*h; torch.cuda.empty_cache()
    def Q(s, r):      # 거친 문제 (float32). P = 강체 움직임 (3 nn x 6 na, 드문 행렬)
        m = r.shape[2]
        if M16: y = torch.zeros((s.na, 6, m), dtype=F4, device=DEV); y.index_add_(0, s.ag, torch.einsum('nai,nam->nim', s.R, r)); y = (s.Ai@y.view(-1, m)).view(s.na, 6, m); return torch.einsum('nai,nim->nam', s.R, y[s.ag])
        return (s.P@(s.Ai@(s.Pt@r.reshape(-1, m)))).view(s.nn, 3, m)
    def S(s, r):
        m = r.shape[2]; y = torch.zeros_like(r); st = s.step(m)
        for a in range(0, s.nc, st):
            c = s.con[a:a+st]; v = r[c].reshape(-1, 60, m)
            if M16: w = s.Wd[a:a+st, :, None]; v = torch.bmm(s.get(s.M, a, a+st).to(F4), v*w)*w*s.Ms[a:a+st, None, None]
            else: v = torch.bmm(s.get(s.M, a, a+st), v)
            y.index_add_(0, c.reshape(-1), v.reshape(-1, 3, m))
        for a in range(0, len(s.bi) if M16 else 0, st): i = s.bi[a:a+st]; c = s.con[i]; w = s.Wd[i][:, :, None]; y.index_add_(0, c.reshape(-1), (torch.bmm(s.get(s.bm, a, a+st), r[c].reshape(-1, 60, m)*w)*w).reshape(-1, 3, m))
        return y
    def pre(s, r):      # 매끄럽게 한 뒤 거친 문제로 남은 것 (A-DEF2): z = (I - QK) S r + Q r
        z = s.S(r); return z.add_(s.Q(r-s.mul(z)))
    def __call__(s, F, x0=None, tol=None):
        F = np.asarray(F).reshape(len(F), -1); out = np.empty(F.shape); s.it = 0; s.res = 0.; s.hist = []; tol = tol or TOL; nb = int(os.environ.get('FEA_GPU_BATCH', 30)); t0 = s.t0 = time.time()
        for a in range(0, F.shape[1], nb): out[:, a:a+nb] = s.refine(T(F[:, a:a+nb]).view(s.nn, 3, -1), tol, None if x0 is None else T(x0[:, a:a+nb]).view(s.nn, 3, -1))
        s.solve_s = time.time()-t0; assert s.res < max(1e-6, tol*2), s.res; return out
    def refine(s, b, tol, x):      # 유연한 켤레기울기. 벡터는 float32, 답 x 에만 float64 로 더함. 나머지가 INNER 배 줄 때마다 float64 로 참 나머지를 다시 재어 바꿔 넣음 (방향은 이어 감 → 처음부터 다시 하는 손해가 적음)
        dot = lambda p, q: (p*q).sum((0, 1), dtype=F8); nb = dot(b, b).sqrt().clamp_min(1e-300); r8 = b if x is None else b-s.mul8(x); x = torch.zeros_like(b) if x is None else x.clone(); r = (r8/nb).to(F4); z = s.pre(r); p = z.clone(); rz = dot(r, z); last = float(dot(r, r).max())**.5; H = [(s.it, last)]; bad = 0; best = last
        for it in range(int(os.environ.get('FEA_GPU_MAXIT', 6000))):
            q = s.mul(p); pq = dot(p, q); al = torch.where(pq > 0, rz/pq, 0.); x.addcmul_(p.to(F8), al*nb); r1 = torch.addcmul(r, q, (-al).to(F4).expand_as(q)); s.it += 1; del q
            if it % 5 == 4:
                e = float(dot(r1, r1).max())**.5
                if it == 299 and e > 1e-3 and os.environ.get('FEA_GPU_DBG'): np.savez(os.environ['FEA_GPU_DBG'], r=r1.cpu().numpy(), x=x.cpu().numpy(), b=b.cpu().numpy(), z=s.pre(r1).cpu().numpy(), con=s.con.cpu().numpy(), si=s.si.cpu().numpy(), E=s.pt[0].E.to(F4).mean(1).cpu().numpy()); raise SystemExit('안 줄어듦: 나머지 저장')
                if VERB and it % 100 == 99: print(f'      .. {s.it}: 어림 {e:.1e}, {time.time()-s.t0:.0f}s, 경우마다', [f'{float(v_):.0e}' for v_ in dot(r1, r1).sqrt()], flush=True)
                if e < max(tol*.7, INNER*last):      # 참 나머지
                    r1 = ((b-s.mul8(x))/nb).to(F4); last = float(dot(r1, r1).max())**.5; H.append((s.it, last)); VERB and print(f'    되풀이 {s.it}: 참 나머지 {last:.1e} (어림 {e:.1e}), {time.time()-s.t0:.0f}s', flush=True)
                    if last < tol: break
                    bad = bad+1 if last > .7*best else 0; best = min(best, last)
                    if bad > 3: break
            z = s.pre(r1); r -= r1; be = torch.where(rz.abs() > 0, -dot(z, r)/rz, 0.).clamp_min(0.).to(F4); r = r1; rz = dot(r, z); p.mul_(be).add_(z)
        s.hist.append(H); s.res = max(s.res, last); return x.reshape(3*s.nn, -1).cpu().numpy()
    def free(s):
        for k in ('kt', 'M', 'Ms', 'Wd', 'bi', 'bm', 'R', 'Ai', 'P', 'Pt', 'con', 'ag', 'tie', 'ks', 'ks4', 'si', 'pt'): s.__dict__.pop(k, None)
        torch.cuda.empty_cache()
def shpN(s):      # fea_grid.shp 의 N 만, GPU 로
    import fea_grid as Q; nd = T(Q.ND); a = 1+s[:, None]*nd[None]; c = a[:, :8]; N = torch.empty((len(s), 20), dtype=F8, device=DEV); N[:, :8] = c.prod(-1)*((s[:, None]*nd[None, :8]).sum(-1)-2)/8; e = a[:, 8:]; z = nd[8:] == 0; b = 1-(s[:, None]*z).sum(-1)**2; N[:, 8:] = b*torch.where(z, 1., e).prod(-1)/4; return N
def fpoint(g, p, f):      # 점 힘 -> 마디 힘
    i, s = g.locate(p); F = torch.zeros((g.nn, 3), dtype=F8, device=DEV); N = shpN(T(s)); F.index_add_(0, T(g.con[i].astype(np.int64)).reshape(-1), (N[..., None]*T(np.broadcast_to(f, p.shape))[:, None]).reshape(-1, 3)); return F.cpu().numpy()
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
STEP = int(os.environ.get('FEA_GPU_STEP', 1))      # 센 점 3000개를 모두 평균 내 봄. (CPU 판은 5개마다 하나만 봐서 가장 센 곳을 조금 놓칠 수 있음 → GPU 값이 같거나 조금 더 나쁨)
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
        t, k = v.topk(min(3000, len(v))); top = float(t[0]); k = k[::STEP]; Pk = P[k_[k].cpu().numpy()]; w = measure(AVG(g, S, M, Pk, R) if AVG else ball(g, S, M, Pk, R)[0], nL)[0 if nm == '층 안' else 1]; j = int(w.argmax()); wj = float(w[j]); q = .999*(len(v)-1); f = int(q); n = len(v)-f; z = v.topk(n)[0]; lo, hi = float(z[n-1]), float(z[max(n-2, 0)])
        o[nm] = dict(MPa=round(wj, 1), 안전율=round(lim/wj, 2), 자리=Pk[j].round(1).tolist(), 한점꼭대기MPa=round(top, 1), p999=round(lo+(hi-lo)*(q-f), 1))
    return o
# ---- fea_surf.at (겉면 읽기에서 점마다 응력) 의 GPU 판. 같은 식, 칸 첫 마디 변위를 뺌
def dshp(s):      # fea_grid.shp 의 dN (m, 20, 3)
    import fea_grid as Q; nd = T(Q.ND); a = 1+s[:, None]*nd[None]; d = torch.empty((len(s), 20, 3), dtype=F8, device=DEV); c = a[:, :8]; p = c.prod(-1); t = (s[:, None]*nd[None, :8]).sum(-1)-2; e = a[:, 8:]; z = nd[8:] == 0; e1 = torch.where(z, 1., e); b = 1-(s[:, None]*z).sum(-1)**2
    for q in range(3): r = [i for i in range(3) if i != q]; d[:, :8, q] = nd[:8, q]*(c[..., r].prod(-1)*t+p)/8; o = e1[..., r].prod(-1); d[:, 8:, q] = torch.where(z[:, q], -2*s[:, q, None]*o/4, b*nd[8:, q]*o/4)
    return d
def at(g, u, p):
    if getattr(g, '_gu', (None,))[0] is not u: g._gu = (u, T(np.asarray(u)))      # 변위장은 경우마다 한 번만 올림
    U = g._gu[1]; C0 = T(C.C0)*g.E; loc = __import__('fea_surf').place; o = np.empty((len(p), 6), np.float32)
    for a in range(0, len(p), 100000):
        i, s = loc(g, p[a:a+100000]); d = dshp(T(s))*2/g.h; q = U[T(g.con[i].astype(np.int64))].to(F8); q = q-q[:, :1]; G = torch.einsum('mni,mnj->mij', d, q)      # G[i, j] = d u_j / d x_i
        e = torch.stack([G[:, 0, 0], G[:, 1, 1], G[:, 2, 2], G[:, 1, 2]+G[:, 2, 1], G[:, 0, 2]+G[:, 2, 0], G[:, 0, 1]+G[:, 1, 0]], 1); o[a:a+100000] = (e@C0.T).to(F4).cpu().numpy()
    return o
class Near:      # 가장 가까운 점 찾기 (cKDTree.query 의 GPU 판): r 상자마다 점을 모아 두고 (점이 든 상자만) 둘레 27 상자를 모두 견줌. 한도 r 안에서만 정확
    def __init__(s, P, r): s.r = r; P = P if torch.is_tensor(P) else T(P, F8); s.lo = P.min(0).values-r*1.01; c = torch.floor((P-s.lo)/r).long(); s.D = c.max(0).values+2; k = (c[:, 0]*s.D[1]+c[:, 1])*s.D[2]+c[:, 2]; k, s.o = torch.sort(k); s.k, s.n = torch.unique_consecutive(k, return_counts=True); s.st = torch.cumsum(s.n, 0)-s.n; s.Q = P[s.o]; a = torch.arange(-1, 2, device=DEV); s.O = torch.stack(torch.meshgrid(a, a, a, indexing='ij'), -1).view(-1, 3)
    def __call__(s, q, k=1, top=5000000):      # q (m, 3) -> 거리 (m, k) (없으면 inf), 점 번호
        d_, i_ = [], []
        for a in range(0, len(q), 400000):
            X = q[a:a+400000]; c = torch.floor((X-s.lo)/s.r).long()[:, None]+s.O; ok = ((c >= 0) & (c < s.D)).all(-1); c = torch.where(ok, (c[..., 0]*s.D[1]+c[..., 1])*s.D[2]+c[..., 2], 0); j = torch.searchsorted(s.k, c).clamp_max(len(s.k)-1); ok &= s.k[j] == c; B = s.st[j]; N = torch.where(ok, s.n[j], 0); del j; cs = torch.cumsum(N.sum(1), 0); del c, ok; e = 0; n_ = len(X)
            while e < n_:      # 견줄 쌍이 top 개 넘지 않게 나눔
                f = max(e+1, int(torch.searchsorted(cs, (cs[e-1] if e else 0)+top, right=True))); x = X[e:f]; n = N[e:f].reshape(-1); m = len(x); w = torch.repeat_interleave(n); j = B[e:f].reshape(-1)[w]+torch.arange(len(w), device=DEV)-(torch.cumsum(n, 0)-n)[w]; w //= 27; e = f
                d = (x[w]-s.Q[j]).pow(2).sum(1); D = torch.full((m, k), float('inf'), dtype=F8, device=DEV); I = torch.zeros((m, k), dtype=torch.long, device=DEV); ar = torch.arange(len(w), device=DEV)
                for q_ in range(k):
                    mn = torch.full((m,), float('inf'), dtype=F8, device=DEV).scatter_reduce_(0, w, d, 'amin'); h = (d == mn[w]) & torch.isfinite(d); g = torch.full((m,), -1, dtype=torch.long, device=DEV); g[w[h]] = ar[h]; v = g >= 0; D[v, q_] = mn[v].sqrt(); I[v, q_] = s.o[j[g[v]]]
                    if q_ < k-1: d[g[v]] = float('inf')
                D[D >= s.r] = float('inf'); d_.append(D); i_.append(I)
        D, I = torch.cat(d_), torch.cat(i_); return (D[:, 0], I[:, 0]) if k == 1 else (D, I)
class Tree:      # 가장 가까운 점: 0.3 → 0.8 → 한도 순서로 상자를 키워, 덜 찾은 점만 다시 찾음 (겉면 점이 mm2 에 수십 개라 큰 상자는 비쌈). thick 이 씀. 격자 만들기에는 cKDTree 가 더 빨라서 (74 초 대 130 초) 안 씀
    def __init__(s, P): s.P = P; s.nr = {}
    def near(s, r):
        if r not in s.nr: s.nr[r] = Near(s.P, r)
        return s.nr[r]
    def q(s, p, k, b):      # GPU 텐서로
        R = [r for r in (.3, .8) if r < b]+[b]; d, i = s.near(R[0])(p, k)
        for r in R[1:]:
            m = torch.nonzero(~torch.isfinite(d if k == 1 else d[:, -1]))[:, 0]
            if len(m): d[m], i[m] = s.near(r)(p[m], k)
        return d, i
def thick(g, cap=6.):      # fea_surf.thick 과 같은 답. 가까운 깊이부터 보고 찾은 점은 뺌 (원래도 가장 얕은 답이 남음)
    if getattr(g, 'T_', None) is None:
        torch.cuda.empty_cache(); P, N = T(g.P, F8), T(g.N, F8); tr = Tree(P); t = torch.full((len(P),), cap, dtype=F8, device=DEV); live = torch.arange(len(P), device=DEV)
        for d in np.arange(.3, cap+.01, .15):
            p, n = P[live], N[live]; dd, i = tr.q(p-n*d, 1, .7); z = ((p-P[i])*n).sum(1); k = torch.isfinite(dd) & ((N[i]*n).sum(1) < -.6) & ((z-d).abs() < .15); t[live[k]] = z[k]; live = live[~k]
        g.T_ = t.cpu().numpy(); del tr, P, N, t, live, p, n, dd, i, z, k; torch.cuda.empty_cache()
    return g.T_
