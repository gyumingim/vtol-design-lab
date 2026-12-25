"""12-26 겉면 읽기 빠르게 (값은 그대로): 여러 경우를 같은 격자에서 읽을 때, 점이 든 칸과 칸 안 자리는 경우마다 같으므로 한 번만 찾아 두고, 응력 셈은 GPU 로 한다. fea_surf.at / mat 를 바꿔 끼움."""
import fea_surf as FS, fea_grid as Q, fea_core as C, numpy as np, torch
D = 'cuda'; M = {}
def _key(p): return (p.shape, float(p[0, 0]), float(p[-1, 2]), float(p.sum()), float((p[::7]**2).sum()))
def _memo(tag, g, p, f):
    k = (tag, id(g))+_key(p)
    if k not in M: M[k] = f()
    return M[k]
_G = torch.tensor(np.asarray(C.C0), dtype=torch.float32, device=D)
def at(g, u, p):
    if not len(p): return np.empty((0, 6), np.float32)
    def pl(): q = [FS.place(g, p[a:a+200000]) for a in range(0, len(p), 200000)]; return np.concatenate([a for a, _ in q]).astype(np.int32), np.concatenate([b for _, b in q]).astype(np.float32)
    i, s = _memo('at', g, p, pl); o = np.empty((len(p), 6), np.float32); U = _memo(('u', id(u)), g, u, lambda: torch.tensor(np.asarray(u, np.float32), device=D)) if 0 else torch.as_tensor(np.asarray(u, np.float32), device=D); X = torch.tensor(np.asarray(Q.ND), dtype=torch.float32, device=D); con = getattr(g, 'con_g', None)
    if con is None: con = g.con_g = torch.tensor(g.con.astype(np.int64), device=D)
    for a in range(0, len(p), 200000):
        I = torch.as_tensor(i[a:a+200000], device=D).long(); S = torch.as_tensor(s[a:a+200000], device=D); dN = dshp(S, X)*(2/g.h); e = torch.einsum('sac,sad->scd', dN, U[con[I]])      # e[c, d] = du_d/dx_c
        E = torch.stack([e[:, 0, 0], e[:, 1, 1], e[:, 2, 2], e[:, 1, 2]+e[:, 2, 1], e[:, 0, 2]+e[:, 2, 0], e[:, 0, 1]+e[:, 1, 0]], 1); o[a:a+200000] = (E@_G.T*g.E).cpu().numpy()
    return o
def dshp(s, X):      # 20 마디 육면체의 기울기 (점, 마디, 3)
    r = s[:, None]*X[None]; o = 1+r; x2 = 1-s[:, None]**2; mid = X.abs() < .5; cor = ~mid.any(1); out = torch.zeros(len(s), 20, 3, device=s.device, dtype=s.dtype); t = r.sum(-1)-2
    for c in range(3):
        a, b = (c+1) % 3, (c+2) % 3; oab = o[..., a]*o[..., b]
        out[..., c] += torch.where(cor, X[:, c]*oab*(t+o[..., c])/8, 0); m = mid[:, c]; out[..., c] += torch.where(m, -2*s[:, None, c]*oab/4, 0)
        for p_, q_ in ((a, b), (b, a)): out[..., c] += torch.where(mid[:, p_], X[:, c]*x2[..., p_]*o[..., q_]/4, 0)
    return out
_mat = FS.mat
def mat(g, p): return _memo('mat', g, p, lambda: _mat(g, p)) if len(p) else _mat(g, p)
class _Avg:      # 점마다 면 안 반지름 R 평균 (같은 쪽을 보는 점, 넓이 무게). 이웃은 한 번만 찾고, 온 점의 평균을 GPU 로 한꺼번에 -> 가장 큰 값을 빠짐없이
    def __init__(a, g, k, R):
        P, N, w = g.P[k], g.N[k], g.W[k]; w = w/np.clip(6*w, .02, 1) if len(g.P) >= 6e5 else w; tr = C.cKDTree(P); a.n = len(k); I, J = [], []
        for q in range(0, a.n, 50000):
            nb = tr.query_ball_point(P[q:q+50000], R, workers=3); ln = np.fromiter((len(l) for l in nb), int, len(nb)); fl = np.concatenate(nb).astype(np.int64); ow = np.repeat(np.arange(q, q+len(nb)), ln); m = np.einsum('ij,ij->i', N[fl], N[ow]) > .9; I.append(ow[m].astype(np.int32)); J.append(fl[m].astype(np.int32))
        I, J = np.concatenate(I), np.concatenate(J); v = w[J]; sw = np.bincount(I, v, a.n); a.sw = np.bincount(I, g.W[k][J], a.n); v = v/sw[I]; ip = np.r_[0, np.cumsum(np.bincount(I, minlength=a.n))]; a.A = torch.sparse_csr_tensor(torch.as_tensor(ip, dtype=torch.int64), torch.as_tensor(J.astype(np.int64)), torch.as_tensor(v, dtype=torch.float64), (a.n, a.n)).to(D)
    def __call__(a, S): return (a.A@torch.as_tensor(S.reshape(a.n, -1).astype(np.float64), device=D)).cpu().numpy().reshape(S.shape)
LAST = [None]
def low(P, q, A, lim, S0=2.2, d=3., nx=15):      # 안전율 S0 (= 문턱 1.7 x 1.25 남짓) 밑의 자리를 d mm 떨어진 것마다 하나씩 모두: 두 번째로 약한 자리가 가려지지 않게
    v = q.max(1); c = np.where(v > lim/S0)[0]; c = c[np.argsort(-v[c])]; o = []
    while len(c) and len(o) < nx: i = c[0]; o.append([round(float(lim/v[i]), 2), P[i].round(1).tolist(), A[i, int(q[i].argmax())].round(1).tolist()]); c = c[np.linalg.norm(P[c]-P[i], axis=1) > d]
    return o
def hot(g, u, nL, excl=None, only=None, R=1., si=C.S_IN, sl=C.S_LAY, fix=True, FS=None):      # fea_surf.hot 과 같은 값 (온 점을 다 셈)
    import fea_surf as F; k, S = FS or F.field(g, u, None, fix); ok = np.ones(len(k), bool)
    if only is not None: ok &= only(g.P[k])
    if excl is not None: ok &= ~excl(g.P[k])
    if not ok.any(): return {}
    if LAST[0] is None or LAST[0][0] is not S or LAST[0][1] != R:
        kk = ('avg', id(g), len(k), R, int(k[::97].astype(np.int64).sum()))
        if kk not in M: M[kk] = _Avg(g, k, R)
        A = M[kk](S); LAST[0] = (S, R, A, F.meas(A, nL), F.meas(S, nL))
    big = M[('avg', id(g), len(k), R, int(k[::97].astype(np.int64).sum()))].sw >= .02      # 같은 쪽을 보는 둘레 겉면이 0.02 mm2 도 안 되는 외톨이 조각면 (모델의 실금) 은 뺌 (12-26: 스파 구멍 벽 1.04 가 넓이 0.00 인 한 점이었음)
    _, _, A, mv, m1 = LAST[0]; f_ = lambda x: round(float(x), 2); o = {}; oi = np.where(ok)[0]
    for (nm, lim), v, v1 in zip((('층 안', si), ('층 사이', sl), ('층 사이 (전단 11.4)', sl)), mv, m1):
        q = np.where(big[oi, None], v[oi], -1.); i_, z_ = np.unravel_index(int(q.argmax()), q.shape); m_ = float(q[i_, z_]); i_ = oi[i_]; t_, r_ = F.trac(A[[i_], [0]], g.N[k][[i_]]) if hasattr(F, 'trac') else ([0.], [0.]); o[nm] = dict(**(dict(겉면힘MPa=f_(t_[0]), 겉면힘몫=f_(r_[0]), 의심=bool(t_[0] > F.FREE*m_)) if hasattr(F, 'trac') else {}), 성분=dict(zip(('x', '층사이y', 'z', 'yz', 'xz', 'xy'), A[i_, z_].round(1).tolist())), MPa=f_(m_), 안전율=f_(lim/max(m_, 1e-6)), 뺀조각=(lambda x: (len(x), f_(lim/max(float(x.max()), 1e-6))) if len(x) else (0, 0))(v[oi[~big[oi]]].reshape(-1, v.shape[1])), 무리넓이=f_(M[('avg', id(g), len(k), R, int(k[::97].astype(np.int64).sum()))].sw[i_]), 자리=g.P[k[i_]].round(1).tolist(), 깊이=float(F.DEP[z_]), 막MPa=f_(v[i_, 1]), 한점꼭대기MPa=f_(v1[oi].max()), 본점=int(q.size), 낮은자리=low(g.P[k[oi]], q, A[oi], lim))
    return o
def on():
    FS.at, FS.mat, FS.hot = at, mat, hot
if __name__ == '__main__':      # 옛 셈과 같은가
    r = np.random.default_rng(0); s = r.uniform(-1.5, 1.5, (2000, 3)); a = Q.shp(s)[1]; b = dshp(torch.tensor(s, device=D), torch.tensor(np.asarray(Q.ND), dtype=torch.float64, device=D)).cpu().numpy(); print('기울기 차이', np.abs(a-b).max(), a.shape)
    h = 2.; u = r.normal(size=(2000, 20, 3)); B = Q._B(a*2/h); s1 = np.einsum('sai,si->sa', B, u.reshape(-1, 60))@C.C0.T; e = np.einsum('sac,sad->scd', b*2/h, u); E = np.stack([e[:, 0, 0], e[:, 1, 1], e[:, 2, 2], e[:, 1, 2]+e[:, 2, 1], e[:, 0, 2]+e[:, 2, 0], e[:, 0, 1]+e[:, 1, 0]], 1); print('응력 차이', np.abs(s1-E@C.C0.T).max()/np.abs(s1).max(), C.VOI)
