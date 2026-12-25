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
def on():
    FS.at, FS.mat = at, mat
if __name__ == '__main__':      # 옛 셈과 같은가
    r = np.random.default_rng(0); s = r.uniform(-1.5, 1.5, (2000, 3)); a = Q.shp(s)[1]; b = dshp(torch.tensor(s, device=D), torch.tensor(np.asarray(Q.ND), dtype=torch.float64, device=D)).cpu().numpy(); print('기울기 차이', np.abs(a-b).max(), a.shape)
    h = 2.; u = r.normal(size=(2000, 20, 3)); B = Q._B(a*2/h); s1 = np.einsum('sai,si->sa', B, u.reshape(-1, 60))@C.C0.T; e = np.einsum('sac,sad->scd', b*2/h, u); E = np.stack([e[:, 0, 0], e[:, 1, 1], e[:, 2, 2], e[:, 1, 2]+e[:, 2, 1], e[:, 0, 2]+e[:, 2, 0], e[:, 0, 1]+e[:, 1, 0]], 1); print('응력 차이', np.abs(s1-E@C.C0.T).max()/np.abs(s1).max(), C.VOI)
