"""12-25 G-code 재료 (0.5 mm 칸) 를 잔 칸이 0.5 보다 작은 격자 (칸 1.5 / 12 = 0.125 mm) 에 넣음. 독립 검사 조건: PLA 판정은 칸 1.5 이하 + 잔 칸 12.
0.5 칸마다 놓인 몫을 그 칸에서 부품 안인 잔 칸에 고르게 나눔 (놓인 양을 넘지 않음). 성긴 채움은 fea_grid.refill 과 같은 식. FEA_N=12 이면 Q.refill 과 Grid 기본을 바꿈."""
import os, numpy as np, fea_core as C, fea_grid as Q
from scipy.ndimage import uniform_filter as uf
R0, I0 = Q.refill, Q.Grid.__init__; N = int(os.environ.get('FEA_N', 0))
def refill(g, f, name, keep=None, extra=None):
    if abs(g.d-.5) < 1e-9 and extra is None: return R0(g, f, name, keep)
    S, G0, lo = f[name+'_solid'], f[name+'_sparse'], f[name+'_lo']; dense = uf(S+G0, 5) > .85; S = S+np.where(dense, G0, 0); G0 = np.where(dense, 0, G0); s0 = np.minimum(S, 1).astype(np.float32); rho = np.minimum(uf(G0, 11)/np.maximum(uf(np.where(uf(G0, 7) > 1e-3, 1-s0, 0), 11), .05), 1).astype(np.float32); V = np.zeros(S.shape, np.float32); sh = np.array(S.shape); nc = len(g.cell); ch = 2000; J = []; o = (g.lo-lo)/g.d; assert abs(.5/g.d-round(.5/g.d)) < 1e-6; assert np.allclose(o, o.round(), atol=1e-6), 'org'
    for a in range(0, nc, ch):
        p = g.pts(slice(a, a+ch)); j = np.floor((p-lo)/.5+1e-6).astype(np.int32); ok = ((j >= 0) & (j < sh)).all(-1); J.append(np.where(ok, np.ravel_multi_index(np.clip(j, 0, sh-1).reshape(-1, 3).T, S.shape).reshape(ok.shape), -1).astype(np.int32)); k = J[-1] >= 0; np.add.at(V.ravel(), J[-1][k], g.cov[a:a+ch][k]*(g.d/.5)**3)
    fs = np.minimum(s0/np.maximum(V, .02), 1).ravel(); used = 0.
    for i, j in enumerate(J):
        s = slice(i*ch, (i+1)*ch); cv = g.cov[s]; a = np.where(j >= 0, fs[j], 0)*cv; r = np.where(j >= 0, rho.ravel()[j], 0)
        if extra is not None: a = np.where(extra(g.pts(s).reshape(-1, 3)).reshape(a.shape), np.maximum(a, .95*cv), a)
        k = g.tb[s] > 0
        if keep is not None: k = k | keep(g.pts(s).reshape(-1, 3)).reshape(k.shape) & (cv > .3)
        e = g.E*a+C.core_E(r, g.E)*np.clip(cv-a, 0, 1); g.Ee[s] = np.where(k, g.Ee[s], e); g.skin[s] = ~k & (a > .5); used += float(a[~k].sum())*g.d**3
    real = float(S.sum())*.125; print(f'  G-code 재료 (잔 칸 {g.n}): 꽉 찬 선 해석 {used:.0f} / G-code {real:.0f} mm3 = {used/real:.3f}', flush=True); assert extra is not None or used <= real*1.005; return used, real
if N:
    def init(g, *a, **k): k['n'] = N; I0(g, *a, **k)
    Q.refill, Q.Grid.__init__ = refill, init
