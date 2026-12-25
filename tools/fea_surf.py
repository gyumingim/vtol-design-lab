"""겉면 응력 읽기 (12-25 독립 점검 뒤): 두께 방향으로 평균하지 않음. fea_grid.hot 은 반지름 2 mm 공 평균이라 얇은 벽의 휨이 앞뒤로 지워졌음.
겉면 점마다 안쪽으로 다섯 깊이 (0 ~ 벽 두께) 의 응력을 변위장에서 바로 셈하고, 막 (가운데 값) + 휨 (겉면 값 - 가운데 값) 으로 가름. 평균은 같은 깊이, 같은 쪽을 보는 점끼리 면 안 반지름 R 만.
칸 속 잔 칸 (d) 이 벽을 번지게 해서 휨 강성이 실제보다 큼 → 벽 휨을 k = 1 + 4.6 (d/t)^2 배로 되돌림 (점검자의 자유 판 16개에 맞춘 식. 힘으로 휘는 벽 기준이라 나쁜 쪽)."""
import fea_core as C, fea_grid as Q, numpy as np
KD = 4.6; DEP = np.linspace(0, 1, 5)
def thick(g, cap=6.):      # 겉면 점마다 살 두께 (반대쪽 겉면까지) mm
    if getattr(g, 'T_', None) is None:
        T = np.full(len(g.P), cap); tr = C.cKDTree(g.P); st = np.arange(.3, cap+.01, .15)
        for d in st[::-1]:
            dd, i = tr.query(g.P-g.N*d, workers=2, distance_upper_bound=.45); k = np.isfinite(dd); i = np.where(k, i, 0); z = np.einsum('ij,ij->i', g.P-g.P[i], g.N); k &= (np.einsum('ij,ij->i', g.N[i], g.N) < -.6) & (np.abs(z-d) < .12); T[k] = z[k]
        g.T_ = T
    return g.T_
def at(g, u, p):      # 점의 응력 (m, 6), 살이 꽉 찬 PLA 로
    o = np.empty((len(p), 6), np.float32)
    for a in range(0, len(p), 40000): i, s = g.locate(p[a:a+40000]); o[a:a+40000] = np.einsum('sai,si->sa', Q._B(Q.shp(s)[1]*2/g.h), u[g.con[i]].reshape(len(i), 60), optimize=True)@C.C0.T*g.E
    return o
def field(g, u, sel=None, fix=True):      # -> 점 번호, 응력 (점, 깊이 5, 6)
    k = np.arange(len(g.P)) if sel is None else np.where(sel)[0]; T = thick(g)[k]; tw = g.tw[k]; t = np.where(T < 2*tw, T, np.minimum(tw, 6.)); t = np.maximum(t, .2); e = np.minimum(.02, t*.05)
    S = np.stack([at(g, u, g.P[k]-g.N[k]*(e+(t-2*e)*z)[:, None]) for z in DEP], 1)
    if fix: m = S[:, 2:3]; S = m+(S-m)*np.minimum(1+KD*(g.d/t)**2, 4.)[:, None, None]
    return k, S
def hot(g, u, nL, excl=None, only=None, R=1., si=C.S_IN, sl=C.S_LAY, fix=True, FS=None):
    """-> {'층 안': ..., '층 사이': ...} (fea_grid.hot 과 같은 모양). R = 면 안 평균 반지름 mm. FS = field 결과를 돌려쓸 때."""
    k, S = FS or field(g, u, None, fix); ok = np.ones(len(k), bool)
    if excl is not None: ok &= ~excl(g.P[k])
    if only is not None: ok &= only(g.P[k])
    if not ok.any(): return {}
    P, N, w = g.P[k], g.N[k], g.W[k]; tr = C.cKDTree(P); o = {}; a, b = C.measure(S, nL)
    for j, (nm, v, lim) in enumerate((('층 안', a, si), ('층 사이', b, sl))):
        v = np.where(ok[:, None], v, -1); c = np.argsort(-v.ravel())[:4000]; c = c[::max(1, len(c)//1000)]; i, z = np.unravel_index(c, v.shape); nb = tr.query_ball_point(P[i], R, workers=2); A = np.empty((len(i), 6))
        for q, (l, i_, z_) in enumerate(zip(nb, i, z)): l = np.array(l); l = l[N[l]@N[i_] > .9]; A[q] = np.average(S[l, z_], axis=0, weights=w[l])
        m = C.measure(A, nL)[j]; q = int(m.argmax()); f_ = lambda x: round(float(x), 2)
        o[nm] = dict(MPa=f_(m[q]), 안전율=f_(lim/max(m[q], 1e-6)), 자리=P[i[q]].round(1).tolist(), 깊이=float(DEP[z[q]]), 막MPa=f_(C.measure(A[q:q+1]*0+np.average(S[(l := np.array([x for x in nb[q] if N[x]@N[i[q]] > .9])), 2], axis=0, weights=w[l]), nL)[j][0]), 한점꼭대기MPa=f_(v.max()))
    return o
