# 형상 속 좁은 틈 지도 (12-25): 마주 보는 두 겉면 사이가 칸보다 좁으면 격자가 틈을 이어 붙여 힘을 넘김 → 틈 뿌리 응력이 가짜로 낮아짐 (fea_surf_step.py '틈': 정답의 0.67). FEA_WORK=<폴더> python tools/gap_map.py [body_pads] [재는 틈 mm]
import sys; sys.path.insert(0, 'tools'); sys.stdout.reconfigure(encoding='utf-8'); import pickle, numpy as np, fea_core as C, fea_grid as Q
nm = sys.argv[1] if len(sys.argv) > 1 else 'body_pads'; cap = float(sys.argv[2]) if len(sys.argv) > 2 else 3.; V, F = pickle.load(open(C.WORK/'geom.pkl', 'rb'))['geo'][nm]; P, N, A = Q.surf_samples(np.asarray(V, float), np.asarray(F), .6); tr = C.cKDTree(P); G = np.full(len(P), np.inf)
for d in np.arange(cap, .04, -.1):
    dd, i = tr.query(P+N*d, workers=2, distance_upper_bound=.5); k = np.isfinite(dd); i = np.where(k, i, 0); z = np.einsum('ij,ij->i', P[i]-P, N); k &= (np.einsum('ij,ij->i', N[i], N) < -.7) & (np.abs(z-d) < .12) & (z > .02); G[k] = z[k]
b = G < cap; u, v = np.unique(np.floor(P[b]/12).astype(int), axis=0, return_inverse=True); v = v.ravel(); ar = np.bincount(v, A[b]); o = np.argsort(-ar); print(nm, '좁은 틈 겉면 넓이 mm2:', {f'<{t}': round(float(A[G < t].sum())) for t in (.3, .75, 1.5, 3.)})
for j in o:
    if ar[j] > 8: q = P[b][v == j]; g_ = G[b][v == j]; print('자리', q.mean(0).round(1).tolist(), '넓이', round(float(ar[j])), '틈 %.2f~%.2f 가운데 %.2f'%(g_.min(), g_.max(), np.median(g_)))
