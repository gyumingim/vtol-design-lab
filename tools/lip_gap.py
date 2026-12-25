"""배터리 뚜껑과 몸통의 맞물림 턱 틈이 얼마나 작아야 힘을 받나 (12-26). 뚜껑 없는 온몸통 풀이에서, 뚜껑 옆 둘레 바로 바깥 몸통 점의 변위를 '단단한 뚜껑' 의 움직임 (강체, 최소제곱) 에 맞춘 나머지 = 몸통이 뚜껑에 견줘 움직이려는 거리.
이 나머지가 한쪽 틈보다 커야 턱이 닿음. python tools/lip_gap.py <geom.pkl> <u_<VAR>_온몸통_3.0.npz>"""
import sys, pickle, numpy as np, trimesh, fea_grid as Q
from scipy.spatial import cKDTree
G = pickle.load(open(sys.argv[1], 'rb'))['geo']; z = np.load(sys.argv[2], allow_pickle=True); X, con, lo, h, cell = z['X'], z['con'], z['lo'], float(z['h']), z['cell']; cx = lo+(cell+.5)*h; t = cKDTree(cx)
p, n, w = Q.surf_samples(*G['lid'], 1.5); P, N, W = Q.surf_samples(*G['body_pads'], 1.5)
s = np.abs(n[:, 2]) < .3; T = cKDTree(P); d, i = T.query(p, distance_upper_bound=1.5); ok = s & np.isfinite(d); i = np.where(ok, i, 0); ok &= np.einsum('ij,ij->i', n, N[i]) < -.8; b = np.unique(i[ok]); q, m, a = P[b], N[b], W[b]; print('뚜껑 옆면과 마주 보는 몸통 점', len(q), q.min(0).round(1), q.max(0).round(1), '도형 틈 mm 가운데값', round(float(np.median(d[ok])), 2))
k = t.query(q-.3*m, k=8)[1]; c = k[np.arange(len(q)), np.abs((q-.3*m)[:, None]-cx[k]).max(2).argmin(1)]; Ns = Q.shp(np.clip((q-cx[c])*2/h, -1.3, 1.3))[0]
r = q-q.mean(0); R = np.zeros((len(q), 3, 6)); R[:, 0, 0] = R[:, 1, 1] = R[:, 2, 2] = 1; R[:, 0, 4] = r[:, 2]; R[:, 0, 5] = -r[:, 1]; R[:, 1, 3] = -r[:, 2]; R[:, 1, 5] = r[:, 0]; R[:, 2, 3] = r[:, 1]; R[:, 2, 4] = -r[:, 0]; sw = np.sqrt(a)
for nm, U in zip(z['names'], z['U']):
    u = np.einsum('ma,max->mx', Ns, U[con[c]]); sol = np.linalg.lstsq((R*sw[:, None, None]).reshape(-1, 6), (u*sw[:, None]).ravel(), rcond=None)[0]; e = u-R@sol; en = (e*m).sum(1); et = np.linalg.norm(e-en[:, None]*m, axis=1); f = lambda v: [round(float(x), 3) for x in np.percentile(v, (50, 90, 99, 100))]; j = int(np.abs(en).argmax()); j2 = int(et.argmax())
    print('턱 틈 |', nm, '| 뚜껑 쪽으로 다가옴 mm (50/90/99/100 %)', f(np.clip(en, 0, None)), q[int(en.argmax())].round(1).tolist(), '| 벽을 따라 미끄러짐', f(et), q[j2].round(1).tolist(), '| x, y, z 나머지 최대', np.abs(e).max(0).round(3).tolist())
    for x0, x1 in ((-20, 0), (0, 40), (40, 90), (90, 140), (140, 190)):
        v = (q[:, 0] >= x0) & (q[:, 0] < x1)
        if v.sum() > 10: print('    x', x0, x1, '다가옴 최대', round(float(en[v].max()), 3), '벌어짐 최대', round(float(-en[v].min()), 3), '미끄러짐 최대', round(float(et[v].max()), 3), '앞뒤', np.round([e[v, 0].min(), e[v, 0].max()], 3).tolist(), '옆', np.round([e[v, 1].min(), e[v, 1].max()], 3).tolist())
