"""12-26 얇은 조각 검사: 풀이나 출력에 넣기 전 도면에서 (1) 떨어진 덩이 (2) 두께 0.8 mm 밑 살·칼날 (3) 폭 0.4 mm 밑 틈을 찾음. 겉모양 삼각형만 봄 (재료·힘은 안 봄).
python tools/thin_check.py a.stl [b.stl ...] [t=0.8] [gap=0.4] [box=x0:x1:y0:y1:z0:z1]  → 걸리면 끝 코드 1.  코드에서는 check(V, F, t, gap, box) → {'덩이', '살', '틈'} (자리·두께·넓이).
재는 법: 겉면에 0.25 mm 간격으로 점을 놓고, 옆으로 0.3 mm 안에 거의 마주 보는 (155도 넘는) 면이 t 안에 있으면 얇음. 그래서 90도 모서리는 안 걸리고 25도보다 뾰족한 칼날은 걸림. 넓이 0.5 mm2 밑 무리는 버림."""
import sys, numpy as np; from scipy.spatial import cKDTree; from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import connected_components
def sample(V, F, s=.25):      # 삼각형을 s 보다 작게 나눈 점, 법선, 넓이
    T = V[F]; n = np.cross(T[:, 1]-T[:, 0], T[:, 2]-T[:, 0]); A = np.linalg.norm(n, axis=1)/2; k = A > 1e-9; T, n, A = T[k], n[k]/(2*A[k][:, None]), A[k]; m = np.maximum(1, np.ceil(A/s**2)).astype(int); f = np.repeat(np.arange(len(T)), m); i = np.arange(len(f))+1.; u, v = (i*.7548776662) % 1, (i*.5698402910) % 1; w = u+v > 1; u[w], v[w] = 1-u[w], 1-v[w]
    return T[f, 0]+(T[f, 1]-T[f, 0])*u[:, None]+(T[f, 2]-T[f, 0])*v[:, None], n[f], (A/m)[f]
def groups(P, W, D, r=1.):
    if not len(P): return []
    q = cKDTree(P).query_pairs(r, output_type='ndarray'); L = connected_components(coo_matrix((np.ones(len(q)), (q[:, 0], q[:, 1])), shape=(len(P),)*2), directed=False)[1]; o = []
    for l in range(L.max()+1):
        k = L == l
        if W[k].sum() > .5: j = np.where(k)[0][D[k].argmin()]; o.append(dict(가장얇은=round(float(D[j]), 2), 자리=P[j].round(1).tolist(), 넓이=round(float(W[k].sum()), 1), 상자=[P[k].min(0).round(1).tolist(), P[k].max(0).round(1).tolist()]))
    return sorted(o, key=lambda d: d['가장얇은'])
def check(V, F, t=.8, gap=.4, box=None):
    V, F = np.asarray(V, float), np.asarray(F, int); U, iv = np.unique(V.round(4), axis=0, return_inverse=True); F = iv.reshape(-1)[F]; e = np.vstack([F[:, :2], F[:, 1:]]); L = connected_components(coo_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), shape=(len(U),)*2), directed=False)[1]; sh = [F[L[F[:, 0]] == l] for l in np.unique(L[F[:, 0]])]
    vol = [float(np.einsum('ij,ij->', U[s[:, 0]], np.cross(U[s[:, 1]], U[s[:, 2]]))/6) for s in sh]; pos = [(round(v, 2), U[s.ravel()].mean(0).round(1).tolist()) for v, s in zip(vol, sh) if v > 0]; neg = [(round(v, 2), U[s.ravel()].mean(0).round(1).tolist()) for v, s in zip(vol, sh) if v <= 0]      # 음수 = 속이 빈 곳
    P, N, W = sample(U, F)
    if box is not None: b = np.asarray(box, float).reshape(3, 2); k = np.all((P > b[:, 0]-1) & (P < b[:, 1]+1), 1); P, N, W = P[k], N[k], W[k]
    T = cKDTree(P); r = np.hypot(max(t, gap), .3); D = {1: np.full(len(P), np.inf), -1: np.full(len(P), np.inf)}
    for a in range(0, len(P), 20000):
        nb = T.query_ball_point(P[a:a+20000], r, workers=2); c = np.fromiter(map(len, nb), int, len(nb)); i = np.repeat(np.arange(a, a+len(nb)), c); j = np.concatenate([np.asarray(x, int) for x in nb]); k = np.einsum('ij,ij->i', N[i], N[j]) < -.9; i, j = i[k], j[k]; d = P[i]-P[j]; z = np.einsum('ij,ij->i', d, N[i]); k = np.linalg.norm(d-z[:, None]*N[i], axis=1) < .3; i, z = i[k], z[k]
        for s in (1, -1): q = z*s > 1e-3; np.minimum.at(D[s], i[q], z[q]*s)
    if box is not None: k = np.all((P > b[:, 0]) & (P < b[:, 1]), 1); D = {s: np.where(k, v, np.inf) for s, v in D.items()}
    g = lambda d, m: groups(P[d < m], W[d < m], d[d < m]); return dict(덩이=pos, 빈속=neg, 살=g(D[1], t), 틈=g(D[-1], gap))
def report(name, r): bad = len(r['덩이']) > 1 or bool(r['살']); print(name, '걸림' if bad else '통과', '| 덩이', len(r['덩이']), r['덩이'][:4] if len(r['덩이']) > 1 else '', '| 속 빈 곳', len(r['빈속']), r['빈속'][:4]); [print('   얇은 살', d) for d in r['살'][:12]]; [print('   좁은 틈 (알림만)', d) for d in r['틈'][:8]]; return bad
if __name__ == '__main__':
    import trimesh; sys.stdout.reconfigure(encoding='utf8'); o = dict(a.split('=') for a in sys.argv[1:] if '=' in a and not a.lower().endswith('.stl')); bad = False
    for f in [a for a in sys.argv[1:] if a.lower().endswith('.stl')]: m = trimesh.load(f); bad |= report(f, check(m.vertices, m.faces, float(o.get('t', .8)), float(o.get('gap', .4)), [float(x) for x in o['box'].split(':')] if 'box' in o else None))
    sys.exit(bad)
