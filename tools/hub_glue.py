"""허브-날개 접착 살의 당김·전단 (저장한 변위에서 다시 읽기). python glue.py <이름> <모양 pkl> [x0:x1:y0:y1:z0:z1]. 법선 = 가장 가까운 허브 면. 한 점 / 반지름 1, 2 mm 평균. 값 = C.S_BOND / hypot(당김 (누름은 0), 전단)"""
import sys, pickle, types, numpy as np; sys.path.insert(0, 'wg/tools'); import fea_grid as Q, fea_core as C
n, pk = sys.argv[1:3]; K = pickle.load(open(f'work/{pk}.pkl', 'rb')); D = pickle.load(open(f'work/pocket_{n}.pkl', 'rb')); g = types.SimpleNamespace(**D['g']); lo, hi = g.lo, g.lo+g.D*g.h
if len(sys.argv) > 3: v_ = [float(x) for x in sys.argv[3].split(':')]; lo, hi = np.maximum(lo, v_[::2]), np.minimum(hi, v_[1::2])
V, F = K['glue']; a = np.maximum(V.min(0), lo)+.01; b = np.minimum(V.max(0), hi)-.01; d = .25; ax = [np.arange(a[i]+d/2, b[i], d) for i in range(3)]; I = Q.inside(V, F, *ax); p = np.stack([ax[i][j] for i, j in enumerate(np.nonzero(I))], 1)
hp, hn, _ = Q.surf_samples(*K['hub'], .5); ds, j = C.cKDTree(hp).query(p, workers=2); ng = hn[j]; i, s = Q.Grid.locate(g, p); ok = np.abs(s).max(1) <= 1.001; p, ng, i, s = p[ok], ng[ok], i[ok], s[ok]; print('접착 mm3', round(len(ok)*d**3), '칸 안 점', round(ok.mean(), 3)); tr = C.cKDTree(p); rs = np.random.default_rng(0); q = rs.choice(len(p), min(len(p), 20000), False); NB = {r: tr.query_ball_point(p[q], r, workers=2) for r in (1., 2.)}
for v, U in D['U'].items():
    for c, u in zip(D['names'], U):
        T = np.empty((len(p), 3), np.float32)
        for k in range(0, len(p), 50000):
            w = slice(k, k+50000); B = np.einsum('ab,sbi->sai', C.C0, Q._B(Q.shp(s[w])[1]*2/g.h)); S = np.einsum('sai,si->sa', B, u[g.con[i[w]]].reshape(-1, 60))*C.E_PLA; M = np.empty((len(S), 3, 3), np.float32)
            for z, (x, y) in enumerate(C.VOI): M[..., x, y] = M[..., y, x] = S[..., z]
            T[w] = np.einsum('nij,nj->ni', M, ng[w])
        tn = (T*ng).sum(1); ts = T-tn[:, None]*ng; R = {0.: (tn[q], np.linalg.norm(ts[q], axis=1))}
        for r, nb in NB.items():
            t = np.empty((len(q), 2))
            for z, (a_, m_) in enumerate(zip(q, nb)): m = np.array(m_); m = m[ng[m]@ng[a_] > .76]; t[z] = tn[m].mean(), np.linalg.norm(ts[m].mean(0))
            R[r] = (t[:, 0], t[:, 1])
        E = {r: C.S_BOND/np.hypot(np.maximum(x, 0), y) for r, (x, y) in R.items()}; print(v, c, '| 전체 최저 점/1/2 mm', [round(float(E[r].min()), 2) for r in E], '| 2 mm 평균이 2.0 밑인 부피 몫', round(float((E[2.] < 2).mean()), 4)); L = []
        for z in E[1.].argsort():
            if all(np.linalg.norm(p[q[z]]-p[q[y]]) > 6 for y in L): L.append(z)
            if len(L) == 8: break
        fn_ = lambda n_: '앞' if n_[1] < -.7 else '뒤' if n_[1] > .7 else '위' if n_[2] > .7 else '아래' if n_[2] < -.7 else '옆 x-' if n_[0] < 0 else '옆 x+'      # 면 이름 = 허브 면이 보는 쪽
        gr = np.array([fn_(n_) for n_ in ng[q]])
        for f_ in np.unique(gr): z = np.where(gr == f_)[0]; z = z[E[1.][z].argmin()]; print('  면', f_, p[q[z]].round(1).tolist(), '|', ' / '.join(f'{E[r][z]:.2f} (수직 {R[r][0][z]:+.1f} 전단 {R[r][1][z]:.1f})' for r in (0., 1., 2.)))
        for z in L: print('  ', p[q[z]].round(1).tolist(), '법선', ng[q[z]].round(1).tolist(), '|', ' / '.join(f'{"점" if not r else f"{r:.0f} mm"} {E[r][z]:.2f} (수직 {R[r][0][z]:+.1f} 전단 {R[r][1][z]:.1f})' for r in E))
