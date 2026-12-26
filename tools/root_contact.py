"""날개 뿌리 옆힘 길 (12-25 독립 검사 L-1). 스파는 몸통에 안 붙어 옆으로 미끄러짐 -> 날개 옆힘은 (가) 안쪽으로: 뿌리 판이 몸통 옆벽 바깥면을 누름 (마주 보는 넓이 약 44 cm2)
(나) 바깥쪽으로: 핀 -> 턱 -> 받침 22 (옆벽 안쪽에 접착) -> 옆벽을 바깥으로 밀음. 둘 다 밀기만 함.
보 모델의 '스파-몸통 옆 고정' 을 빼고, 몸통 격자에서 잰 옆벽 무름 (자리마다 1 N) 을 넣어 닿음 힘을 풂 (밀기만 = NNLS). fea_body 가 씀."""
import numpy as np, fea_global as FG, legs2
from scipy.optimize import nnls
XE = (100., 182., 222., 252., 266., 301., 400.); XC = (160., 205., 240., 259., 285., 325.); XMAX, REL = __import__('make_v3').ROOT_REL; CON = __import__('make_v3').ROOT_CON; KJ, P0 = map(float, (__import__('os').environ.get('FEA_CLAMP') or '60,100').split(','))      # (12-25 밤: 핀 끝 압축 스프링 하나 안. 전: 700, 50) 클램프 턱 용수철 판 + 원뿔의 당김 단단함 N/mm 와 미리 조인 힘 N (추정: 2.2 mm 판, 원뿔 1:2, 고리 틈 0.35)
CLZ = tuple(map(float, (__import__('os').environ.get('FEA_CLZ') or '39,73.3').split(',')))      # 받침이 옆벽을 미는 높이
def patches(g, G, CP):      # [(이름, 쪽, 방향 d, 점 번호, 가운데)]
    import fea_grid as Q; P_, N_, _ = Q.surf_samples(*G['geo']['wingR'], 2.); k = (N_[:, 1] < -.9) & (P_[:, 1] < 53) ; T = __import__('scipy.spatial', fromlist=['x']).cKDTree(P_[k]); o = []
    for s in (1, -1):
        q = g.P*[1, s, 1]; ny = s*g.N[:, 1]; d, _ = T.query(q, distance_upper_bound=1.2); on = np.isfinite(d) & (ny > .9) & (q[:, 1] > 45); ib = np.digitize(q[:, 0], XE)-1
        for i, x in enumerate(XC):
            m = on & (ib == i); zc = np.average(q[m, 2], weights=g.W[m])
            for up in (0, 1): n = np.where(m & ((q[:, 2] > zc) == bool(up)))[0]; assert len(n) > 20; o.append((f'뿌리판 x{x:.0f} {"위" if up else "아래"}', s, -s, n, np.average(g.P[n], axis=0, weights=g.W[n])))
        n = np.where((ny < -.9) & (np.abs(q[:, 1]-CP['g1']) < .15) & (np.abs(q[:, 0]-CP['x']) < 11.7) & (q[:, 2] > CLZ[0]) & (q[:, 2] < CLZ[1]))[0]; assert len(n) > 50, len(n); o.append(('클램프', s, s, n, np.average(g.P[n], axis=0, weights=g.W[n])))
    return o
def pforce(g, p, f): n = p[3]; return g.fpoint(g.P[n], np.array([[0, p[2]*f, 0]])*g.W[n][:, None]/g.W[n].sum())
def flex(g, PT):      # 자리마다 1 N 을 넣고 그 단면 (x ±6 mm) 에 고르게 되받게 해서 잰, 옆벽이 단면 평균 (옮김 + 구름) 에 견줘 밀린 거리 mm/N. 넣기와 재기가 짝이라 대칭
    X = g.X; T = np.zeros((len(PT), 3*g.nn))
    for i, p in enumerate(PT):
        f = pforce(g, p, 1.); k = np.where(np.abs(X[:, 0]-p[4][0]) < 6)[0]; y, z = X[k, 1], X[k, 2]-43; m = len(k); H = np.zeros((2*m, 3)); H[:m, 0] = 1; H[:m, 2] = -z; H[m:, 1] = 1; H[m:, 2] = y
        q = H@np.linalg.solve(H.T@H, [f[:, 1].sum(), 0, (-(X[:, 2]-43)*f[:, 1]).sum()]); f[k, 1] -= q[:m]; f[k, 2] -= q[m:]; T[i] = f.ravel()
    import hashlib, fea_core as C; k_ = hashlib.sha1(); [k_.update(np.ascontiguousarray(q).tobytes()) for q in [g.Ee, g.tb, g.con, T]+([np.asarray(g.tbs)] if any(q != 1 for q in getattr(g, 'tbs', [])) else [])+[w for e in g.extra for w in e]+([g.mate.Ee, g.mate.con]+[np.asarray(w) for t in g.ties for w in t] if getattr(g, 'mate', None) is not None else [])]; fc = C.WORK/f'flex_{k_.hexdigest()[:16]}.npy'      # 도형·재료·받침이 바이트까지 같으면 앞서 잰 값을 씀
    if fc.exists(): A = np.load(fc); print('  옆벽 무름: 저장된 값', fc.name, A.diagonal().round(5).tolist()); return A
    nb = 30 if __import__('fea_grid').GPU else 6; A = np.vstack([g.solve(T[a:a+nb].reshape(-1, g.nn, 3)).reshape(-1, 3*g.nn)@T.T for a in range(0, len(PT), nb)])      # GPU 는 한 번에 (시간이 거의 같음)
    asy = np.abs(A-A.T).max()/np.abs(A).max(); A = (A+A.T)/2; w = np.linalg.eigvalsh(A); assert asy < 1e-3 and w[0] > 0, (asy, w[0]); print('  옆벽 무름 mm/N 대각', A.diagonal().round(5).tolist()); np.save(fc, A); return A
SLIP = __import__('os').environ.get('FEA_SPAR') == 'slip'      # 12-25: 스파가 날개 속에서 미끄러짐 (설명서는 날개에도 몸통에도 안 붙임). 뼈대 모델은 스파와 껍질이 마디를 같이 써서 스파가 양 날개를 묶음 → 가운데 토막의 당김 단단함을 없애 묶음을 풂 (굽힘은 그대로). 두 끝을 모두 봄
def beam(slip=None):
    f, _ = FG.model(); slip = SLIP if slip is None else slip
    if slip: f.el = [(a, b, dict(q, A=2e-4) if nm.startswith('안쪽 스파') and max(abs(f.X[a][1]), abs(f.X[b][1])) < 46 else q, m, nm) for a, b, q, m, nm in f.el]
    X = [np.array(x) for x in f.X]; f.X = X; w0, f1 = f.key[('w', 0)], f.key[('f', 266)]; pn = {f.key[('pin', s)] for s in (1, -1)}; f.sp = [(a, b, np.array([k[0], 1., k[2], *k[3:]]) if b == w0 else k*[1, 0, 1, 1, 1, 1] if b in pn and a == f1 else k) for a, b, k in f.sp]; f.build(); return f
def forces(D, k, SN=None):      # 경우 k 의 바깥 힘 + 관성힘 [(마디, 자리, F, M)]
    c = D['cases'][k]; inv = {v: q for q, v in D['key'].items()}; a0 = c['fn'] if 'fn' in c else lambda r: -(c['a']+np.cross(c['al'], np.asarray(r)-c['c'])); L = [(inv[n], r, F, m) for n, r, F, m in c['L']]
    for q, r, m in list(D['masses'])+list(c['extra']): L.append((q, np.array(r, float), m*a0(r), (0, 0, 0)))
    if SN:
        for p_ in SN['부분']:
            for i in (0, 1):
                for y in (1, -1): L.append((('f', (121, 284)[i]), np.array([FG.LEG[i][0], y*legs2.FY, SN.get('ZG', FG.ZG)+p_['c'][4]]), np.array([p_['c'][1], p_['c'][2]*(-1 if p_['거울'] else 1), 1.])*p_['Fz'][i], (0, 0, 0)))
        L.append((('f', 200), np.array([202.5, 0, 0]), SN['나머지'][0], SN['나머지'][1]))
    return L
_LAST = [None]*3
def _part(f, PT, L):      # 같은 하중 L 로 여러 번 부를 때 (틈·단단함 견줌) 뼈대 풀이는 한 번만
    if _LAST[0] is f and _LAST[1] is L: return _LAST[2]
    n = 6*len(f.X); nc = len(PT); R = np.zeros((n, nc+1)); near = lambda x: min((k for k in f.key if k[0] == 'f'), key=lambda k: abs(k[1]-x)); H = np.zeros((nc, n))
    def put(c, a, pos, F, Mo=(0, 0, 0)): i = 6*f.key[a]; R[i:i+3, c] += F; R[i+3:i+6, c] += np.asarray(Mo)+np.cross(np.asarray(pos)-f.X[f.key[a]], F)
    for q in L: put(nc, *q)
    for j, (nm, s, d, _, x) in enumerate(PT):
        a, b = near(x[0]), ('w', s*80)
        if nm == '클램프': a, b = ('f', 266), ('pin', s); x = np.array([266., x[1], f.X[f.key[b]][2]])
        put(j, a, x, np.array([0, d, 0.])); put(j, b, x, np.array([0, -d, 0.]))      # 몸통은 d 로, 날개는 반대로 밀림
        for nd, sg in ((b, 1), (a, -1)): i = 6*f.key[nd]; r = x-f.X[f.key[nd]]; H[j, i+1] += sg*d; H[j, i+3:i+6] += sg*d*np.cross(r, [0, 1., 0])
    fr = np.setdiff1d(np.arange(n), np.arange(6*f.key[('w', 0)], 6*f.key[('w', 0)]+6)); u = np.zeros((n, nc+1)); u[fr] = np.linalg.solve(f.K[np.ix_(fr, fr)], R[fr])
    _LAST[:] = [f, L, (R, H, u)]; return R, H, u
def solve(f, PT, A, L, kj=KJ, p0=P0, gap=0., rel=REL, xr=XMAX):
    """-> (연결 힘, 자리마다 미는 힘 N, 고정점 반력). gap = 뿌리 판과 옆벽의 처음 틈 mm, rel = x xr 뒤 비운 자리의 틈."""
    if np.ndim(gap) == 0: gap = gap+CON[1]*np.array([p[0] != '클램프' and p[4][0] < CON[0] for p in PT])      # x 252 앞 비움 (자리마다 틈을 주면 그대로 씀)
    nc = len(PT); R, H, u = _part(f, PT, L); B = -(H@u[:, :nc]); d0 = H@u[:, nc]; cl = np.array([p[0] == '클램프' for p in PT])
    M = (B+B.T)/2+A+np.diag(cl/kj); r = d0+np.where(cl, p0/kj, -gap-rel*np.array([p[0] != '클램프' and p[4][0] > xr for p in PT])); w = np.linalg.eigvalsh(M); assert w[0] > 0, w[0]; Lc = np.linalg.cholesky(M); N, _ = nnls(Lc.T, np.linalg.solve(Lc, r), maxiter=1000)
    solve.gap = M@N-r; assert solve.gap.min() > -1e-3, solve.gap.min()      # 자리마다 남은 틈 mm (0 = 닿음, 비운 자리는 처음 틈 포함)
    U = solve.U = u[:, nc]+u[:, :nc]@N; re = (f.K@U-R[:, nc]-R[:, :nc]@N); return f.links(U), N, float(np.abs(re[6*f.key[('w', 0)]:][:3]).max())
