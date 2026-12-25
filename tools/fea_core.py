"""구조 해석 핵심 (12-24): 10절점 사면체 유한요소, 선형. 풀이 = Intel PARDISO (pypardiso), 망 = fTetWild (pytetwild).
출력 벽을 정직하게: 적분점마다 겉면까지 깊이를 재어, 벽 줄 수 x 0.5 mm 안이면 PLA 100 %, 더 깊으면 채움의 약한 강성 (E = 0.3 rho^1.5 E_PLA, 추정).
CPU: 코어 2~7, 스레드 2, 낮은 우선순위. 만들어 둔 도형·망은 임시 폴더 (환경변수 FEA_WORK) 에."""
import os, sys, pathlib, math, time
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = os.environ.get('FEA_THREADS', '2')
sys.dont_write_bytecode = True
import psutil; _P = psutil.Process(); CORES = [int(c) for c in os.environ.get('FEA_CORES', '2,3,4,5').split(',')]; _P.cpu_affinity(CORES)      # 많아야 4 코어
if os.name == 'nt': _P.nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
import numpy as np, scipy.sparse as sp
if os.environ.get('FEA_MINFREE'):      # 12-25: 여유 메모리가 이 값 (GB) 밑으로 가면 스스로 멈춤 (다른 프로그램 보호)
    import threading
    def _guard(lim=float(os.environ['FEA_MINFREE'])*2**30):
        while True:
            if psutil.virtual_memory().available < lim: print('여유 메모리 부족 → 스스로 멈춤', flush=True); os._exit(77)
            time.sleep(.5)
    threading.Thread(target=_guard, daemon=True).start()
from scipy.spatial import cKDTree
ROOT = pathlib.Path(__file__).resolve().parent.parent; sys.path.insert(0, str(ROOT/'tools'))
WORK = pathlib.Path(os.environ.get('FEA_WORK') or pathlib.Path(__import__('tempfile').gettempdir())/'vtol_fea'); WORK.mkdir(parents=True, exist_ok=True)
if os.environ.get('FEA_PYLIB'): sys.path.insert(1, os.environ['FEA_PYLIB'])
E_PLA, NU, G0 = 3000., .35, 9.80665
S_IN, S_LAY, S_BOND, S_CF = 45., 20., 5., 200.      # MPa: 필라멘트 방향 / 층 사이 / 에폭시 / 카본관 (보고서 값)
core_E = lambda rho, E=E_PLA: .3*rho**1.5*E          # 채움 강성 (추정)
# 14점 5차 적분 (모두 양수)
def _quad():
    L, W = [], []
    for a, w in ((.31088591926330060980, .11268792571801585080), (.092735250310891226402, .073493043116361949544)):
        for i in range(4): l = [a]*4; l[i] = 1-3*a; L.append(l); W.append(w)
    a, w = .045503704125649649492, .042546020777081466438
    for i in range(4):
        for j in range(i+1, 4): l = [a]*4; l[i] = l[j] = .5-a; L.append(l); W.append(w)
    return np.array(L), np.array(W)
QL, QW = _quad(); ED = [(0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3)]
def shape(L): return np.concatenate([L*(2*L-1), np.stack([4*L[:, a]*L[:, b] for a, b in ED], 1)], 1)
def dshape(L):      # (q, 10, 4) = dN/dL
    d = np.zeros((len(L), 10, 4)); i = np.arange(4); d[:, i, i] = 4*L-1
    for k, (a, b) in enumerate(ED): d[:, 4+k, a] = 4*L[:, b]; d[:, 4+k, b] = 4*L[:, a]
    return d
def iso(E=1., nu=NU):
    C = np.zeros((6, 6)); C[:3, :3] = nu; C[[0, 1, 2], [0, 1, 2]] = 1-nu; C[[3, 4, 5], [3, 4, 5]] = (1-2*nu)/2; return C*E/((1+nu)*(1-2*nu))
C0 = iso(); VOI = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]      # 응력 차례 xx yy zz yz xz xy
def cf(ax, E1=70e3, E2=8e3, G=5e3, nu=.3):      # 카본관: 축 방향 ax 만 단단함
    S = np.zeros((6, 6)); E = [E2]*3; E[ax] = E1
    for i in range(3): S[i, i] = 1/E[i]
    for i in range(3):
        for j in range(3):
            if i != j: S[i, j] = -nu/max(E[i], E[j])
    for k, (i, j) in zip((3, 4, 5), ((1, 2), (0, 2), (0, 1))): S[k, k] = 1/(G if ax in (i, j) else E2/2.6)
    return np.linalg.inv(S)
def gmats(X, L):      # X (e, 4, 3) 곧은 변 -> dN/dx (e, q, 10, 3), 부피
    J = np.stack([X[:, 1]-X[:, 0], X[:, 2]-X[:, 0], X[:, 3]-X[:, 0]], 2); V = np.linalg.det(J)/6; Ji = np.linalg.inv(J); dL = np.concatenate([-Ji.sum(1, keepdims=True), Ji], 1)      # dL_i/dx
    return np.einsum('qni,eix->eqnx', dshape(L), dL), V
def Bmat(g):
    s = g.shape[:-2]; B = np.zeros(s+(6, 30)); x, y, z = g[..., 0], g[..., 1], g[..., 2]
    B[..., 0, 0::3] = x; B[..., 1, 1::3] = y; B[..., 2, 2::3] = z; B[..., 3, 1::3] = z; B[..., 3, 2::3] = y; B[..., 4, 0::3] = z; B[..., 4, 2::3] = x; B[..., 5, 0::3] = y; B[..., 5, 1::3] = x; return B
def clean(o):      # json 에 넣을 수 있게
    return {str(k): clean(v) for k, v in o.items()} if isinstance(o, dict) else [clean(v) for v in o] if isinstance(o, (list, tuple)) else o.tolist() if isinstance(o, np.ndarray) else o.item() if isinstance(o, np.generic) else o
class Mesh:
    def __init__(s, V, T):
        V = np.asarray(V, float); T = np.asarray(T, np.int64); d = np.linalg.det(V[T[:, 1:]]-V[T[:, :1]]); T = T[np.abs(d) > 1e-7]; d = d[np.abs(d) > 1e-7]; T[d < 0] = T[d < 0][:, [0, 2, 1, 3]]
        n, lab = sp.csgraph.connected_components(sp.coo_matrix((np.ones(3*len(T)), (np.repeat(T[:, 0], 3), T[:, 1:].ravel())), shape=(len(V),)*2), directed=False); big = np.bincount(lab[T[:, 0]]).argmax(); s.dropped = int((lab[T[:, 0]] != big).sum()); T = T[lab[T[:, 0]] == big]
        u, inv = np.unique(T, return_inverse=True); V = V[u]; T = inv.reshape(T.shape); e = np.sort(np.concatenate([T[:, list(q)] for q in ED]), 1); ue, ie = np.unique(e[:, 0]*len(V)+e[:, 1], return_inverse=True)
        mid = (V[ue//len(V)]+V[ue % len(V)])/2; s.nv = len(V); s.X = np.vstack([V, mid]); s.T = T; s.T10 = np.hstack([T, len(V)+ie.reshape(6, -1).T]); s.nn = len(s.X)
        F = np.concatenate([T[:, [1, 2, 3]], T[:, [0, 3, 2]], T[:, [0, 1, 3]], T[:, [0, 2, 1]]]); own = np.tile(np.arange(len(T)), 4); k = np.sort(F, 1); _, i, c = np.unique(k@np.array([len(V)**2, len(V), 1], dtype=object if len(V) > 2e6 else np.int64), return_index=True, return_counts=True); s.F = F[i[c == 1]]; s.Fe = own[i[c == 1]]
        a = np.cross(V[s.F[:, 1]]-V[s.F[:, 0]], V[s.F[:, 2]]-V[s.F[:, 0]]); s.Fa = np.linalg.norm(a, axis=1)/2; s.Fn = a/(2*s.Fa[:, None]+1e-30); s.Fc = V[s.F].mean(1)
        s.qx = np.einsum('qi,eix->eqx', QL, s.X[s.T]); s.vol = np.abs(np.linalg.det(V[T[:, 1:]]-V[T[:, :1]]))/6
        s.edge = (ue, len(V))
    def fnodes(s, f):      # 면 -> 6절점
        ue, n = s.edge; F = s.F[f]; q = [np.searchsorted(ue, np.sort(F[:, [a, b]], 1)@np.array([n, 1])) for a, b in ((0, 1), (1, 2), (2, 0))]; return np.column_stack([F]+[n+k for k in q])
    def depth(s, step=.6):      # 적분점에서 겉면까지 (가까운 겉면 점의 면까지 수직 거리)
        k = np.maximum(1, np.ceil(np.sqrt(2*s.Fa)/step)).astype(int); P, N = [], []
        for m in np.unique(k):
            f = np.where(k == m)[0]; ij = np.array([((3*i+1)/(3*m), (3*j+1)/(3*m)) for i in range(m) for j in range(m-i)]+[((3*i+2)/(3*m), (3*j+2)/(3*m)) for i in range(m-1) for j in range(m-1-i)]); A = s.X[s.F[f]]
            P.append((A[:, None, 0]+(A[:, 1]-A[:, 0])[:, None]*ij[None, :, :1]+(A[:, 2]-A[:, 0])[:, None]*ij[None, :, 1:]).reshape(-1, 3)); N.append(np.repeat(s.Fn[f], len(ij), 0))
        P, N = np.vstack(P), np.vstack(N); q = s.qx.reshape(-1, 3); d, i = cKDTree(P).query(q, k=4, workers=2); pd = np.abs(np.einsum('qkx,qkx->qk', q[:, None]-P[i], N[i])); return np.where(d < d[:, :1]+.8*step, pd, 1e9).min(1).reshape(s.qx.shape[:2])
def assemble(M, E, Cx=None, chunk=4000):
    """E (e, q) = 등방 강성 MPa. Cx = {번호: (마스크 (e,q), 6x6)} 다른 재료. 위 삼각만."""
    I, J, D = [], [], []; iu = np.triu_indices(30)
    for a in range(0, len(M.T), chunk):
        e = slice(a, a+chunk); g, V = gmats(M.X[M.T[e]], QL); B = Bmat(g); w = QW[None]*V[:, None]; ee = E[e].copy(); K = 0
        for mk, C in (Cx or []):
            m = mk[e]
            if m.any(): i, q = np.where(m); b = B[i, q]; k = np.einsum('kai,ab,kbj,k->kij', b, C, b, w[i, q], optimize=True); KK = np.zeros((len(V), 30, 30)); np.add.at(KK, i, k); K = K+KK; ee[m] = 0
        CB = np.einsum('ab,eqbj->eqaj', C0, B)*(w*ee)[..., None, None]; n = len(V); K = K+np.matmul(B.reshape(n, -1, 30).transpose(0, 2, 1), CB.reshape(n, -1, 30)); d = (M.T10[e][:, :, None]*3+np.arange(3)).reshape(n, 30); i, j = d[:, iu[0]], d[:, iu[1]]
        I.append(np.minimum(i, j).astype(np.int32).ravel()); J.append(np.maximum(i, j).astype(np.int32).ravel()); D.append(K[:, iu[0], iu[1]].ravel())
    N = 3*M.nn; A = sp.coo_matrix((np.concatenate(D), (np.concatenate(I), np.concatenate(J))), shape=(N, N)).tocsr(); A.sum_duplicates(); return A
class Solver:
    def __init__(s, A):      # A 위 삼각, 양정치
        from pypardiso import PyPardisoSolver
        while os.environ.get('FEA_WAIT') and psutil.virtual_memory().available < float(os.environ['FEA_WAIT'])*2**30: time.sleep(5)      # 분해 전에 메모리가 빌 때까지 쉼 (죽지 않고 이어 감)
        s.p = PyPardisoSolver(mtype=2); s.A = A.tocsr(); s.A.sort_indices(); s.p.factorize(s.A)
    def __call__(s, F): F = np.asfortranarray(F.reshape(len(F), -1)); x = s.p.solve(s.A, F).reshape(F.shape, order='A'); r = s.A@x+s.A.T@x-s.A.diagonal()[:, None]*x-F; s.res = float(np.linalg.norm(r)/np.linalg.norm(F)); assert s.res < 1e-6, s.res; return x
    def free(s): s.p.free_memory(everything=True)
def springs(M, A, nodes, k, dirs=None):      # 마디마다 바닥 스프링. k (n,) N/mm, dirs (n, 3) 이면 그 방향만
    nodes = np.asarray(nodes); k = np.broadcast_to(k, len(nodes)).astype(float); D = np.eye(3)[None]*k[:, None, None] if dirs is None else np.einsum('n,ni,nj->nij', k, dirs, dirs); i, j = np.triu_indices(3); r = (nodes[:, None]*3+i).ravel(); c = (nodes[:, None]*3+j).ravel()
    return A+sp.csr_matrix((D[:, i, j].ravel(), (r, c)), shape=A.shape)
def face_w(M, f):      # 면 f 의 고른 압력 -> 6절점 무게 (변 가운데 1/3 씩). (마디, 넓이몫)
    q = M.fnodes(f)[:, 3:]; w = np.bincount(q.ravel(), np.repeat(M.Fa[f]/3, 3), minlength=M.nn); n = np.where(w > 0)[0]; return n, w[n]
def body_w(M, rho): V = (M.vol[:, None]*QW)*rho; N = shape(QL); return np.bincount(M.T10.ravel(), np.einsum('eq,qn->en', V, N).ravel(), minlength=M.nn)
def wrench(M, n, w, F, Mo, o, normal=None):
    """마디 n (무게 w) 에 합힘 F, 점 o 둘레 합모멘트 Mo 가 되게 고르게 (무게 x 1차 함수) 퍼뜨린 힘. (nn, 3)"""
    r = M.X[n]-np.asarray(o, float); W = w[:, None]; H = np.zeros((len(n), 3, 6)); H[:, 0, 0] = H[:, 1, 1] = H[:, 2, 2] = 1; H[:, 0, 4] = r[:, 2]; H[:, 0, 5] = -r[:, 1]; H[:, 1, 3] = -r[:, 2]; H[:, 1, 5] = r[:, 0]; H[:, 2, 3] = r[:, 1]; H[:, 2, 4] = -r[:, 0]
    c = np.linalg.lstsq(np.einsum('nai,n,naj->ij', H, w, H), np.r_[F, Mo].astype(float), rcond=1e-9)[0]; f = np.zeros((M.nn, 3)); np.add.at(f, n, np.einsum('nai,i->na', H, c)*W); return f
def stress(M, u, E, Cx=None, chunk=20000):      # 적분점 응력 (e, q, 6)
    U = u.reshape(-1, 3); out = np.empty(M.qx.shape[:2]+(6,), np.float32)
    for a in range(0, len(M.T), chunk):
        e = slice(a, a+chunk); g, _ = gmats(M.X[M.T[e]], QL); H = np.einsum('eqnx,eny->eqxy', g, U[M.T10[e]]); ep = np.stack([H[..., 0, 0], H[..., 1, 1], H[..., 2, 2], H[..., 1, 2]+H[..., 2, 1], H[..., 0, 2]+H[..., 2, 0], H[..., 0, 1]+H[..., 1, 0]], -1); s = np.einsum('ab,eqb->eqa', C0, ep)*E[e][..., None]
        for mk, C in (Cx or []): m = mk[e]; s[m] = ep[m]@C.T
        out[e] = s
    return out
def measure(S, nL):
    """S (..., 6), nL = 층 법선 (3,) -> (층 안 가장 큰 주응력 |.|, 층 사이 (당김+전단) 주응력). MPa"""
    n = np.asarray(nL, float); n = n/np.linalg.norm(n); a = np.cross(n, [1, 0, 0] if abs(n[0]) < .9 else [0, 1, 0]); a /= np.linalg.norm(a); b = np.cross(n, a)
    T = np.empty(S.shape[:-1]+(3, 3), S.dtype)
    for k, (i, j) in enumerate(VOI): T[..., i, j] = T[..., j, i] = S[..., k]
    q = lambda x, y: np.einsum('...ij,i,j->...', T, x, y); aa, bb, ab, nn, na, nb = q(a, a), q(b, b), q(a, b), q(n, n), q(n, a), q(n, b); m = (aa+bb)/2; r = np.hypot((aa-bb)/2, ab); return np.maximum(np.abs(m+r), np.abs(m-r)), nn/2+np.hypot(nn/2, np.hypot(na, nb))
def remesh(V, F, h, feat=25., dev=.08, smooth=True):      # 겉면 삼각형을 고르게 (pymeshlab)
    import pymeshlab as ml; ms = ml.MeshSet(); ms.add_mesh(ml.Mesh(np.asarray(V, float), np.asarray(F))); ms.meshing_isotropic_explicit_remeshing(iterations=6, targetlen=ml.PureValue(h), featuredeg=feat, checksurfdist=True, maxsurfdist=ml.PureValue(dev), smoothflag=smooth, reprojectflag=smooth); m = ms.current_mesh(); return m.vertex_matrix(), m.face_matrix()
def mesh(name, V=None, F=None, h=3.0, eps=.1, how='tetgen', iters=20, force=False):
    """겉면 (V, F) -> 사면체. h = 목표 변 mm. how = 'tetgen' (고른 겉면 + TetGen, 빠름) / 'wild' (fTetWild, 겉면이 지저분해도 됨. eps = 벗어나도 되는 거리 mm)"""
    import types; f = WORK/f'mesh_{name}_{h}.npz'
    if f.exists() and not force: d = np.load(f); return Mesh(d['v'], d['t'])
    t0 = time.time()
    if how == 'tetgen':
        import subprocess; v = None; fi, fo = WORK/f'_in_{name}_{h}.npz', WORK/f'_out_{name}_{h}.npz'      # TetGen 이 멈출 때가 있어 따로 돌리고 시간 제한
        for q, sm in ((1, 0), (1, 1), (.93, 0), (.93, 1), (1.08, 0), (.85, 0)):
            np.savez(fi, V=V, F=F, h=h*q, sm=sm); fo.unlink(missing_ok=True)
            try: subprocess.run([sys.executable, __file__, str(fi), str(fo)], timeout=90, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, cwd=WORK)
            except subprocess.TimeoutExpired: pass
            if fo.exists(): d = np.load(fo); v, t = d['v'], d['t']; d.close(); fo.unlink(); break
            print('  망 다시', name, q, sm, flush=True)
        fi.unlink(missing_ok=True)
        if v is None: raise RuntimeError(name)
    else:
        sys.modules.setdefault('pytetwild._accessor', types.ModuleType('pytetwild._accessor')); import pytetwild; os.chdir(WORK); D = float(np.linalg.norm(np.ptp(V, 0)))
        v, t = pytetwild.tetrahedralize(np.array(V, float, order='C'), np.array(F, np.int32, order='C'), edge_length_abs=h, epsilon=eps/D, stop_energy=20., num_opt_iter=iters, num_threads=2, quiet=True)[:2]
    _P.cpu_affinity(CORES); np.savez(f, v=v, t=t); M = Mesh(v, t); print(f'망 {name}: 사면체 {len(M.T)}, 마디 {M.nn}, 버린 조각 {M.dropped}, 부피 {M.vol.sum():.0f} mm3, {time.time()-t0:.0f}s', flush=True); return M
if __name__ == '__main__':      # TetGen 한 번 (mesh 가 부름)
    import types; sys.modules.setdefault('pyvista', types.ModuleType('pyvista')); import tetgen; d = np.load(sys.argv[1]); a, b = remesh(d['V'], d['F'], float(d['h']), smooth=bool(d['sm'])); v, t = tetgen.TetGen(a, b).tetrahedralize(plc=True, quality=True, minratio=1.6, mindihedral=8, quiet=True)[:2]; np.savez(sys.argv[2], v=v, t=t)
# ---- 12-24 밤 착지 경우 (fea_global, fea_local 다리, fea_body 가 같이 씀): 이름 -> (땅 반력 합 / 무게, 앞뒤 마찰, 옆 마찰, 발, 눌린 높이 mm, 짐 kg)
#   앞뒤 마찰 + = 땅이 뒤로 끎. 발: 4 = 네 발, 1 = 앞 오른쪽 한 발, S = 앞발은 앞으로·뒷발은 뒤로 (벌어짐)
PAY = .32+.034      # 짐 320 g + 짐판·나사 34 g
LAND = {'네 발 15.6 g 곧게 + 짐': (15.6, 0., 0., '4', 25., PAY)}
for _p, _n in ((0., ''), (PAY, ' + 짐')): LAND.update({'네 발 15.6 g + 뒤로 끌림 0.4'+_n: (15.6, .4, 0., '4', 25., _p), '네 발 15.6 g + 앞으로 끌림 0.4'+_n: (15.6, -.4, 0., '4', 25., _p), '네 발 15.6 g + 발 벌어짐 0.4'+_n: (15.6, .4, 0., 'S', 25., _p), '한 발 3 g + 옆 끌림 0.4'+_n: (3., 0., .4, '1', 25., _p)})
LAND['네 발 15.6 g + 옆 끌림 0.4 + 짐'] = (15.6, 0., .4, '4', 25., PAY)
REAL = {'참고 5 km/h 마찰 0.7 뒤로 (10.6 g) + 짐': (10.6, .7, 0., '4', 8., PAY), '참고 5 km/h 마찰 0.7 앞으로 (10.6 g) + 짐': (10.6, -.7, 0., '4', 8., PAY), '참고 5 km/h 마찰 0.7 옆으로 (10.6 g) + 짐': (10.6, 0., .7, '4', 8., PAY), '참고 한 발 먼저 3.1 g 마찰 0.7 앞으로 + 짐': (3.1, -.7, 0., '1', 8., PAY), '참고 한 발 먼저 3.1 g 마찰 0.7 옆 + 짐': (3.1, 0., .7, '1', 8., PAY)}      # 실제 떨어짐 계산 (drop_tilt: 5 km/h) 에서 온 힘. 마른 콘크리트에 고무처럼 붙잡힐 때. 목표 1.2 (기준 1.5 / 2 는 위 LAND)
def landfeet(c): return [(i, s) for i in (0, 1) for s in (1, -1) if c[3] in '4S' or (i == 0 and s == 1)]
def landmx(c, i): return -c[1] if c[3] == 'S' and i == 0 else c[1]
