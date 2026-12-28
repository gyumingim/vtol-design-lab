"""몸통 껍질·덮개를 얇은 판으로 푼 것 (B12 = B1+B2 붙인 것, B3 CR HA HB) -> out/skin_fe.json.  python skin_fe.py 부품 [칸 mm]
겉면을 x 와 둘레로 나눈 삼각형 판. 두께와 구멍은 진짜 부품 (out/*.npz) 을 겉에서 찔러 잰 값이고 세 꼭짓점과 가운데 가운데 가장 얇은 값을 씀 (폭 1 mm 살대는 안 셈: 안전한 쪽. 뒤덮개와 배터리 뚜껑의 살대는 진짜 높이로 넣음).
하중: 100 km/h 에서 Cp 1.5 (몸통 B12 는 1.0, 빨림과 눌림), 손가락 1 kg 을 곳곳에 (다른 부품 밑에 든 혀는 뺌), 착지 7.5 g (제 무게 + 껍질에 붙은 전장), 착지 때 안장이 휘어 껍질 옆을 밀어 올림.
잡음: B1·B2 는 옆판 밑변과 블록 (B2 는 뿌리 리브도), 덮개·뚜껑·B3 는 나사. B12 는 덮개 나사 자리의 좌우만 덮개가 잡아 줌 (덮개를 뺀 것도 풂). 뒤 끝은 B3 가 위아래·좌우를 잡음. 덮개가 앉는 턱과 혀는 한쪽으로만 막음 (받는 쪽은 안 휜다고 봄).
세기: PLA 20 MPa, 층 사이 (x 방향) 당김 11.4 MPa 가정. 나사 둘레 5 mm 와 손가락 자리는 다 셈 (나사 둘레 6.5 만 뺌). 응력 = 겉면 4 mm2 평균 (2.0 mm 네모와 같은 넓이), 칸하나 = 평균 안 한 값"""
import sys, time, datetime, scipy.sparse as sp, scipy.sparse.linalg as sl; from body_lib import *; import body as BO, walls as W; from cover_fe import dkt, E, nu
BAR = HOOP['bar_x'] if 'bar_x' in HOOP else json.load(open(HERE/'params.json', encoding='utf8'))['legs']['hoop']['bar_x']; YP = IF['keel']['y']
_e = 109.2; _L = BO.B.get('lids', {}); RIB = dict(CR=((-31.5, 1), (31.5, 1), (60., 1)), HB=tuple(sorted({(-12., 1), (12., 1)} | {(float(q[0]), 1) for q in _L.get('HB', {}).get('ribs', [])})), HA=tuple((float(q[0]), 1) for q in _L.get('HA', {}).get('ribs', [])), CF=((-50., 1), (50., 1), (-31.5, 1), (31.5, 1)), B12=tuple((y*k, t) for k in (1, -1) for y, t in ((_e, 1), (_e, 0), (103.4, 1), (80., 0), (56., 0))))      # 살대와 옆 끝 테를 진짜로 넣는 자리 (y, 1 위 / 0 아래): 그 y 에 점 줄을 맞춤 (폭 1.0)
def sections(xs, h, ribs=()):
    """x 마다 겉면 한 바퀴를 같은 간격 n 점으로. 가운데 (0, zc) 에서 본 각도로 찾음"""
    a = np.linspace(0, 2*np.pi, 721)[:-1]; o = []; L = 0
    for x in xs:
        fc = CACHE/f'ring{RT}_{x:.3f}.npy'
        if fc.exists(): q = np.load(fc); o.append(q); L = max(L, np.linalg.norm(np.diff(np.r_[q, q[:1]], axis=0), axis=1).sum()); continue
        zt, zb = zskin(x, 0.), zskin(x, 0., False); zc = (zt+zb)/2; lo, hi = np.zeros(720), np.full(720, 140.)
        r = np.linspace(2, 135, 134); P = np.stack([np.full((720, 134), x), np.sin(a)[:, None]*r, zc+np.cos(a)[:, None]*r], -1); f = evalf(F, P.reshape(-1, 3)).reshape(720, 134) <= 0; k = np.where(f.any(1), 133-np.argmax(f[:, ::-1], 1), 0); lo, hi = r[k], r[np.minimum(k+1, 133)]
        for _ in range(9): m = (lo+hi)/2; g = F(np.c_[np.full(720, x), np.sin(a)*m, zc+np.cos(a)*m]) <= 0; lo, hi = np.where(g, m, lo), np.where(g, hi, m)
        q = np.c_[np.full(720, x), np.sin(a)*lo, zc+np.cos(a)*lo]; np.save(fc, q); o.append(q); L = max(L, np.linalg.norm(np.diff(np.r_[q, q[:1]], axis=0), axis=1).sum())
    n = int(np.ceil(L/h/2))*2; R = []; w_ = int(np.argmax([np.abs(q[:, 1]).max() for q in o]))
    for q in [o[w_], *o]:      # 넓은 자리에서 점 줄 번호를 정함
        q = np.r_[q, q[:1]]; s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1))]; k = [(0, 0.), (n, s[-1])]
        for y0, top in ribs:
            y = y0*min(1., (np.abs(q[:, 1]).max()-1.)/max(abs(v[0]) for v in ribs)); a = np.arange(0, 361) if y > 0 else np.arange(720, 359, -1); a = a if top else a[::-1]; b = max(1, np.argmax(np.abs(q[a, 1])*(np.sign(q[a, 1]) == np.sign(y)) >= abs(y))); u, v = a[b-1], a[b]; sy = s[u]+(s[v]-s[u])*(y-q[u, 1])/(q[v, 1]-q[u, 1]); k.append((IDX.setdefault((n, y0, top), int(round(sy/s[-1]*n))), sy))
        k = np.array(sorted(k)); t = np.interp(np.arange(n), k[:, 0], k[:, 1]); R.append(np.c_[np.full(n, q[0, 0]), np.interp(t, s, q[:, 1]), np.interp(t, s, q[:, 2])])
    return np.array(R[1:])
TAG = sys.argv[3] if len(sys.argv) > 3 and 'skin_fe' in sys.argv[0] else ''      # 시험 모양: out/부품_TAG.npz
def part(n): return load('B1')+load('B2') if n == 'B12' else load(n+('_'+TAG if TAG else ''))
XR = dict(CF=[(k[0], 1.2) for k in json.load(open(HERE/'params.json', encoding='utf8'))['body']['cross_cf']['at']]); XR['CF'] = sorted(set(XR['CF']))      # 45도로 누운 가로 살대 (x, 두께)
class Slab:      # x 40 mm 토막마다 근처 세모만 봄 (빠르게)
    def __init__(s, m): s.m = W.Ray(m); s.k = {}
    def walls(s, p, d):
        k = int(p[0]//40)
        if k not in s.k: q = object.__new__(W.Ray); R_ = s.m; x = R_.c[:, 0]; r = np.sqrt(R_.r2); i = (x+r > k*40-25) & (x-r < k*40+65); [setattr(q, a, getattr(R_, a)[i]) for a in ('a', 'e1', 'e2', 'c', 'r2', 'c2')]; s.k[k] = q
        return s.k[k].walls(p, d)
RT = ''      # 겉모양 F 를 바꿔 쓸 때 (B3: body.ridge_f) 저장 이름
ALL = False      # 잘라 낸 자리 풀이 (sub_fe.py): 떨어진 조각도 둠
IDX = {}; BLK = [((k[2:] or [k[0]])[0], k[1]) for k in json.load(open(HERE/'params.json', encoding='utf8'))['body']['cross_cf']['at'] if [(k[2:] or [k[0]])[0], k[1]*94] in [[a, b] for a, b in BO.B['cover_screws']]]
HALF = lambda T: np.where(T > 3.3, .5, T/2)      # 겉에서 점까지 깊이. 두꺼운 나사 자리 (3.3 mm 넘음; 어깨 띠의 가장 두꺼운 살 3.2 는 얇은 판으로 봄) 는 얇은 판과 같은 높이에 점을 둠: 판은 단단한 덩어리 옆면에 제 높이 그대로 붙음 (가운데에 두면 판이 비스듬히 꺾여 가짜 응력이 생김)
def grid(n, h):
    m = part(n); b = m.bounding_box(); xs = np.arange(b[0]+.4, b[3]-.3, h); xs = xs[(xs > (-37.6 if n in ('B1', 'B12') else -99))]; xi = {}
    for x_, t_ in XR.get(n, ()): i = int(np.abs(xs-(x_-.65)).argmin()); xs[i] = x_-.65; xi[i] = t_      # 깊이 d 에서 살대 가운데 x = x_-1.15+d
    G_ = sections(xs, h, RIB.get(n, ())); N = G_.shape; P = G_.reshape(-1, 3); g = np.stack([F(P+d)-F(P-d) for d in np.eye(3)*.2], 1); g /= np.linalg.norm(g, axis=1, keepdims=True); ry = Slab(m)
    def hit(p, d, ray=ry): w = [k for k in ray.walls(tuple(p+2.*d), tuple(-d)) if k[1] > 1.4]; return w
    near = lambda p: n in ('B1', 'B12') and abs(p[0]-BAR[0]) < 26 and p[2] < 60      # 가로관 홈: 껍질이 안으로 들어간 곳
    T, D = np.zeros(len(P)), np.zeros(len(P))
    def one(p, d):
        w = hit(p, d)
        w = [k for k in w if k[0]-2 < (14 if near(p) else 2.5)]      # 덮개 턱의 얇은 부리가 먼저 맞는 자리가 있어 (0.3 mm) 첫 벽이 아니라 가장 두꺼운 벽
        if not w: return 0., 0.
        k = max(w, key=lambda k: k[1]-max(k[0], 0)) if not near(p) else w[0]; return k[1]-max(k[0], 0), k[0]-2
    for i in range(len(P)): T[i], D[i] = one(P[i], g[i])
    nx, na = N[:2]; tri = []; th = []; rb = {}
    for y in RIB.get(n, ()):
        for i in range(nx):
            k = i*na+IDX[(na, *y)] % na; d_ = g[k]*[1, 0, 1]; d_ /= np.linalg.norm(d_); T[k] = one(P[k], d_)[0]
            e1 = e2 = 1.5; s_ = np.sign(y[0])      # 살대 양옆을 재는 거리. 뿌리 리브 앞 이음 살은 폭이 rib_lead[2] 라 안쪽은 더 멀리 (1.5 면 살 안이라 살대로 안 세었음)
            if n == 'B12' and abs(abs(y[0])-103.4) < .1 and P[k, 0] < BO.B['rib_x'][0]+BO.B['rib_lead'][3]+.5: e1 = BO.B['rib_lead'][2]+.4
            q1, q2 = one(P[k]-[0, s_*e1, 0], d_)[0], one(P[k]+[0, s_*e2, 0], d_)[0]
            if abs(P[k, 1]-y[0]) < .3 and T[k] > 1.5 and q1 < T[k]-.5 and q2 < T[k]-.5: rb[i, y] = (k, min(T[k], 9.)-1., d_); T[k] = max(1., min(q1, q2))      # 살대 높이. 점은 껍질에 둠
    V = P-g*(D+HALF(T))[:, None]; ok = T > .3; xb = {}
    for i, t_ in xi.items():
        for j in range(na):
            k = i*na+j
            if g[k][2] < .3 or not ok[k] or V[k][2] < 66: continue
            d_ = g[k]-[1., 0, 0]; d_ /= np.linalg.norm(d_); q = one(V[k]+d_*.69, d_)[0]
            if q > 3.: xb[i, j] = (k, min(q, 12.)-.7, d_, t_)
    for i in range(nx-1):
        for j in range(na):
            q = [i*na+j, (i+1)*na+j, (i+1)*na+(j+1) % na, i*na+(j+1) % na]
            for t in (((q[0], q[1], q[2]), (q[0], q[2], q[3])) if (i+j) % 2 else ((q[0], q[1], q[3]), (q[1], q[2], q[3]))):
                if ok[list(t)].all():
                    c = P[list(t)].mean(0); d = g[list(t)].mean(0); d /= np.linalg.norm(d); tc, _ = one(c, d)
                    if tc > .3: tri.append(t); th.append(tc if n == 'CF' and any(-8.2 < c[0]-sx < 4.2 and 78 < a_*c[1] < 94 for sx, a_ in BLK) else min([tc]+[T[q_] if T[q_] > .7*tc else max(T[q_], one(P[q_]+.35*(c-P[q_]), d)[0]) for q_ in t]))      # 가로 살대 끝의 45도로 두꺼워지는 덩어리는 가운데 두께 (꼭짓점 최솟값은 첫 칸을 통째로 1.4 로 보게 됨)
    tri = np.array(tri); th = np.array(th)
    from scipy.sparse.csgraph import connected_components as cc; A = sp.coo_matrix((np.ones(2*len(tri)), (np.r_[tri[:, 0], tri[:, 0]], np.r_[tri[:, 1], tri[:, 2]])), (len(P), len(P))); l = cc(A, False)[1]; k = l[tri[:, 0]]; keep = (k == np.bincount(k).argmax()) | ALL; print(n, '삼각형', len(tri), '떨어진 조각에서 버림', int((~keep).sum())); tri, th = tri[keep], th[keep]
    ex = []; et = []; V = list(V); lo = {}
    for (i, y), (k, q, d_) in rb.items(): lo[i, y] = (len(V), len(V)+1); V += [V[k]-d_*(.5+q/2), V[k]-d_*(.5+q)]
    used = set(tri.ravel().tolist())
    for (i, y), (k, q, d_) in rb.items():
        if (i+1, y) in rb and k in used and rb[i+1, y][0] in used:
            a, b = (k, *lo[i, y]), (rb[i+1, y][0], *lo[i+1, y])
            rl = BO.B['rib_lead']; w_ = rl[2]-.2 if n == 'B12' and abs(abs(y[0])-103.4) < .1 and V[k][0] < BO.B['rib_x'][0]+6 else 1.      # 살대 폭. 뿌리 리브 앞 이음 살: B2 를 실제로 잘라 재면 깊이 9 까지 다 2.0~2.2 이고 x 202 부터 1.0 (12-28 잼)
            for c in (0, 1): w2 = w_; ex += [(a[c], b[c], b[c+1]), (a[c], b[c+1], a[c+1])]; et += [w2, w2]
    for (i, j), (k, q, d_, t_) in xb.items(): lo['x', i, j] = (len(V), len(V)+1); V += [V[k]-d_*q/2, V[k]-d_*q]
    for (i, j), (k, q, d_, t_) in xb.items():
        k2 = (i, (j+1) % na)
        if k2 in xb and k in used and xb[k2][0] in used:
            a, b = (k, *lo['x', i, j]), (xb[k2][0], *lo[('x', *k2)])
            for c in (0, 1): ex += [(a[c], b[c], b[c+1]), (a[c], b[c+1], a[c+1])]; et += [t_, t_]
    print('  살대 점', len(rb), '가로', len(xb), {round(float(xs[i])): (lambda v: (len(v), round(float(np.min(v)), 1), round(float(np.max(v)), 1)) if v else 0)([q[1] for c, q in xb.items() if c[0] == i]) for i in xi}, '살대 삼각형', len(ex), '높이', sorted({round(float(q), 1) for _, q, _ in rb.values()})[-3:]); ns = len(tri); V = np.array(V); m_ = len(V)-len(g); g = np.r_[g, np.zeros((m_, 3))]; T = np.r_[T, np.zeros(m_)]
    if ex: tri = np.r_[tri, ex]; th = np.r_[th, et]
    u, inv = np.unique(tri, return_inverse=True); return V[u], inv.reshape(-1, 3), th, g[u], T[u], ns
class Shell:
    def __init__(s, V, tri, th):
        s.V, s.T, s.th = V, tri, th; n = len(V); I, J, S, s.d = [], [], [], []; s.A = np.zeros(len(tri)); s.n = np.zeros((len(tri), 3)); im, ib = [0, 1, 6, 7, 12, 13], [2, 3, 4, 8, 9, 10, 14, 15, 16]; s.im, s.ib = im, ib
        for e, (t, tt) in enumerate(zip(tri, th)):
            q = V[t]; ez = np.cross(q[1]-q[0], q[2]-q[0]); A = np.linalg.norm(ez)/2; ez /= 2*A; ex = np.array([1., 0, 0])-ez[0]*ez; ex = ex/np.linalg.norm(ex) if np.linalg.norm(ex) > .1 else np.array([0, 1., 0])-ez[1]*ez; ex /= np.linalg.norm(ex); ey = np.cross(ez, ex); R = np.array([ex, ey, ez]); X = (q-q[0])@R[:2].T      # 요소의 x = 인쇄 위쪽 (+x)
            b = np.array([X[1, 1]-X[2, 1], X[2, 1]-X[0, 1], X[0, 1]-X[1, 1]])/2/A; c = np.array([X[2, 0]-X[1, 0], X[0, 0]-X[2, 0], X[1, 0]-X[0, 0]])/2/A; B = np.zeros((3, 6)); B[0, ::2] = b; B[1, 1::2] = c; B[2, ::2] = c; B[2, 1::2] = b; D = E/(1-nu**2)*np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1-nu)/2]]); Kb, Bb, _ = dkt(X, tt); K = np.zeros((18, 18)); K[np.ix_(im, im)] += B.T@D@B*A*tt; K[np.ix_(ib, ib)] += Kb; K[[5, 11, 17], [5, 11, 17]] += E*tt*A*1e-4
            Q = np.kron(np.eye(6), R); K = Q.T@K@Q; ed = (6*t[:, None]+np.arange(6)).ravel(); I.append(np.repeat(ed, 18)); J.append(np.tile(ed, 18)); S.append(K.ravel()); s.d.append((ed, Q, B, Bb)); s.A[e] = A; s.n[e] = ez
        s.K = sp.csc_matrix((np.concatenate(S), (np.concatenate(I), np.concatenate(J))), (6*n, 6*n)); s.D = D; s.lu = {}
    def solve(s, f, fix, con, pre=None):
        """한쪽으로만 막는 점: 그 점들끼리의 무름 행렬 A 를 한 번 만들고, 미는 힘 q >= 0, 틈 >= 0 을 nnls 로 정확히 풂"""
        from scipy.optimize import nnls; from scipy.linalg import cholesky, solve_triangular; n = len(s.V); k = fix.tobytes()
        if k not in s.lu:
            s.lu.clear()      # 메모리: 분해는 하나만 둠
            kd = np.zeros(6*n); kd[fix] = 1e5; lu = sl.splu(s.K+sp.diags(kd).tocsc()); c = np.setdiff1d(6*np.flatnonzero(con)+2, fix); g = con[c//6]; A = np.zeros((len(c),)*2)
            for a in range(0, len(c), 100): b = np.arange(a, min(a+100, len(c))); e = np.zeros((6*n, len(b))); e[c[b], b-a] = g[b]; A[:, b] = g[:, None]*lu.solve(e)[c]
            s.lu[k] = (lu, c, g, cholesky((A+A.T)/2+1e-4*np.eye(len(c)), lower=True) if len(c) else None)      # 1e-4 mm/N = 받는 쪽의 무름
        lu, c, g, L = s.lu[k]; f = f.copy()
        if pre is not None: f[pre[0]] += 1e5*pre[1]
        U = lu.solve(f); s.ch = 0; it = 0
        if len(c): q = nnls(L.T, solve_triangular(L, g*U[c], lower=True), maxiter=20*len(c))[0]; f[c] -= g*q; U = lu.solve(f); s.ch = int((g*U[c] > 2e-4*np.maximum(q, 1)+1e-5).sum()); it = int((q > 0).sum())
        if not hasattr(s, 'M'):
            D = s.D; s.M = np.zeros((len(s.T), 2, 3, 18))
            for e, (ed, Q, B, Bb) in enumerate(s.d): s.M[e, 0] = D@B@Q[s.im]; s.M[e, 1] = D@Bb@Q[s.ib]*s.th[e]/2
            s.ed = np.array([d[0] for d in s.d]); from scipy.spatial import cKDTree; c = s.V[s.T].mean(1); p = cKDTree(c).query_ball_point(c, 1.13)      # 둘레 넓이 4 mm2 (2.0 mm 네모와 같은 넓이) 평균
            a, b = np.repeat(np.arange(len(p)), [len(q) for q in p]), np.concatenate(p).astype(int); m = (s.n[a]*s.n[b]).sum(1) > .8; w = sp.csr_matrix((s.A[b][m], (a[m], b[m])), (len(p),)*2); s.W = sp.diags(1/np.asarray(w.sum(1)).ravel())@w
        q = np.einsum('ekij,ej->eki', s.M, U[s.ed]); sf = np.stack([q[:, 0]+q[:, 1], q[:, 0]-q[:, 1]], 1)
        pr = lambda z: np.stack([((z[..., 0]+z[..., 1])/2+np.hypot((z[..., 0]-z[..., 1])/2, z[..., 2])).max(1), z[..., 0].max(1)], 1)
        s.cell = pr(sf); return U, pr((s.W@sf.reshape(len(sf), 6)).reshape(-1, 2, 3)), it
def run(n, h):
    t0 = time.time(); key = f'_skin13a_{n}{TAG}_{h:g}_{part(n).volume():.2f}.npz'; pz = OUT/key
    if not pz.exists(): np.savez(pz, **dict(zip('VTtgns', grid(n, h))))
    z_ = np.load(pz); V, T, th, g, Tn = (z_[k] for k in 'VTtgn'); ns = int(z_['s']); S = Shell(V, T, th); print(n, h, len(V), '점', len(T), '삼각형', '두께', np.percentile(th, [1, 10, 50, 90]).round(2), f'{time.time()-t0:.0f} s', flush=True); nn = len(V); con = np.zeros(nn); scr = []
    sc = BO.bodyscrews()
    if n in ('B1', 'B2', 'B12'): fix = (np.abs(np.abs(V[:, 1])-YP) < max(1.6, h*.55)) & (V[:, 2] < 66) & (V[:, 0] < 334)
    if n in ('B2', 'B12'): fix |= (np.abs(V[:, 1]) > 102.5) & (V[:, 0] > 194) & (V[:, 0] < 298)
    if n == 'CR': scr = [(s.x, s.y, s.z) for s in sc if s.x > BO.S2]
    if n == 'CF': scr = [(s.x, s.y, s.z) for s in sc if s.x < BO.S2]
    if n in ('HB', 'HA'): s = BO.hb_screw() if n == 'HB' else BO.ha_screw(); scr = [(s.x, s.y, s.z)]
    if n == 'B3': x, y, z = BO.tail_screw(); scr = [(x, y, z), (x, -y, z)]
    if scr: scr = np.array(scr); fix = (np.linalg.norm(V[:, None]-scr[None], axis=2) < max(5., h*1.5)).any(1); cnt = [int((np.linalg.norm(V-q, axis=1) < (6. if n in ('CR', 'CF') else 5.)).sum()) for q in scr]; fix |= (np.linalg.norm(V[:, None]-scr[None], axis=2) < (6. if n in ('CR', 'CF') else 5.)).any(1); print('  나사마다 잡은 점', cnt, scr.round(0).tolist()); assert min(cnt) >= 2, '나사 자리에 점이 없음'
    rec = dict(CR=['B2', 'CF'], CF=['B1'], HB=['CF', 'CR'], HA=['CR', 'CF', 'B2', 'B1'], B3=['B2']).get(n, [])
    for r in rec:      # 받는 쪽이 바로 밑에 있으면 안으로 못 감, 바로 위에 있으면 밖으로 못 감 (위쪽 면은 z, 밑면은 거꾸로)
        ry = Slab(load(r))
        for i in range(nn):
            if fix[i] or Tn[i] == 0: continue
            for a, b in ry.walls(tuple(V[i]+3*g[i]), tuple(-g[i])):
                if 0 < a-(3+Tn[i]-HALF(Tn[i])) < .7: con[i] = -np.sign(g[i][2])
                elif 0 < (3-HALF(Tn[i]))-b < .7: con[i] = np.sign(g[i][2])
    con[np.abs(g[:, 2]) < .3] = 0; fix &= Tn > 0; fx = np.array([6*i+a for i in np.flatnonzero(fix) for a in (0, 1, 2)]); fx = np.r_[fx, np.array([6*i+a for i in np.flatnonzero((V[:, 0] > 373) & (np.abs(V[:, 1]) < 40) & ~fix) for a in (1, 2)], int)] if n == 'B12' else fx; tie = np.flatnonzero((np.linalg.norm(V[:, None]-np.array([(s.x, s.y, s.z) for s in sc])[None], axis=2) < 7.).any(1) & ~fix) if n == 'B12' else []; fx0 = fx; fx = np.r_[fx, 6*tie+1] if len(tie) else fx; c = V[T].mean(1); far = (np.linalg.norm(c[:, None]-scr[None], axis=2) > 6.5).all(1) if len(scr) else np.ones(len(T), bool); print('  잡은 점', int(fix.sum()), '한쪽 막음', int((con < 0).sum()), int((con > 0).sum()), flush=True); R = {}
    def put(nm, f, pre=None):
        U, r, it = S.solve(f, fx, con, pre); r = r*far[:, None]; ce = S.cell*far[:, None]; o = dict(칸하나_SF=round(float(1/max((ce/[20., 11.4]).max(), 1e-9)), 2), move=round(float(np.linalg.norm(U.reshape(-1, 6)[:, :3], axis=1).max()), 2))
        for j, (lab, lim) in enumerate((('당김', 20.), ('층 사이', 11.4))): k = int(r[:, j].argmax()); o[lab] = dict(MPa=round(float(r[k, j]), 2), SF=round(lim/max(float(r[k, j]), 1e-6), 2), at=c[k].round(0).tolist(), t=round(float(th[k]), 2))
        if n == 'B12':      # 앞 (B1) 과 뒤 (B2) 따로
            for m_, b in (('B1', c[:, 0] < BO.S2), ('B2', c[:, 0] >= BO.S2)): o[m_] = {lab: (round(lim/float((r[:, j]*b).max()), 2), c[int((r[:, j]*b).argmax())].round(0).tolist()) for j, (lab, lim) in enumerate((('당김', 20.), ('층 사이', 11.4)))}
        R[nm] = o; o['닿은 점'] = it; o['안 맞는 접촉점'] = S.ch; print(' ', nm, o, f'{time.time()-t0:.0f} s', flush=True)
    q0 = .5*1.225*(100/3.6)**2*1e-6*(Cp := 1. if n == 'B12' else 1.5); out = np.sign((S.n*g[T].mean(1)).sum(1))[:, None]*S.n; out[ns:] = 0; fw = np.zeros((nn, 6)); [np.add.at(fw[:, :3], T[:, a], out*S.A[:, None]*q0/3) for a in range(3)]
    if len(tie): fw[tie, 2] += 17./len(tie)      # 덮개가 빨려 올라가는 힘 (strength.py 의 17 N)
    ti = np.flatnonzero(dict(CF=np.hypot(V[:, 0]+14, V[:, 1]) < 8, CR=(V[:, 0] < 153) & (np.abs(V[:, 1]) < 28)).get(n, np.zeros(nn, bool)) & (g[:, 2] > .3) & (V[:, 2] > 66))      # 배터리 뚜껑이 빨리는 힘의 반씩: 앞 나사는 CF, 뒤 혀는 CR
    if n in ('CF', 'CR'): assert len(ti); fw[ti, 2] += q0*66*160/2/len(ti)
    put(f'100 km/h 빨림 Cp {Cp:g}', fw.ravel()); put(f'100 km/h 눌림 Cp {Cp:g}', -fw.ravel())
    # 손가락 1 kg: 겉면을 30 mm 쯤으로 고르게 고른 점마다, 지름 14 자리에 안쪽으로 10 N
    lat = dict(HA=(np.arange(152, 201, 8.), np.arange(-86, -37, 8.)), HB=(np.arange(-4, 149, 12.67), np.arange(-28, 29, 14.)), CF=(np.arange(-32, 149, 18.), np.arange(-96, 97, 16.)), CR=(np.arange(154, 341, 18.), np.arange(-96, 97, 16.))).get(n); pick = []      # 덮개: 칸 크기가 달라도 같은 자리
    if lat:
        up = np.flatnonzero((g[:, 2] > .3) & (V[:, 2] > 66) & (Tn > 0) & ~fix & (con <= 0) & (((V[:, 0] > BO.S2) == (n == 'HA')) | ~np.isin(n, ['HA', 'HB'])))
        for x in lat[0]:
            for y in lat[1]: d = np.hypot(V[up, 0]-x, V[up, 1]-y); (d.min() < 2.) and pick.append(int(up[d.argmin()]))
    for i in (() if lat else np.random.default_rng(1).permutation(nn)):
        if Tn[i] > 0 and not fix[i] and con[i] <= 0 and all(np.linalg.norm(V[i]-V[j]) > 30. for j in pick): pick.append(i)
    bare = V[:, 0] < BO.S2 if n in ('HB', 'CF') else V[:, 0] > BO.S2 if n in ('HA', 'CR') else np.ones(nn, bool)      # 다른 덮개 밑에 든 혀는 손가락이 못 닿음
    worst = []; cw = []
    for i in pick:
        k = np.flatnonzero((np.linalg.norm(V-V[i], axis=1) < 7.) & (g@g[i] > .5) & bare); f = np.zeros((nn, 6)); f[k, :3] = -10*g[i]/len(k); U, r, it = S.solve(f.ravel(), fx, con); r = r*far[:, None]; worst.append((max(r[:, 0].max()/20, r[:, 1].max()/11.4), i)); cw.append(float((S.cell*far[:, None]/[20., 11.4]).max()))
    worst.sort(reverse=True); print('  손가락 자리', len(pick), [(round(1/a, 2), V[i].round(0).tolist()) for a, i in worst[:6]], f'{time.time()-t0:.0f} s', flush=True); R['손가락 자리 수'] = len(pick); R['손가락, 칸 하나'] = round(1/max(cw), 2); print('  손가락 칸 하나', round(1/max(cw), 2)); R['손가락 안전율 (낮은 것부터)'] = [(round(1/a, 2), V[i].round(0).tolist()) for a, i in worst[:12]]
    for a, i in worst[:2]: k = np.flatnonzero((np.linalg.norm(V-V[i], axis=1) < 7.) & (g@g[i] > .5) & bare); f = np.zeros((nn, 6)); f[k, :3] = -10*g[i]/len(k); put(f'손가락 1 kg {V[i].round(0).tolist()}', f.ravel())
    if len(tie):      # 덮개를 뺀 몸통: 어깨 (y 88 밖) 가 가장 무름
        w2 = []
        for i in pick: k = np.flatnonzero((np.linalg.norm(V-V[i], axis=1) < 7.) & (g@g[i] > .5) & bare); f = np.zeros((nn, 6)); f[k, :3] = -10*g[i]/len(k); U, r, it = S.solve(f.ravel(), fx0, con); w2.append((round(float(1/max(r[:, 0].max()/20, r[:, 1].max()/11.4)), 2), V[i].round(0).tolist()))
        R['덮개 뺀 몸통, 손가락 안전율'] = sorted(w2)[:12]; print('  덮개 뺌', sorted(w2)[:8], flush=True); S.lu = {}
    gz = np.zeros((nn, 6)); [np.add.at(gz[:, 2], T[:, a], -S.A*th*1.24e-6*9.81*7.5/3) for a in range(3)]
    if n in ('B1', 'B2', 'B12'):
        for x, y, w, m in (([] if n == 'B2' else [(142.8, 58, 30, .100)])+([] if n == 'B1' else [(246, -56.5, 16, .035), (246, 57, 10, .020)])): k = np.flatnonzero((np.abs(V[:, 0]-min(x, 140 if n == 'B1' else 999)) < w) & (np.abs(V[:, 1]-y) < 18) & (V[:, 2] < 66)); assert len(k); gz[k, 2] -= m*9.81*7.5/len(k)      # 전장 무게에 받침과 선을 더해 넉넉히
    put('착지 7.5 g, 제 무게 + 붙은 전장', gz.ravel())
    if n in ('B1', 'B2', 'B12'):
        e = (np.min([np.abs(V[:, 0]-b) for b in BAR], axis=0) < 52) & (np.abs(np.abs(V[:, 1])-90) < 5.1) & (V[:, 2] < 70) & ~fix; pre = 6*np.flatnonzero(e)+2; f0 = fx; fx2 = np.r_[fx, pre]; S.lu = {}; fx = fx2; put(f'착지: 안장이 옆 (y 85~95) 을 앞 0.34, 뒤 0.20 mm 밀어 올림 (saddle_fe 의 움직임, 처음 틈 0.2 는 안 뺌), 점 {int(e.sum())}', np.zeros(6*nn), (pre, np.where(V[pre//6, 0] < 150, .34, .2))); fx = f0
    return R
if __name__ == '__main__':
    n = sys.argv[1]; h = float(sys.argv[2]) if len(sys.argv) > 2 else 3.; r = run(n, h); f = OUT/f'skin_{n}{TAG}_{h:g}.json'; json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), part=n, h=h, cad_g=round(part(n).volume()*RHO, 2), res=r), open(f, 'w', encoding='utf8'), ensure_ascii=False, indent=1)
