"""날개·꼬리 출력 부품을 진짜 G-code 로 입체 풀이.  실물 시험 아님, 세기는 가정값
python print_fe.py 만들기 칸 부품 ...  (3mf 를 읽음, 데스크톱) -> out/pf/_부품_칸.npz.   python print_fe.py 아는답
푸는 코드는 cad/body/part_fe.py 와 같은 칸 (정육면체, E x 채움 비율) 이고, 큰 부품이 끝나도록 두 가지만 더함: 카본 관·풀을 단단한 칸으로 넣음, 덩어리째 움직임을 먼저 푸는 앞처리 (답은 그대로, 반복만 줄어듦)
G-code 는 tools/gcode_read.py (원호 그대로, 노즐 어긋남 더함, 겉벽과 CAD 거리 점검)"""
import sys, json, time, pathlib, hashlib, datetime, numpy as np, scipy.sparse as sp
from scipy import ndimage as nd
HERE = pathlib.Path(__file__).resolve().parent; O = HERE/'out/pf'; O.mkdir(parents=True, exist_ok=True); LH = .2; RHO = 1.24e-3; EPLA, PULL, LAY = 2300., 20., 11.4
PLATE = {'W1': '1_날개안쪽', 'W2': '2_날개가운데', 'W3': '3_날개끝', 'A': '4_에일러론', 'V': '5_V판', 'D': '6_러더베이터'}; plate = lambda n: next((v for k, v in PLATE.items() if n.startswith(k)), '7_작은것')
def raster(s, h, lo, N):      # 줄 [x0 y0 x1 y1 z 부피] (z = 층 윗면) -> 칸마다 채움 비율
    D = np.zeros(int(np.prod(N))); L = np.hypot(s[:, 2]-s[:, 0], s[:, 3]-s[:, 1]); w = np.clip(s[:, 5]/np.maximum(L, 1e-6)/LH, .2, 1.2); q = min(h/3, .15); m = 5
    for a in range(0, len(s), 150000):
        t, l, wd = s[a:a+150000], L[a:a+150000], w[a:a+150000]; k = np.maximum(1, np.ceil(l/q)).astype(int); r = np.repeat(np.arange(len(t)), k); u = (np.arange(len(r))-np.repeat(np.cumsum(k)-k, k)+.5)/k[r]; d = (t[:, 2:4]-t[:, :2])/np.maximum(l, 1e-9)[:, None]; nr = np.c_[-d[:, 1], d[:, 0]]; p = t[r, :2]+(t[:, 2:4]-t[:, :2])[r]*u[:, None]; iz = np.floor((t[r, 4]-LH/2-lo[2])/h+1e-6).astype(int)
        for o in (np.arange(m)+.5)/m-.5:
            j = np.floor((p+nr[r]*(o*wd[r])[:, None]-lo[:2])/h).astype(int); ok = (j[:, 0] >= 0) & (j[:, 0] < N[0]) & (j[:, 1] >= 0) & (j[:, 1] < N[1]) & (iz >= 0) & (iz < N[2]); D += np.bincount((j[:, 0]*N[1]+j[:, 1])[ok]*N[2]+iz[ok], (t[:, 5]/k/m)[r][ok], len(D))
    return (D/h**3).reshape(N)
def make(h, names):
    sys.path.insert(0, str(HERE.parents[2]/'tools')); import gcode_read as G, pickle, trimesh, re, zipfile; assert abs(h/LH-round(h/LH)) < 1e-9, '칸은 층 0.2 의 배수'; A = pickle.load(open(HERE/'out/air.pkl', 'rb'))['loc']; C = {}
    for n in names:
        f = HERE/f'3mf/{plate(n)}.3mf'
        if f not in C: r = G.segs(f, frame='plate'); C[f] = (r, G.edge(f, r), G.solids(f))
        (s, kd, ids), eg, sol = C[f]; i = next(a for a, b in ids.items() if b == n); s = s[s[:, 6] == i]; v = sol[n][0]; st = trimesh.load(HERE/f'stl/{n}.stl', process=False); sv = np.asarray(st.vertices); best = None      # 판 -> 출력 자세 (stl): 옮김과 90도 돌림
        for q in range(4): c, z_ = [1, 0, -1, 0][q], [0, 1, 0, -1][q]; Q = np.array([[c, -z_], [z_, c]]); p = v[:, :2]@Q.T; t = (sv[:, :2].min(0)+sv[:, :2].max(0)-p.min(0)-p.max(0))/2; e = np.abs(np.sort(p[:, 0]+t[0])[::max(1, len(p)//50)][:40]-np.sort(np.repeat(sv[:, 0], 1))[::max(1, len(p)//50)][:40]).max() if len(p) == len(sv) else 9.; from scipy.spatial import cKDTree; e = cKDTree(sv).query(np.c_[p+t, v[:, 2]])[0].max(); best = (e, Q, t) if best is None or e < best[0] else best
        e, Q, t = best; assert e < .02, (n, 'stl 과 3mf 가 다름', e); g = s[:, :6].copy(); g[:, :2] = g[:, :2]@Q.T+t; g[:, 2:4] = g[:, 2:4]@Q.T+t; lo = np.r_[np.floor((sv.min(0)[:2]-1.)/h)*h, 0.]; N = np.ceil((sv.max(0)-lo+[1., 1., 0])/h-1e-6).astype(int); D = raster(g, h, lo, N); R, off = A[n]
        np.savez_compressed(O/f'_{n}_{h:g}.npz', D=np.clip(D*200, 0, 255).astype(np.uint8), lo=lo, h=h, R=R, off=off, edge=eg[n], sha=hashlib.sha256(f.read_bytes()).hexdigest()); print(n, '칸', h, N, '그램', round(float(g[:, 5].sum())*RHO, 2), '칸에 담긴', round(float(D.sum())*h**3*RHO, 2), '1 에서 잘린 몫 %', round(100*float(np.clip(D-1, 0, None).sum()/D.sum()), 1), '겉벽~CAD', eg[n], 'stl 차', round(float(e), 4), flush=True)
def Ke(q, nu=.36):      # cad/body/neck_fe.py 의 Ke 그대로 (정육면체 8 점, E = 1, 변 q)
    g = np.array([-1, 1])/3**.5; C = np.zeros((6, 6)); C[:3, :3] = nu; C[range(3), range(3)] = 1-nu; C[range(3, 6), range(3, 6)] = (1-2*nu)/2; C /= (1+nu)*(1-2*nu); S = np.array([(a, b, c) for a in (-1, 1) for b in (-1, 1) for c in (-1, 1)])
    def B(p):
        N = np.stack([S[:, i]*np.prod([1+S[:, j]*p[j] for j in range(3) if j != i], 0)/8*2/q for i in range(3)]); o = np.zeros((6, 24)); o[0, 0::3], o[1, 1::3], o[2, 2::3] = N; o[3, 0::3], o[3, 1::3] = N[1], N[0]; o[4, 1::3], o[4, 2::3] = N[2], N[1]; o[5, 0::3], o[5, 2::3] = N[2], N[0]; return o
    return sum(B((a, b, c)).T@C@B((a, b, c)) for a in g for b in g for c in g)*(q/2)**3, C@B((0, 0, 0))
class Fe:
    """D = PLA 채움 (3 차원), X = 다른 재료의 세기 비 (E/E_PLA x 비율, 없으면 0). 자리 P 는 칸 가운데 (출력 자세)"""
    def __init__(s, D, X, lo, h, cut=.15):
        s.h, s.lo = h, np.asarray(lo, float); D = np.minimum(D, 1.); E = D+X; S = E > cut; L, k = nd.label(S); c = np.bincount(L.ravel()); c[0] = 0; S = L == c.argmax(); s.lost = round(100*float(D[~S].sum()/D.sum()), 2); s.S, s.shape = S, S.shape; s.I = np.argwhere(S).astype(np.int32); s.E = E[S]; s.D = D[S]; s.X = X[S]; s.P = s.lo+(s.I+.5)*h; N = np.array(S.shape)+1
        cor = np.array([(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)]); q = s.I[:, None]+cor; key = (q[..., 0]*N[1]+q[..., 1]).astype(np.int64)*N[2]+q[..., 2]; un, el = np.unique(key, return_inverse=True); s.el = el.reshape(-1, 8).astype(np.int32); s.nn = len(un); s.ij = np.stack([un//(N[1]*N[2]), un//N[2] % N[1], un % N[2]], 1).astype(np.int32); s.K, s.CB = Ke(h); s.free = np.ones((s.nn, 3), bool)
        s.ch = [(a, min(a+3000, len(s.el))) for a in range(0, len(s.el), 3000)]; s.rg = [(int(s.el[a:b].min()), int(s.el[a:b].max())+1) for a, b in s.ch]; s.tree = None
    def nodes(s, cells): return np.unique(s.el[cells])
    def fix(s, nodes, ax=(0, 1, 2)): s.free[np.asarray(nodes)[:, None], np.array(ax)] = False
    def A(s, u, mask=True):
        u = np.where(s.free, u, 0.) if mask else u; o = np.zeros((s.nn, 3))
        for (a, b), (p, q) in zip(s.ch, s.rg):
            el = s.el[a:b]; w = (u[el].reshape(-1, 24)@s.K)*s.E[a:b, None]; w = w.reshape(-1, 8, 3); j = (el-p).ravel()
            for k in range(3): o[p:q, k] += np.bincount(j, w[:, :, k].ravel(), q-p)
        return np.where(s.free, o, 0.) if mask else o
    def prep(s, blk=float(__import__('os').environ.get('BLK', 8))):      # 앞처리: 대각 + 덩어리 (blk mm 상자 속에서 이어진 점들) 의 여섯 움직임
        t0 = time.time(); B = max(4, int(round(blk/s.h))); nb = s.ij.max(0)//B+1; bk = (s.ij[:, 0]//B*nb[1]+s.ij[:, 1]//B)*nb[2]+s.ij[:, 2]//B; e0 = np.repeat(s.el[:, 0], 7); e1 = s.el[:, 1:].ravel(); ok = bk[e0] == bk[e1]; pairs = [(e0[ok], e1[ok])]
        for i, j in ((7, 6), (7, 5), (7, 3), (6, 4), (6, 2), (5, 4), (5, 1), (3, 2), (3, 1)): q = bk[s.el[:, i]] == bk[s.el[:, j]]; pairs.append((s.el[q, i], s.el[q, j]))
        a, b = (np.concatenate([p[k] for p in pairs]) for k in (0, 1)); from scipy.sparse.csgraph import connected_components as cc; n, g = cc(sp.coo_matrix((np.ones(len(a), np.int8), (a, b)), (s.nn, s.nn)).tocsr(), directed=False); s.g = g; X = s.ij*s.h; m = np.bincount(g, minlength=n); c = np.stack([np.bincount(g, X[:, k], n)/m for k in range(3)], 1); r = (X-c[g])/blk; Z = np.zeros((s.nn, 3, 6)); Z[:, 0, 0] = Z[:, 1, 1] = Z[:, 2, 2] = 1; Z[:, 1, 3], Z[:, 2, 3] = -r[:, 2], r[:, 1]; Z[:, 0, 4], Z[:, 2, 4] = r[:, 2], -r[:, 0]; Z[:, 0, 5], Z[:, 1, 5] = -r[:, 1], r[:, 0]; Z *= s.free[:, :, None]; s.Z, s.n = Z, n
        ga = g[s.el]; hot = (ga != ga[:, :1]).any(1) | ~s.free[s.el].all((1, 2)); H = np.flatnonzero(hot); T = None      # 한 덩어리 속 칸은 덩어리째 움직임에 힘이 없음
        for q in range(0, len(H), 4000):
            e = H[q:q+4000]; z = Z[s.el[e]].reshape(-1, 24, 6); z8 = z.reshape(-1, 8, 3, 6)
            KK = np.einsum('ij,e->eij', s.K, s.E[e]).reshape(-1, 8, 3, 8, 3); W = np.einsum('eaim,eaibj,ebjn->eabmn', z8, KK, z8, optimize=True); gi = ga[e]; r_ = (gi[:, :, None, None, None]*6+np.arange(6)[None, None, None, :, None]); c_ = (gi[:, None, :, None, None]*6+np.arange(6)[None, None, None, None, :]); Q = sp.coo_matrix((W.ravel(), (np.broadcast_to(r_, W.shape).ravel(), np.broadcast_to(c_, W.shape).ravel())), (6*n, 6*n)).tocsr(); T = Q if T is None else T+Q
        d = T.diagonal(); T = T+sp.diags(1e-7*d.mean()+1e-9*d); from scipy.sparse.linalg import splu; s.lu = splu(T.tocsc(), permc_spec='MMD_AT_PLUS_A', options=dict(SymmetricMode=True), diag_pivot_thresh=0.); dg = np.zeros((s.nn, 3)); dk = np.diag(s.K).reshape(8, 3)
        for i in range(8):
            for k in range(3): dg[:, k] += np.bincount(s.el[:, i], s.E*dk[i, k], s.nn)
        s.dg = dg; print('    덩어리', n, '앞처리', f'{time.time()-t0:.0f}s 채운 수', s.lu.L.nnz, flush=True)
    def M(s, r):
        q = np.einsum('nij,ni->nj', s.Z, r); c = np.stack([np.bincount(s.g, q[:, k], s.n) for k in range(6)], 1); y = s.lu.solve(c.ravel()).reshape(-1, 6); return np.where(s.free, r/s.dg+np.einsum('nij,nj->ni', s.Z, y[s.g]), 0.)
    def solve(s, f, tol=1e-5, u=None, say=''):
        t0 = time.time(); f = np.where(s.free, f, 0.); u = np.zeros_like(f) if u is None else u; r = f-s.A(u); z = s.M(r); p = z.copy(); rz = (r*z).sum(); nf = np.linalg.norm(f)
        for it in range(1, 6000):
            q = s.A(p); a = rz/(p*q).sum(); u += a*p; r -= a*q; e = np.linalg.norm(r)/nf
            if it % 100 == 0: print('   ', say, it, f'{e:.1e}', f'{time.time()-t0:.0f}s', flush=True)
            if e < tol: break
            z = s.M(r); n = (r*z).sum(); p = z+n/rz*p; rz = n
        assert e < tol, ('안 모임', e); print('  ', say, '반복', it, f'{time.time()-t0:.0f}s 칸 {len(s.el)}', flush=True); return u
    def stress(s, u): return np.vstack([u[s.el[a:b]].reshape(-1, 24)@s.CB.T for a, b in s.ch]).astype(np.float32)      # 꽉 찬 살 안의 응력 xx yy zz xy yz xz
    def wrench(s, cells, F, M, at, w=None):      # 칸들에 힘 F 와 (점 at 둘레) 모멘트 M 을 곧은 분포로. 힘과 모멘트가 꼭 맞음
        w = s.E[cells] if w is None else w; P = s.P[cells]; F, M = np.array(F, float), np.array(M, float); c = (w[:, None]*P).sum(0)/w.sum(); r = P-c; M = M-np.cross(c-at, F); J = (w[:, None, None]*((r*r).sum(1)[:, None, None]*np.eye(3)-r[:, :, None]*r[:, None, :])).sum(0); return s.cellf(cells, w[:, None]*(F/w.sum()+np.cross(np.linalg.pinv(J, rcond=1e-6)@M, r)))
    def cellf(s, cells, q): f = np.zeros((s.nn, 3)); [f.__setitem__((slice(None), k), np.bincount(s.el[cells].ravel(), np.repeat(q[:, k]/8, 8), s.nn)) for k in range(3)]; return f
    def total(s, f, at): X = s.lo+s.ij*s.h; return f.sum(0), np.cross(X-at, f).sum(0)
    def grid(s, v): a = np.zeros(s.shape, np.float32); a[s.S] = v; return a
    def low(s, sg, skip, hole, back, top=4):      # 기준에 견줄 값: 반지름 1 mm 공 평균과 0.6 mm 칸. skip = 안 볼 칸 (고정 1.2 mm 둘레 등)
        h = s.h; m = int(1/h+1e-6); q = np.arange(-m, m+1)*h; ball = (sum(a**2 for a in np.meshgrid(q, q, q, indexing='ij')) <= 1.0001).astype(np.float32); k = max(1, int(round(.6/h)) | 1); w3 = np.ones((k,)*3, np.float32); w = s.D.astype(np.float32); look = (s.D > .3) & ~skip; o = {}
        for nm, kn in (('평균', ball), ('한칸', w3)):
            W = np.maximum(nd.convolve(s.grid(w), kn, mode='constant')[s.S], 1e-3); T = np.stack([nd.convolve(s.grid(w*sg[:, j]), kn, mode='constant')[s.S]/W for j in range(6)], 1); t = np.zeros((len(T), 3, 3)); t[:, 0, 0], t[:, 1, 1], t[:, 2, 2] = T[:, :3].T; t[:, 0, 1] = t[:, 1, 0] = T[:, 3]; t[:, 1, 2] = t[:, 2, 1] = T[:, 4]; t[:, 0, 2] = t[:, 2, 0] = T[:, 5]; V = {'당김': np.linalg.eigvalsh(t)[:, 2]/PULL, '층 당김': T[:, 2]/LAY, '층 밀림': np.hypot(T[:, 4], T[:, 5])/LAY}
            for a, v in V.items():
                for zn, zk in (('구멍', hole), ('살', ~hole)):
                    x = np.where(look & zk, v, 0.); r = []
                    for _ in range(top if nm == '평균' else 2):
                        i = int(x.argmax())
                        if x[i] <= 0: break
                        r.append([round(float(1/x[i]), 2), *back(s.P[i:i+1])[0].round(1).tolist()]); x = np.where(((s.P-s.P[i])**2).sum(1) < 64., 0., x)
                    o[f'{zn} {a} {nm}'] = r
        return o
def block(lo, h, N, a, b, r):      # 축 a -> b (출력 자세) 를 감싸는 칸 묶음
    p = np.array([a, b]); i0 = np.clip(np.floor((p.min(0)-r-lo)/h).astype(int)-1, 0, N); i1 = np.clip(np.ceil((p.max(0)+r-lo)/h).astype(int)+1, 0, N); return tuple(slice(u, v) for u, v in zip(i0, i1))
def tube(P, h, a, b, d0, d1, m=4):      # 관 (안지름 d0, 바깥 d1, 축 a -> b) 이 칸을 채우는 비율
    a, b = np.asarray(a, float), np.asarray(b, float); L = np.linalg.norm(b-a); u = (b-a)/L; t = (P-a)@u; r = np.linalg.norm(P-a-t[:, None]*u, axis=1); k = np.flatnonzero((r < d1/2+h) & (r > d0/2-h) & (t > -h) & (t < L+h)); o = np.zeros(len(P)); q = (np.arange(m)+.5)/m*h-h/2; g = np.stack(np.meshgrid(q, q, q, indexing='ij'), -1).reshape(-1, 3)
    for i in range(0, len(k), 20000): j = k[i:i+20000]; p = P[j][:, None]+g-a; t = p@u; r = np.linalg.norm(p-t[..., None]*u, axis=2); o[j] = ((r < d1/2) & (r > d0/2) & (t > 0) & (t < L)).mean(1)
    return o
def known():      # 얇고 둥근 벽 (한 줄 0.5 mm) 관을 원호 G-code 로 그려 읽기 -> 칸 -> 풀이 -> 응력까지 한 번에. 답 = F/A, M r/I. 그리고 카본 관을 넣은 같은 관
    sys.path.insert(0, str(HERE.parents[2]/'tools')); import gcode_read as G; R, H, w = 10., 40., .5; r = R-w/2; e = 2*np.pi*r*w*LH/G.A; g = '; FEATURE: Outer wall\n'+''.join(f'; Z_HEIGHT: {LH*(i+1):.1f}\nG1 X{50+r} Y50\nG3 X{50+r} Y50 I{-r} J0 E{e:.6f}\n' for i in range(int(H/LH))); s = G.segs(None, text=g, frame='gcode')[0]; A = np.pi*(R**2-(R-w)**2); I = np.pi/4*(R**4-(R-w)**4); ok = True
    for h in (.6, .4):
        lo = np.array([50-R-1, 50-R-1, 0.]); N = np.r_[[int(np.ceil((2*R+2)/h))]*2, int(np.ceil(H/h-1e-6))]; D = raster(s, h, lo, N)
        for nm, X in (('PLA 만', 0), ('속에 카본 관', 1)):
            P = lo+(np.argwhere(np.ones(N, bool))+.5)*h; t = tube(P, h, (50, 50, -1), (50, 50, H+1), 14., 19.) if X else np.zeros(len(P)); rc = 55000/EPLA; f = Fe(D, (t*rc).reshape(N), lo, h); f.fix(np.flatnonzero(f.ij[:, 2] == 0)); f.prep(); top = np.flatnonzero(f.I[:, 2] >= N[2]-2); mid = np.abs(f.P[:, 2]-H/2) < h; C = np.array([50, 50, H-h]); Ae, Ie = (A+rc*np.pi/4*(19**2-14**2), I+rc*np.pi/64*(19**4-14**4)) if X else (A, I); q = mid & (f.D > .3) & (f.X < .3); wt = f.D[q]
            sg = f.stress(f.solve(f.wrench(top, (0, 0, 300.), (0, 0, 0), C), say=nm)); a = (sg[q, 2]*wt).sum()/wt.sum()/(300/Ae); sg = f.stress(f.solve(f.wrench(top, (0, 0, 0), (0, 1500., 0), C), say=nm)); y = f.P[q, 0]-50; b = (sg[q, 2]*y*wt).sum()/(y*y*wt).sum()/(-1500/Ie); rr = np.hypot(f.P[q, 0]-50, f.P[q, 1]-50).max(); good = abs(a-1) < .05 and abs(b-1) < .07; ok &= good
            print(f'칸 {h} {nm}: 당김 응력 / 손 {a:.3f}, 굽힘 응력 기울기 / 손 {b:.3f}, 넓이 (칸) / 손 {(f.D[mid].sum()*h*h/(mid.sum() and len(np.unique(f.I[mid, 2]))))/A:.3f}, 버린 살 % {f.lost}', '맞음' if good else '틀림', flush=True)
    return ok
if __name__ == '__main__':
    if sys.argv[1] == '만들기': make(float(sys.argv[2]), sys.argv[3:])
    else: sys.exit(0 if known() else 1)
