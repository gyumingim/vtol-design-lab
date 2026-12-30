"""허브 (C3) 의 바깥 스파 구멍 끝 (y 411) 과 뿌리 면 (y 355) 을 입체로 풀고, 두 스파가 y 411 의 휨을 모두 나를 때 (맞댄 면 풀 없음) 어디가 얼마나 눌리는지 봄 -> out/ospar_edge.json.
python ospar_edge3d.py unit 411|412|355 h [pad=반폭,깊이] [skin=반폭,깊이] [ch=모서리 비탈] [n=1]   (띠 단위 해 -> out/oe_*.npz) / python ospar_edge3d.py beam [h] [pad=...]
살 = STEP 단면 가운데 겉에서 0.85 (벽 두 줄) 안이거나 꽉 채운 보강 (make_hub.py mods). 자이로이드는 안 셈. 관은 밀기만 함 (한 면 접촉, 틈 있음). 힘은 띠 (끝 1.5 씩, 안쪽은 넓게) 마다 구멍 위 또는 아래 반쪽에 cos^n 꼴."""
import os, sys; [os.environ.setdefault(a, "1") for a in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")]; from spar_hub3d import *; from jwing import osp; from scipy.optimize import nnls; from scipy.spatial import cKDTree; A = sys.argv[1:]; kv = dict(a.split('=') for a in A if '=' in a); A = [a for a in A if '=' not in a]
PAD = tuple(map(float, kv.get('pad', '17,3').split(','))); NC = int(kv.get('n', 1)); RO = 8.15; HY = .75; H_ = C['hub']; SKN = tuple(map(float, kv.get('skin', '0,0').split(','))); tagp = f'{PAD[0]:g}x{PAD[1]:g}'+(f'_s{SKN[0]:g}x{SKN[1]:g}' if SKN[0] else ''); CH = float(kv.get('ch', 0)); tagp += f'_c{CH:g}' if CH else ''; CHS = np.arange(0, CH, 1.4); FL = tuple(map(float, kv.get('fl', '0,1').split(','))); FT = f'_f{FL[0]:g}x{FL[1]:g}' if FL[0] else ''; flr = lambda y: FL[0]*max(0., (y-411+FL[1])/FL[1]) if y < 411 else 0.      # fl=반지름,길이: 허브 바깥 스파 구멍 입구 (y 411) 를 나팔꼴로 벌림. 구멍에 풀이 있으면 풀이 채우므로 안 셈
reg = lambda e: (372., 411.) if e == 411 else (411., 450.) if e == 412 else (355., 394.)      # 412 = 바깥 날개 W1 쪽 (cad/wingtail)
def bands(e):      # 끝 쪽 6 mm 는 1.5 씩, 나머지 3 씩 (끝에서 30 mm)
    s = np.r_[np.arange(0, 6, 1.5), np.arange(6, 30.1, 3)] if 'fine' in A else np.array([0, 1.5, 3, 5.25, 9, 15, 21, 30.]); return [(411-b, 411-a) if e == 411 else (411+a, 411+b) if e == 412 else (355+a, 355+b) for a, b in zip(s[:-1], s[1:])]
def mask2(e, h):
    y0, y1 = reg(e); E_ = np.arange(*((182, 300+h/2) if e in (411, 412) else (209, 269+h/2)), h), np.arange(y0, y1+.01, HY), np.arange(42, 98+h/2, h); ax = [q[:-1]+np.diff(q)/2 for q in E_]; X, Z = np.meshgrid(ax[0], ax[2], indexing='ij'); V = np.zeros([len(a) for a in ax], bool); P = {}
    if e == 412:
        import pickle; v_, f_ = pickle.load(open(HERE.parent/'wingtail/out/air.pkl', 'rb'))['air']['W1_R']; m1 = trimesh.Trimesh(np.asarray(v_, float)[:, [1, 0, 2]], f_, process=False); xo = osp(411.)[0]
        for j, y in enumerate(ax[1]):      # W1: 겉벽 한 줄 0.5, 끝 3 mm 는 벽 네 줄 + 띠 4.1 + 덩어리, 안쪽 스파 고리 y 429~452.5
            S = cut(m1, float(y)+.013); K = shapely.contains_xy(S, X, Z); ex = shapely.union_all([shapely.Polygon(q.exterior) for q in getattr(S, 'geoms', [S])]); c = osp(y); r = np.hypot(X-c[0], Z-c[2]); r2 = np.hypot(X-207., Z-73.5); of = lambda d: K & ~shapely.contains_xy(S.buffer(-d), X, Z); s = of(max(.5, .75*h)) | (K & (r2 < 12.7) & (y > 429)) | (K & (y > 447) & (abs(X-207) < 17))
            if y < 414: s |= of(1.7) | (K & ~shapely.contains_xy(ex.buffer(-4.1), X, Z))
            if y < 411+PAD[1] and PAD[0]: s |= K & (abs(X-xo) < PAD[0])
            for k_ in CHS:
                if y < 411+PAD[1]+k_: s |= K & ~shapely.contains_xy(ex.buffer(-(1.7+CH-k_)), X, Z) & (abs(X-xo) < PAD[0]+k_)
            V[:, j] = s & (r > RO)
        from scipy.ndimage import label; lb = label(V)[0]; cn = np.array([osp(y)[[0, 2]] for y in ax[1]]); r = np.hypot(X[:, None]-cn[None, :, 0, None], Z[:, None]-cn[None, :, 1, None]); return lb == np.bincount(lb[(r < 10) & V]).argmax(), E_, ax, cn
    for n in ('C3I_R', 'C3O_R'): m = load(n); P[n] = trimesh.Trimesh(m.vertices[:, [1, 0, 2]], m.faces, process=False)
    xo = osp(411.)[0]
    for j, y in enumerate(ax[1]):
        S = cut(P['C3I_R' if y < 391 else 'C3O_R'], float(y)+.013); K = shapely.contains_xy(S, X, Z); of = lambda d: K & ~shapely.contains_xy(S.buffer(-d), X, Z); ex = shapely.union_all([shapely.Polygon(q.exterior) for q in getattr(S, 'geoms', [S])]); c = osp(y); r = np.hypot(X-c[0], Z-c[2]); r2 = np.hypot(X-207., Z-73.5); s = of(.85) | (K & (r < 11.3) & (y > 380)) | (K & (r2 < 13.4) & (y > 382) & (y < 409)) | (K & (abs(y-391) < .8)) | (K & (abs(X-207) < 9) & (Z > 59) & (Z < 66) & (abs(y-391) < 9))
        if y < 356: s |= K
        if y < 358: s |= of(1.3)
        if y > 407: s |= of(1.7)
        if y > 408: s |= K & ~shapely.contains_xy(ex.buffer(-4.1), X, Z)
        if y > 411-PAD[1] and PAD[0]: s |= K & (abs(X-xo) < PAD[0])
        if SKN[0] and y > 411-SKN[1]: s |= of(1.7) & (abs(X-xo) < SKN[0])      # 겉벽 네 줄
        for k_ in CHS:      # 덩어리가 겉벽에서 끝나는 모서리를 비스듬히 (안쪽 깊이 CH 에서 0 으로, 옆과 y 로 같이)
            if y > 411-PAD[1]-k_: s |= K & ~shapely.contains_xy(ex.buffer(-(1.7+CH-k_)), X, Z) & (abs(X-xo) < PAD[0]+k_)
        V[:, j] = s & (r > RO)
    from scipy.ndimage import label; lb = label(V)[0]; cn = np.array([osp(y)[[0, 2]] for y in ax[1]]); r = np.hypot(X[:, None]-cn[None, :, 0, None], Z[:, None]-cn[None, :, 1, None]); return lb == np.bincount(lb[(r < 10) & V]).argmax(), E_, ax, cn
def unit(e, h):
    V, E_, ax, cn = mask2(e, h); I, J, K_ = np.nonzero(V); S = [len(a) for a in E_]; n = np.stack([((I+a)*S[1]+J+b)*S[2]+K_+c for a in (0, 1) for b in (0, 1) for c in (0, 1)], 1); us, n = np.unique(n, return_inverse=True); n = n.reshape(-1, 8); ix, iy, iz = us//(S[1]*S[2]), us//S[2] % S[1], us % S[2]; gone = (ix == 0) | (ix == S[0]-1) | (iz == 0) | (iy == (0 if e == 411 else S[1]-1)); N = len(us); id_ = np.where(gone, -1, np.cumsum(~gone)-1); nf = int((~gone).sum()); Kq, DB = ke(h, HY, h); Kq = Kq*2700; K_s = None; print(e, 'h', h, 'pad', PAD, '칸', len(I), flush=True)
    m = id_[n]; bl = np.broadcast_to(Kq.reshape(8, 3, 8, 3).transpose(0, 2, 1, 3), (1, 8, 8, 3, 3))
    for k0 in range(0, len(n), 30000):
        q = m[k0:k0+30000]; i_, j_ = np.repeat(q[:, :, None], 8, 2), np.repeat(q[:, None, :], 8, 1); ok = (i_ >= 0) & (j_ >= 0); d_ = np.broadcast_to(bl, (len(q), 8, 8, 3, 3))[ok]; A_ = sp.coo_matrix((d_.ravel(), ((i_[ok][:, None, None]*3+np.arange(3)[None, :, None]).repeat(3, 2).ravel(), (j_[ok][:, None, None]*3+np.arange(3)[None, None, :]).repeat(3, 1).ravel())), (3*nf, 3*nf)).tocsr(); K_s = A_ if K_s is None else K_s+A_
    xyz = np.c_[E_[0][ix], E_[1][iy], E_[2][iz]][~gone]; x0, y0, z0 = (xyz-xyz.mean(0)).T; Bn = np.zeros((3*nf, 6)); Bn[0::3, 0] = Bn[1::3, 1] = Bn[2::3, 2] = 1; Bn[0::3, 3], Bn[1::3, 3] = -y0, x0; Bn[1::3, 4], Bn[2::3, 4] = -z0, y0; Bn[0::3, 5], Bn[2::3, 5] = z0, -x0
    ml = pyamg and pyamg.smoothed_aggregation_solver(K_s.tobsr((3, 3)), Bn, strength=('symmetric', dict(theta=.08)), max_coarse=400, coarse_solver='splu'); act = np.repeat(~gone, 3); d = (n[:, :, None]*3+np.arange(3)).reshape(-1, 24); cx, cy, cz = ax[0][I]-cn[J, 0], ax[1][J], ax[2][K_]-cn[J, 1]; rr = np.hypot(cx, cz); B = bands(e); F, U, T = [], [], []
    for sg in (1, -1):
        u = np.zeros(3*N)
        for a, b in B:
            k = (rr < RO+1.2*h) & (cz*sg > 0) & (cy > a) & (cy < b); c = (cz[k]*sg/rr[k])**NC; q = c/(c*abs(cz[k])/rr[k]).sum(); f = np.zeros(3*N)
            for i in range(8): np.add.at(f, 3*n[k, i], q*cx[k]/rr[k]/8); np.add.at(f, 3*n[k, i]+2, q*cz[k]/rr[k]/8)
            res = []; x_ = ml.solve(f[act], x0=u[act], tol=1e-5, maxiter=300, accel='cg', residuals=res) if ml else jac(K_s, f[act], u[act], res); u = np.zeros(3*N); u[act] = x_; F.append(sp.csr_matrix(f)); U.append(u.astype(np.float32)); T.append((u[d]@DB.T*2700).astype(np.float32)); print('  ', sg, a, b, len(res), f'{np.linalg.norm(K_s@x_-f[act])/np.linalg.norm(f):.0e}', f'{f@u:.2e}', flush=True)
    np.savez_compressed(HERE/f'out/oe_{e}_{h:g}_{tagp}_{NC}.npz', C=np.array([[float((a@b)[0]) for b in U] for a in F]), S=np.stack(T), P=np.c_[ax[0][I], cy, ax[2][K_], rr], B=np.array(B))
from spar_beam import beam, EIw
EC = 55e3; GC = 5e3      # 관 굽힘 5.5e4 (구매 규격 최소), 층간 전단 5e3 (추정, 말이관)
def tbeam(n, EI, GAs):      # 1 mm 칸 보, 전단 처짐 넣음
    f_ = 12*EI/GAs; a = EI/(1+f_); k = a*np.array([[12, 6, -12, 6], [6, 4+f_, -6, 2-f_], [-12, -6, 12, -6], [6, 2-f_, -6, 4+f_]]); K = np.zeros((2*n, 2*n))
    for i in range(n-1): K[2*i:2*i+4, 2*i:2*i+4] += k
    return K
def oval(B):      # 관 살이 타원으로 눌리는 몫 (반원에 cos 꼴로 누른 힘, n = 2, 블라소프 반막 이론): 힘 1 N 당 mm
    R_, t = 7.5, 1.; k = 9*(EC*.36)*t**3/12/.91/R_**4; S = EC*t*R_**2/16; l = (k/4/S)**.25; m = B.mean(1); d = l*abs(m[:, None]-m); return .212*2/np.pi/R_*l/2/k*.424*np.exp(-d)*(np.cos(d)+np.sin(d))
def solve(Z, M, V, dirn, go, gi, comp, k355, hub355, wdry, k411i, glued=False, ZW=None):
    """y 411 에 휨 M, 전단 V. 자유도: 바깥 스파 301~645, 안쪽 스파 31~450, 바깥 날개 껍질 411~645, 허브 (통째로 움직임, hub355 = y 355 풀 붙음이면 땅)"""
    no, ni, nw = 345, 420, 235; oo, oi, ow, oh = 0, 2*no, 2*(no+ni), 2*(no+ni+nw); N = oh+2; K = np.zeros((N, N)); K[:oi, :oi] = tbeam(no, EC*np.pi/64*(16**4-14**4), GC*.5*np.pi/4*(16**2-14**2)); K[oi:ow, oi:ow] = tbeam(ni, EC*np.pi/64*(20**4-16**4), GC*.55*np.pi/4*(20**2-16**2)); K[ow:oh, ow:oh] = beam(nw, 1., np.full(nw, .85*EIw(410.))); K[oi, oi] += 1e7; K[oi+1, oi+1] += 1e10; K[[oh, oh+1], [oh, oh+1]] += (1e9, 1e12) if hub355 else (1e-4, 1.); K[range(0, oh, 2), range(0, oh, 2)] += 1e-4
    f = np.zeros(N); f[oh-2] = V*dirn; f[oh-1] = (M*1e3-V*234)*dirn; R = []; O_ = lambda y: oo+2*int(round(y-301)); I_ = lambda y: oi+2*int(round(y-31)); W_ = lambda y: ow+2*int(round(y-411)); hub = lambda y: {oh: 1., oh+1: y-391.}
    def row(p, q, g, c, key): R.append((p, q, g, c, key))      # p - q > g 이면 닿음
    Bs = Z['B']; nb = len(Bs)
    for j, (a, b) in enumerate(Bs): c = (a+b)/2; y = int(np.floor(c)); row({O_(y): y+1-c, O_(min(y+1, 645)): c-y}, hub(c), go+(0. if glued else flr(c)), None, ('O', j))      # 띠 가운데로 보간. 가까운 정수 마디를 쓰면 0.25 mm 어긋남이 ±300 N 짜리 가짜 힘을 만듦
    lo, hi = Bs.min(), Bs.max()
    st = lambda ys: [(y, 3 if i_ % 3 == 1 else 0) for i_, y in enumerate(ys)]      # 먼 곳은 3 mm 마다 한 점 (굳기 3배)
    for y, w3 in st(range(301, 412)):
        if w3 and not (lo-.5 < y < hi+.5): row({O_(y): 1.}, hub(y) if y >= 355 else {}, go, (1/160 if y < 355 or y > 380 else 1/k355)*comp/w3, ('o', y))
    for y, w3 in st(range(116, 412)):
        if not w3: continue
        if y < 355: k = 240 if y < 121 or 151 <= y < 161 else 160 if y >= 345 or 299 <= y < 322 else 100 if 168 <= y < 230 else 20
        else: k = 20 if y < 382 else 160
        row({I_(y): 1.}, hub(y) if y >= 355 else {}, gi+(.1 if y < 382 and y > 355 else 0)+max(0, .18*(y-382)/29), comp/k/w3, ('i', y))
    BW = ZW['B'] if ZW else np.zeros((0, 2)); hw = BW.max() if ZW else 0; iw = len(R)
    for j, (a, b) in enumerate(BW): c = (a+b)/2; y = int(np.floor(c)); row({W_(y): y+1-c, W_(y+1): c-y}, {O_(y): y+1-c, O_(y+1): c-y}, go if wdry else 0., None, ('W', j))
    for y, w3 in [(y, 1) for y in range(411, 420)]+st(range(420, 646)):
        if w3 and y > hw: row({W_(y): 1.}, {O_(y): 1.}, go if wdry else 0., comp/(320 if y < 414 else 9 if y < 641 else 17.6)*(2 if y == 411 else 1)/w3, ('w', y))
    for y in range(411, 451): row({W_(y): 1.}, {I_(y): 1.}, gi if wdry else .1, comp/(k411i if y < 414 or y >= 429 else 9), ('v', y))
    m = len(R); Wm = np.zeros((m, N))
    for i, (p, q, *_ ) in enumerate(R):
        for a, c in p.items(): Wm[i, a] += c
        for a, c in q.items(): Wm[i, a] -= c
    X = np.linalg.solve(K, np.c_[Wm.T, f]); G_ = Wm@X[:, :-1]; u0 = Wm@X[:, -1]; Cu = np.diag([0. if r[3] is None else r[3] for r in R]); Cd = Cu.copy(); Cx = np.zeros((m, m)); Cu[:nb, :nb] = Z['C'][:nb, :nb]*comp; Cd[:nb, :nb] = Z['C'][nb:, nb:]*comp; Cx[:nb, :nb] = Z['C'][:nb, nb:]*comp; ov = oval(Bs); [c.__setitem__((slice(nb), slice(nb)), c[:nb, :nb]+ov) for c in (Cu, Cd, Cx)]; nw_ = len(BW); wz = slice(iw, iw+nw_); BM = BW.mean(1) if nw_ else np.zeros(0)
    if nw_: ov = oval(BW); Cu[wz, wz] = ZW['C'][nw_:, nw_:]*comp+ov; Cd[wz, wz] = ZW['C'][:nw_, :nw_]*comp+ov; Cx[wz, wz] = ZW['C'][nw_:, :nw_]*comp+ov      # 날개가 관 위로 가면 관은 구멍 아래쪽을 누름
    g = np.array([r[2] for r in R]); A_ = np.block([[G_+Cu, -G_+Cx], [-G_+Cx.T, G_+Cd]]); p = lcp((A_+A_.T)/2+1e-9*np.eye(2*m), np.r_[g-u0, g+u0], np.tile([glued and q[4][0] in 'OoWw' for q in R], 2)); lam = p[:m]-p[m:]; key = [r[4] for r in R]; tot = lambda c: sum(l for l, k in zip(lam, key) if k[0] in c)
    mo = {c: sum(l*(k[1]-411) for l, k in zip(lam, key) if k[0] == c) for c in 'wv'}; mo['w'] += float((lam[wz]*(BM-411)).sum()); pw = (p[m:][wz], p[:m][wz]); return p[:nb], p[nb:m] if 0 else p[m:m+nb], lam, key, dict(pw=pw, V_out=round(tot('wW'), 1), V_in=round(tot('v'), 1), M_out=round(mo['w']/1e3, 2), M_in=round(mo['v']/1e3, 2))
def lcp(A, q, free):      # A p + q >= 0, p >= 0, 서로 0 (덩어리로 자리를 바꾸는 활성 집합, 안 되면 한 개씩)
    n = len(q); F = free.copy(); al, be = 3, n+1
    for it in range(4000):
        p = np.zeros(n)
        if F.any(): p[F] = np.linalg.solve(A[np.ix_(F, F)], -q[F])
        y = A@p+q; bad = np.where(F, (p < -1e-7) & ~free, y < -1e-9); nb = int(bad.sum())
        if not nb: return p
        if nb < be: be, al = nb, 3
        elif al > 0: al -= 1
        else: k = np.nonzero(bad)[0].max(); bad[:] = False; bad[k] = True
        F ^= bad
    raise SystemExit('접촉 안 모임')
def stress(Z, P, Q):
    nb = len(Z['B']); s = np.tensordot(np.r_[P, Q], Z['S'], 1); M = np.zeros((len(s), 3, 3)); M[:, 0, 0], M[:, 1, 1], M[:, 2, 2] = s[:, :3].T; M[:, 0, 1] = M[:, 1, 0] = s[:, 3]; M[:, 1, 2] = M[:, 2, 1] = s[:, 4]; M[:, 0, 2] = M[:, 2, 0] = s[:, 5]; w = np.linalg.eigvalsh(M); return np.abs(w).max(1), w[:, 2], s[:, 1]
if __name__ == '__main__':
    if A[0] == 'unit': unit(int(A[1]), float(A[2])); sys.exit()
    import itertools; F_ = HERE/'out/ospar_edge.json'; O = json.load(open(F_, encoding='utf8'))['rows'] if F_.exists() else []; hs = float(A[1]) if len(A) > 1 else .5
    tg = lambda e: tagp if e == 411 else kv.get('w1', '17x3'); fw = HERE/f'out/oe_412_{hs:g}_{tg(412)}_{NC}.npz'; ZW = dict(np.load(fw)) if fw.exists() else None; ws = []
    for e in (411, 412, 355):
        fn = HERE/f'out/oe_{e}_{hs:g}_{tg(e)}_{NC}.npz'
        if not fn.exists() or (e == 412 and not ws): continue
        Z = dict(np.load(fn)); T_ = cKDTree(Z['P'][:, :3]); nn = T_.query_ball_point(Z['P'][:, :3], 1.0); NQ = max(map(len, nn)); print('  지름 2.0 mm 공 = 칸', NQ, '개, 부피로 친 지름', round((6*NQ*hs*hs*HY/np.pi)**(1/3), 2)); nb = len(Z['B']); wd = np.diff(Z['B'], axis=1)[:, 0]; best = {}; O = [q for q in O if (q['e'], q['h'], q['pad'], q['n']) != (e, hs, tg(e)+(FT if e == 411 else ''), NC)]; wi = iter(ws)
        for (M, V), dr, (go, wdry), gi, comp in itertools.product(((17.6, 62.), (19.1, 67.3)), (1, -1), (('풀', False), (0., False), (.1, True), (.2, True)), (.15, .25), (.8, 1/.75)):
            if e == 412: P, Q, mo = next(wi)
            else:
                P, Q, lam, key, mo = solve(Z, M, V, dr, 0. if go == '풀' else go, gi, comp, 25., e == 411, wdry, 150., go == '풀', ZW if e == 411 else None); pw = mo.pop('pw')
                if ZW and e == 411: ws.append((*pw, mo))
            v, t1, sy = stress(Z, P, Q); far = (Z['P'][:, 1] > 385) if e == 411 else (Z['P'][:, 1] < 437) if e == 412 else (Z['P'][:, 1] < 388); v = v*far; sy = sy*far; v = np.maximum(v, 1e-6); i = int(np.argmax(v)); r_ = Z['P'][:, 3]; k = v > .4*v.max(); av = np.array([v[q].mean() if len(q) >= .25*NQ else 0 for q in np.array(nn, object)[k]]); av = av if len(av) else np.zeros(1); ia = np.nonzero(k)[0][int(np.argmax(av))]; ou = r_ > RO+.8; io = int(np.argmax(v*ou)); pk = np.maximum(P, Q)/wd; j = int(np.argmax(pk))
            q = dict(e=e, h=hs, pad=tg(e)+(FT if e == 411 else ''), hub=tagp+FT, n=NC, M=M, V=V, dir=dr, go=go, w1_dry=wdry, gi=gi, comp=round(comp, 2), **mo, peak_N_mm=round(float(pk[j]), 1), peak_band=Z['B'][j].tolist(), end_N=round(float((P-Q)[:3].sum() if e == 355 else (P-Q)[:3].sum()), 1), sf_bearing=round(20*16/max(float(pk[j]), 1e-6), 2), cell=round(float(v[i]), 1), sf_cell=round(20/float(v[i]), 2), at=Z['P'][i].round(1).tolist(), off=round(float(v[io]), 1), sf_off=round(20/float(v[io]), 2), at_off=Z['P'][io].round(1).tolist(), avg2=round(float(av.max()), 1), sf_avg2=round(20/max(float(av.max()), 1e-6), 2), at_avg2=Z['P'][ia].round(1).tolist(), sf_layer2=round(11.4/max(float(max((sy[q].mean() for q in np.array(nn, object)[sy > .4*sy.max()] if len(q) >= .25*NQ), default=0)), 1e-6), 2), at_layer=Z['P'][int(np.argmax(sy*ou))].round(1).tolist(), sf_layer=round(11.4/max(float((sy*ou).max()), 1e-6), 2)); O.append(q); b = best.setdefault((M, go), {}); [b.__setitem__(c, q) for c in ('sf_cell', 'sf_off', 'sf_avg2', 'sf_layer', 'sf_layer2', 'sf_bearing') if c not in b or q[c] < b[c][c]]
        for M, b in best.items(): print('::', e, 'h', hs, 'pad', tg(e), 'n', NC, 'M', M, {c: (float(q[c]), q['at_avg2'] if c == 'sf_avg2' else q['at_layer'] if 'layer' in c else q['at_off'] if c == 'sf_off' else q['at'], q['dir'], q['comp'], q['peak_N_mm'], q['peak_band'][0], float(q['M_out'])) for c, q in b.items()}, flush=True)
    F_.write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), rows=O), ensure_ascii=False, indent=1, default=float), encoding='utf8')
