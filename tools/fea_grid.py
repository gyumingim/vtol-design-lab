"""격자 유한요소 (유한 칸 방법, 12-24): 망을 안 만들고 고른 20절점 육면체 칸 속을 n^3 잘게 나눠 재료를 채움 → 얇고 복잡한 출력 몸통도 됨.
작은 점마다 겉면까지 깊이를 재서 겉벽 (줄 수 x 0.5 mm) = PLA 100 %, 속 = 채움의 약한 강성, 밖 = 거의 0. 카본관은 축 방향만 단단한 재료로 따로."""
import os, fea_core as C, numpy as np, scipy.sparse as sp, trimesh, shapely, time
SLAB = float(os.environ.get('FEA_SLAB', 4e6))      # 칸을 만들 때 한 번에 보는 작은 점 수
GPU = os.environ.get('FEA_GPU', '0') == '1'      # 12-25: 1 이면 풀이를 GPU 로 (fea_gpu.py), 0 이면 전처럼 PARDISO
from shapely.geometry import Polygon
from scipy.spatial import cKDTree
CN = np.array([(x, y, z) for z in (-1, 1) for y in (-1, 1) for x in (-1, 1)]); EG = np.array([(x, y, z) for z in (-1, 0, 1) for y in (-1, 0, 1) for x in (-1, 0, 1) if (x == 0)+(y == 0)+(z == 0) == 1]); ND = np.vstack([CN, EG]).astype(float)
def shp(s):      # s (m, 3) -> N (m, 20), dN (m, 20, 3)
    s = np.atleast_2d(s); a = 1+s[:, None]*ND[None]; N = np.empty((len(s), 20)); d = np.empty((len(s), 20, 3)); c = slice(0, 8); t = (s[:, None]*ND[None, c]).sum(-1)-2; p = a[:, c].prod(-1); N[:, c] = p*t/8
    for q in range(3): r = [i for i in range(3) if i != q]; d[:, c, q] = ND[None, c, q]*(a[:, c][..., r].prod(-1)*t+p)/8
    for e in range(8, 20):
        q = int(np.where(ND[e] == 0)[0][0]); r = [i for i in range(3) if i != q]; b = 1-s[:, q]**2; f = a[:, e][:, r].prod(-1); N[:, e] = b*f/4; d[:, e, q] = -2*s[:, q]*f/4
        for k in r: o = [i for i in r if i != k][0]; d[:, e, k] = b*ND[e, k]*a[:, e, o]/4
    return N, d
def surf_samples(V, F, step=.6):
    t = trimesh.Trimesh(V, F, process=False); A = t.area_faces; ok = A > 1e-7; F = F[ok]; A = A[ok]; n = t.face_normals[ok] if len(t.face_normals) == len(ok) else np.cross(V[F[:, 1]]-V[F[:, 0]], V[F[:, 2]]-V[F[:, 0]])/(2*A[:, None]); T = V[F]; E = np.linalg.norm(T-np.roll(T, 1, 1), axis=2).max(1); P, N, W = [], [], []; k = np.maximum(1, np.ceil(E/step)).astype(int)
    for m in np.unique(k):      # 가느다란 삼각형도 고르게: 긴 변 기준으로 나눔, 많으면 무작위로 솎음
        f = np.where(k == m)[0]; ij = np.array([((3*i+1)/(3*m), (3*j+1)/(3*m)) for i in range(m) for j in range(m-i)]+[((3*i+2)/(3*m), (3*j+2)/(3*m)) for i in range(m-1) for j in range(m-1-i)]); a = np.repeat(A[f]/len(ij), len(ij)); keep = np.random.default_rng(0).random(len(a)) < np.clip(a/(step*step/6), .02, 1); fi = np.repeat(f, len(ij))[keep]; q = np.tile(ij, (len(f), 1))[keep]
        P.append(T[fi, 0]+(T[fi, 1]-T[fi, 0])*q[:, :1]+(T[fi, 2]-T[fi, 0])*q[:, 1:]); N.append(n[fi]); W.append(a[keep]/np.clip(a[keep]/(step*step/6), .02, 1))
    return np.vstack(P), np.vstack(N), np.concatenate(W)
def inside(V, F, xs, ys, zs):      # 점 격자가 도형 안인지 (x 마다 자름)
    t = trimesh.Trimesh(V, F, process=False); out = np.zeros((len(xs), len(ys), len(zs)), bool); yy, zz = np.meshgrid(ys, zs, indexing='ij'); L, Ts, _ = trimesh.intersections.mesh_multiplane(t, [0, 0, 0], [1, 0, 0], xs+1.7e-4)
    for i, (l, T) in enumerate(zip(L, Ts)):
        if len(l) == 0: continue
        T = np.asarray(T); W3 = np.zeros((len(l)*2, 4)); W3[:, :2] = l.reshape(-1, 2); W3[:, 3] = 1; P = (W3@T.T)[:, 1:3].reshape(-1, 2, 2)
        # 짝홀 규칙: 점에서 +z 로 쏜 선이 선분을 몇 번 지나는지 (y 칸마다)
        y0, y1 = P[:, 0, 0], P[:, 1, 0]; lo, hi = np.minimum(y0, y1), np.maximum(y0, y1); cnt = np.zeros((len(ys), len(zs)+1), np.int32); a = np.searchsorted(ys, lo); b = np.searchsorted(ys, hi)
        k = np.repeat(np.arange(len(P)), b-a); 
        if len(k) == 0: continue
        j = np.arange(len(k))-np.repeat(np.cumsum(b-a)-(b-a), b-a)+a[k]; zc = P[k, 0, 1]+(ys[j]-y0[k])/(y1[k]-y0[k])*(P[k, 1, 1]-P[k, 0, 1]); np.add.at(cnt, (j, np.searchsorted(zs, zc)), 1); out[i] = np.cumsum(cnt, 1)[:, :-1] % 2 == 1
    return out
def pack(rec):      # 적어 둔 점 힘을 같은 점끼리 더해 줄임 (경우가 30개 넘으면 메모리 5 GB 를 넘었음). -> (점, 힘)
    p = np.concatenate([a for a, _ in rec]).astype(np.float64); f = np.concatenate([b for _, b in rec]); k = (f != 0).any(1); p, f = p[k], f[k]; v = np.ascontiguousarray(p).view(np.dtype((np.void, 24))).ravel(); _, i, j = np.unique(v, return_index=True, return_inverse=True); j = j.ravel(); return p[i], np.stack([np.bincount(j, f[:, a], len(i)) for a in range(3)], 1)
class Grid:
    def __init__(g, V, F, h=3., n=None, walls=1, rho=.05, E=C.E_PLA, solid=None, tubes=(), true=None, org=None, name='', emod=None, lay=None):
        """walls, rho = 수 또는 f(점) → 벽 줄 수, 채움. solid = f(점) → 참이면 속이 참. lay = (층 쌓는 축, 위·아래 껍질 mm): 층과 나란한 면은 벽 줄이 아니라 위·아래 껍질만큼만 참 (12-25: 프리셋은 2겹 = 0.4 mm. 전에는 벽 두께만큼 참으로 봤음). tubes = [(축 0/1/2, 가운데 두 좌표, 안, 바깥 반지름, (자리 처음, 끝))] 카본."""
        t0 = time.time(); n = n or int(os.environ.get('FEA_N', 6)); V = np.asarray(V, float); F = np.asarray(F); g.h, g.n = h, n; lo = V.min(0)-1e-3 if org is None else np.asarray(org, float)-h*np.ceil((np.asarray(org)-V.min(0))/h+.01); D = np.maximum(1, np.ceil((V.max(0)-lo)/h+1e-6)).astype(int); g.lo, g.D = lo, D; d = h/n; g.d = d
        ax = [lo[i]+(np.arange(D[i]*n)+.5)*d for i in range(3)]; g.P, g.N, g.W = surf_samples(V, F, .6); tr = cKDTree(g.P); wk = int(os.environ.get('FEA_WORKERS', 2)); from scipy.ndimage import binary_dilation; ip = np.clip(np.floor((g.P-lo)/d).astype(np.int32), 0, D*n-1); io = np.argsort(ip[:, 0], kind='stable'); ix0 = ip[io, 0]
        if lay is not None: fl = np.abs(g.N[np.arange(len(g.P)), lay[0](g.P)] if callable(lay[0]) else g.N[:, lay[0]]) > .9; tl = [cKDTree(g.P[k]) if k.any() else None for k in (~fl, fl)]
        tG = .5*float(np.max(walls(g.P-.3*g.N))) if callable(walls) else .5*float(walls)      # 찾는 거리 한도는 온 도형의 가장 두꺼운 벽으로 (토막마다 다르면 값이 조금 달라짐)
        O = []; nb = max(1, int(SLAB//(D[1]*D[2]*n**3)))      # x 로 얇게 잘라 차례로 (메모리: 전에는 온 몸통을 한꺼번에)
        for cx0 in range(0, D[0], nb):
            x0, x1 = cx0*n, min(cx0+nb, D[0])*n; m0, m1 = max(x0-1, 0), min(x1+1, D[0]*n); I = inside(V, F, ax[0][x0:x1], ax[1], ax[2]); near = np.zeros((m1-m0, D[1]*n, D[2]*n), bool); q = ip[io[np.searchsorted(ix0, m0):np.searchsorted(ix0, m1)]]; near[q[:, 0]-m0, q[:, 1], q[:, 2]] = True
            near = binary_dilation(near, iterations=1)[x0-m0:x1-m0]; ix = np.argwhere(I | near)
            if len(ix) == 0: continue
            ins = I[tuple(ix.T)]; ix[:, 0] += x0; del I, near; p = np.stack([ax[i][ix[:, i]] for i in range(3)], 1); w_ = walls(p) if callable(walls) else np.full(len(p), float(walls)); r_ = rho(p) if callable(rho) else np.full(len(p), float(rho)); tm = w_*.5; tM = max(tG, float(tm.max()))
            q = np.empty(len(p)); ok = np.empty(len(p), bool)
            for a in range(0, len(p), 2000000):      # 토막으로 (메모리: 한꺼번에 하면 칸 안 12 에서 5 GB 넘음)
                b = slice(a, a+2000000); dd, i = tr.query(p[b], k=3, workers=wk, distance_upper_bound=tM+1.2); o_ = np.isfinite(dd); i = np.where(o_, i, 0); q_ = -np.einsum('mkx,mkx->mk', p[b][:, None]-g.P[i], g.N[i]); q[b] = np.where(o_ & (dd < dd[:, :1]+.5), np.abs(q_), 1e9).min(1); ok[b] = o_[:, 0]
            sg = np.where(ins, 1, -1); sd = np.where(ok, sg*q, np.where(ins, 1e9, -1e9))
            cov = np.clip(sd/d+.5, 0, 1); skin = cov-np.clip((sd-tm)/d+.5, 0, 1)
            if lay is not None:
                q_ = np.zeros(len(p))
                for tk, t_ in zip(tl, (tm, lay[1](p) if callable(lay[1]) else np.full(len(p), lay[1]))):
                    if tk is not None: D_ = tk.query(p, workers=wk, distance_upper_bound=float(t_.max())+1.)[0]; q_ = np.maximum(q_, np.clip((t_-D_)/d+.5, 0, 1))
                skin = np.where(ins | (cov > 0), np.minimum(cov, q_), 0)
            if solid is not None: k = solid(p); skin = np.where(k, cov, skin)
            ti = np.zeros(len(p), int)
            for m, (axi, c0, r0, r1, *lim) in enumerate(tubes): o = [i for i in range(3) if i != axi]; rr = np.hypot(p[:, o[0]]-c0[0], p[:, o[1]]-c0[1]); on = (rr > r0-d/2) & (rr < r1+d/2) & (cov > 0) & ((p[:, axi] > lim[0]) & (p[:, axi] < lim[1]) if lim else True); ti[on] = m+1; skin[on] = 0
            e = E*skin+C.core_E(r_, E)*(cov-skin); e[ti > 0] = 0; e = e if emod is None else emod(p, e, cov); cell = ix//n; sub = ix % n; key = np.ravel_multi_index(cell.T, D); ck, inv = np.unique(key, return_inverse=True); vol = np.bincount(inv, cov); good = vol > .004*n**3; m_ = np.cumsum(good)-1; ck = ck[good]; keep = good[inv]; inv = m_[inv[keep]]; sb = np.ravel_multi_index(sub[keep].T, (n,)*3); nc = len(ck); o = [np.zeros((nc, n**3), t) for t in (np.float32, np.float32, bool, np.int8)]
            for a, v in zip(o, (e[keep], cov[keep], skin[keep] > .5, ti[keep]*(cov[keep] > .3))): a[inv, sb] = v
            O.append([ck]+o)
        g.ck, g.Ee, g.cov, g.skin, g.tb = [np.concatenate([o.pop(0) for o in O]) for _ in range(5)]; nc = len(g.ck); g.cell = np.stack(np.unravel_index(g.ck, D), 1); g.tubes = tubes; g.E = E; g.tbs = g.tubescale(true)
        q_ = g.P-.3*g.N; g.tw = .5*(walls(q_) if callable(walls) else np.full(len(q_), float(walls)))      # 겉면 점마다 출력 벽 두께 mm (fea_surf 가 씀)
        if lay is not None: g.tw = np.where(np.abs(g.N[np.arange(len(g.P)), lay[0](g.P)] if callable(lay[0]) else g.N[:, lay[0]]) > .9, lay[1](q_) if callable(lay[1]) else lay[1], g.tw)
        if solid is not None: g.tw = np.where(solid(q_), 99., g.tw)
        r3 = D*2+1; nid = ((g.cell[:, None]*2)+(ND[None]+1)).astype(np.int64); k = np.ravel_multi_index(nid.reshape(-1, 3).T, r3); u, i = np.unique(k, return_inverse=True); g.con = i.reshape(nc, 20); g.nn = len(u); g.X = np.stack(np.unravel_index(u, r3), 1)*h/2+lo; c1 = (np.arange(n)+.5)/n*2-1; g.sub = np.array([(a, b, c) for a in c1 for b in c1 for c in c1]); g.cx = lo+(g.cell+.5)*h; g.look = {int(q): i for i, q in enumerate(g.ck)}
        g.mass = float(g.cov.sum()*d**3); g.extra = []; print(f'칸 {name}: h {h}, 칸 {nc}, 마디 {g.nn}, 부피 {g.mass:.0f} (도형 {trimesh.Trimesh(V, F, process=False).volume:.0f}), {time.time()-t0:.0f}s', flush=True)
    def pts(g, i=slice(None)): return g.cx[i][:, None]+g.sub[None]*g.h/2
    def B(g, s): d = shp(s)[1]*2/g.h; return C.Bmat(d)[..., :] if d.shape[1] == 10 else _B(d)
    def base(g, Cm):      # 작은 칸마다의 강성 (n^3, 1830)
        q = 1/np.sqrt(3)/g.n; iu = np.triu_indices(60); K = 0
        for a in (-q, q):
            for b in (-q, q):
                for c in (-q, q): B = _B(shp(g.sub+[a, b, c])[1]*2/g.h); K = K+np.einsum('sai,ab,sbj->sij', B, Cm, B, optimize=True)*(g.d**3/8)
        return K[:, iu[0], iu[1]]
    def tubescale(g, true=None):      # 격자 속 관은 잔 칸만큼 두꺼움 (Ø22/20 이 넓이 1.3~1.5 배): 진짜 넓이 / 격자 넓이를 강성에 곱함 (12-25). true = 관마다 (안, 바깥 반지름), 없으면 tubes 의 값
        if os.environ.get('FEA_TUBE') == 'old': return [1.]*len(g.tubes)      # 견줌용: 단면 보정 전처럼 (12-25)
        o = []
        for m, t in enumerate(g.tubes):
            c, s = np.where(g.tb == m+1); r0, r1 = true[m] if true else (max(t[2], 0.), t[3])
            if not len(c): o.append(1.); continue
            k = g.cell[c, t[0]]*g.n+np.unravel_index(s, (g.n,)*3)[t[0]]; w = np.unique(k, return_counts=True)[1]; w = np.median(w[w > .5*w.max()])*g.d**2; full = g.cov[c, s].mean() > .6; o.append(float(np.pi*(r1**2-r0**2)/w) if full and w > .6*np.pi*(r1**2-r0**2) else 1.)      # 반 잘린 상자에서는 안 곱함
        return o
    def bridge(g, vmin=.02):      # 틈을 이은 칸 번호: 칸 하나 안에 서로 안 닿는 살 두 덩이 (작은 쪽도 칸의 2 % 넘음). 있으면 그 틈은 붙은 것처럼 풀림
        from scipy.ndimage import label; f = g.cov.mean(1); o = []
        for i in np.where((f > 2*vmin) & (f < .98))[0]:
            L, k = label(g.cov[i].reshape((g.n,)*3) > .5)
            if k > 1 and np.sort(np.bincount(L.ravel())[1:])[-2] > vmin*g.n**3: o.append(i)
        return np.array(o, int)
    def locate(g, p):      # 점 -> (칸 번호, 자리좌표). 밖이면 가장 가까운 칸
        c = np.clip(np.floor((p-g.lo)/g.h).astype(int), 0, g.D-1); k = np.ravel_multi_index(c.T, g.D); i = np.searchsorted(g.ck, k); i = np.minimum(i, len(g.ck)-1); bad = g.ck[i] != k
        if bad.any(): i[bad] = cKDTree(g.cx).query(p[bad])[1]
        return i, np.clip((p-g.cx[i])*2/g.h, -1.05, 1.05)
    def spring(g, p, k, dirs=None):      # 점마다 바닥 스프링 k N/mm (dirs 있으면 그 방향만)
        i, s = g.locate(p); N = shp(s)[0]; k = np.broadcast_to(k, len(p)).astype(float); D = np.eye(3)[None]*k[:, None, None] if dirs is None else np.einsum('n,ni,nj->nij', k, dirs, dirs); g.extra.append((i, N, D))
    def solve_setup(g, void=2e-5, raw=False):
        if GPU and not raw: import sys, fea_gpu; [setattr(sys.modules['fea_surf'], k_, getattr(fea_gpu, k_)) for k_ in ('at', 'thick') if 'fea_surf' in sys.modules]; g.S = fea_gpu.Solver(g, void); print(f'  GPU 준비 {3*g.S.nn} 자유도, {g.S.setup_s:.0f}s {g.S.t}, 거친 상자 {g.S.box:.0f} mm x {g.S.na}', flush=True); return g
        t0 = time.time(); iu = np.triu_indices(60); B0 = g.base(C.C0); Ke = np.concatenate([(g.Ee[a:a+4000].astype(float)+void*g.E)@B0 for a in range(0, len(g.Ee), 4000)])
        for m, tb in enumerate(g.tubes):
            c = np.where((g.tb == m+1).any(1))[0]; Ke[c] += (g.tb[c] == m+1).astype(float)@g.base(C.cf(tb[0]))*g.tbs[m]
        for i, N, D in g.extra:
            for a in range(0, len(i), 5000): s = slice(a, a+5000); Q = np.einsum('ma,mxy,mb->maxby', N[s], D[s], N[s]).reshape(-1, 60, 60); np.add.at(Ke, i[s], Q[:, iu[0], iu[1]])
        d = (g.con[:, :, None]*3+np.arange(3)).reshape(-1, 60); a, b = d[:, iu[0]].astype(np.int32), d[:, iu[1]].astype(np.int32); A = sp.coo_matrix((Ke.ravel(), (np.minimum(a, b).ravel(), np.maximum(a, b).ravel())), shape=(3*g.nn,)*2); del Ke, a, b, d; A = A.tocsr(); A.sum_duplicates()
        if raw: return A
        if getattr(g, 'mate', None) is not None:      # 나사로만 묶인 다른 부품 (뚜껑): 나사마다 두 쪽 자리의 평균 변위를 스프링으로 이음 (면끼리는 안 닿는다고 봄 = 나쁜 쪽)
            L = g.mate; B = L.solve_setup(raw=True); n0 = 3*g.nn; T = []; g.tl = []
            for pa, wa, pb, wb, k in g.ties:
                va = np.bincount(g.con[(i := g.locate(pa))[0]].ravel(), (shp(i[1])[0]*wa[:, None]/wa.sum()).ravel(), minlength=g.nn); vb = np.bincount(L.con[(i := L.locate(pb))[0]].ravel(), (shp(i[1])[0]*wb[:, None]/wb.sum()).ravel(), minlength=L.nn); na, nb = np.where(va)[0], np.where(vb)[0]; g.tl.append((na, va[na], nb, vb[nb], np.asarray(k, float)))
                for a in range(3): d = np.r_[na*3+a, n0+nb*3+a]; v = np.r_[va[na], -vb[nb]]; M = np.triu(np.outer(v, v)*k[a]); r, c = np.nonzero(M); T.append((d[r], d[c], M[r, c]))
            N = n0+3*L.nn; A = A.tocoo(); B = B.tocoo(); A = sp.coo_matrix((np.concatenate([A.data, B.data]+[t[2] for t in T]), (np.concatenate([A.row, B.row+n0]+[t[0] for t in T]), np.concatenate([A.col, B.col+n0]+[t[1] for t in T]))), shape=(N, N)).tocsr(); A.sum_duplicates()
        g.S = C.Solver(A); print(f'  분해 {3*g.nn} 자유도, {time.time()-t0:.0f}s, 남은 RAM {C.psutil.virtual_memory().available/2**30:.0f} GB', flush=True); return g
    def fpoint(g, p, f):      # 점 힘 (m, 3) -> 마디 힘
        if getattr(g, 'rec', None) is not None: a_ = np.atleast_2d(p); g.rec.append((a_, np.broadcast_to(np.atleast_2d(f), a_.shape).copy()))      # 부분 확대에서 같은 힘을 다시 넣으려고 적어 둠
        if GPU: import fea_gpu; return fea_gpu.fpoint(g, np.atleast_2d(p), np.atleast_2d(f))
        i, s = g.locate(np.atleast_2d(p)); N = shp(s)[0]; F = np.zeros((g.nn, 3)); np.add.at(F, g.con[i], N[..., None]*np.atleast_2d(f)[:, None]); return F
    def patch(g, mask, F, Mo, o):      # 겉면 점 무리에 합힘 F, 점 o 둘레 합모멘트 Mo 를 고르게
        p, w = g.P[mask], g.W[mask]; assert len(p) > 5, '점 없음'; r = p-np.asarray(o, float); H = np.zeros((len(p), 3, 6)); H[:, 0, 0] = H[:, 1, 1] = H[:, 2, 2] = 1; H[:, 0, 4] = r[:, 2]; H[:, 0, 5] = -r[:, 1]; H[:, 1, 3] = -r[:, 2]; H[:, 1, 5] = r[:, 0]; H[:, 2, 3] = r[:, 1]; H[:, 2, 4] = -r[:, 0]
        c = np.linalg.lstsq(np.einsum('nai,n,naj->ij', H, w, H), np.r_[F, Mo].astype(float), rcond=1e-9)[0]; return g.fpoint(p, np.einsum('nai,i->na', H, c)*w[:, None])
    def bore(g, ax, c, r, a0, a1, F, Mo, tol=.35):      # 구멍 (축 ax = 0/1/2 또는 방향, c = 축 위 점) 을 관이 누름: 길이 따라 곧은 분포, 둘레는 cos, 닿는 쪽만. F, Mo = 구멍 가운데 둘레 (축 방향 성분은 뺌)
        e = np.eye(3)[ax] if np.ndim(ax) == 0 else np.asarray(ax, float)/np.linalg.norm(ax); c = np.asarray(c, float); c = np.insert(c, ax, 0) if len(c) == 2 else c; d = g.P-c; A = d@e; d = d-A[:, None]*e; rr = np.linalg.norm(d, axis=1); k = np.where((np.abs(rr-r) < tol) & (A > a0) & (A < a1) & ((d*g.N).sum(1) < 0))[0]; assert len(k) > 20, '구멍 점 없음'
        a0, a1 = A[k].min()-.1, A[k].max()+.1; am = (a0+a1)/2; L = a1-a0; a = A[k]-am; F = np.asarray(F, float); F = F-e*(F@e); ql = F[None]/L+12*np.cross(Mo, e)[None]*a[:, None]/L**3; u = d[k]/rr[k][:, None]; act = np.clip((u*ql).sum(1), 0, None); nb = max(6, int(L/3)); b = np.minimum(((a+L/2)/L*nb).astype(int), nb-1); s = np.bincount(b, g.W[k]*act*act/np.maximum((ql**2).sum(1), 1e-12), minlength=nb); f = u*(act*g.W[k]/np.maximum(s[b], 1e-9)*(L/nb))[:, None]; return g.fpoint(g.P[k], f), f.sum(0)
    def tubefit(g, ax, c, r, a0, a1, F, Mo, tol=.2):
        """구멍 (축 ax, 가운데 c) 을 곧고 단단한 관이 미는 누름 힘. 누름 = 관이 다가온 깊이에 비례 (밀기만, 당김 없음). 관의 옆 옮김 2 + 기울기 2 를 합힘 F, c 둘레 합모멘트 Mo 에 딱 맞을 때까지 뉴턴법으로 품.
        bore 는 '구멍 점이 힘 방향 좌우로 똑같고 길이 따라 빠진 데가 없다' 고 봐서, 45도 지붕으로 깎은 구멍·O링 홈이 있는 다리 모서리에서 옆힘 방향이 10도 틀어졌음 (12-24)."""
        e = np.asarray(ax, float)/np.linalg.norm(ax); d = g.P-np.asarray(c, float); A = d@e; d = d-A[:, None]*e; rr = np.linalg.norm(d, axis=1); k = np.where((np.abs(rr-r) < tol) & (A > a0) & (A < a1) & ((d*g.N).sum(1) < 0))[0]; assert len(k) > 100, '구멍 점 없음'
        t1 = np.cross(e, [0, 1., 0] if abs(e[1]) < .9 else [1., 0, 0]); t1 /= np.linalg.norm(t1); t2 = np.cross(e, t1); L = a1-a0; u = d[k]/rr[k][:, None]; a = A[k]/L; J = np.stack([u@t1, u@t2, a*(u@t1), a*(u@t2)], 1); F = np.asarray(F, float); Mo = np.asarray(Mo, float); b = np.array([F@t1, F@t2, (Mo@t2)/L, -(Mo@t1)/L]); w = g.W[k]; q = np.linalg.solve((J*w[:, None]).T@J*.5, b); f_ = lambda q_: .5*(w*np.clip(J@q_, 0, None)**2).sum()-b@q_
        for _ in range(200):
            p = np.clip(J@q, 0, None); R = (J*(w*p)[:, None]).sum(0)-b
            if np.abs(R).max() < 1e-6*np.abs(b).max(): break
            m = p > 0; s = np.linalg.solve((J[m]*w[m][:, None]).T@J[m]+1e-9*w.sum()*np.eye(4), -R); t = 1.
            while f_(q+t*s) > f_(q)+1e-4*t*(R@s) and t > 1e-8: t /= 2
            q = q+t*s
        else: raise AssertionError(('tubefit 안 풀림', R, b))
        f = u*(p*w)[:, None]; Fo = f.sum(0); Mg = np.cross(d[k]+A[k][:, None]*e, f).sum(0); assert np.linalg.norm(Fo-(F-e*(F@e))) < 1e-3*np.linalg.norm(F)+1e-6 and np.linalg.norm((Mg-Mo)-e*((Mg-Mo)@e)) < 1e-3*(np.linalg.norm(Mo)+np.linalg.norm(F)*L)+1e-3, (Fo, F, Mg, Mo); g.pmax = float(p.max()); return g.fpoint(g.P[k], f), Fo
    def body(g, rho, acc):      # 자기 무게 (kg/mm3 x 덮음) x 가속도 (N/kg)
        N = shp(g.sub)[0]; w = np.bincount(g.con.ravel(), (np.concatenate([g.cov[a:a+4096]@N for a in range(0, len(g.cov), 4096)])*rho*g.d**3).ravel(), minlength=g.nn); return w[:, None]*np.asarray(acc, float)[None]
    def solve(g, F):
        F = (np.asarray(F).reshape(-1, 3*g.nn) if np.ndim(F) != 2 or np.shape(F)[1] == 3 else F).reshape(-1, 3*g.nn); L = getattr(g, 'mate', None)
        if L is None: return g.S(F.T).T.reshape(-1, g.nn, 3)
        U = g.S(np.hstack([F, np.zeros((len(F), 3*L.nn))]).T).T.reshape(len(F), -1, 3); g.Um = U[:, g.nn:]; U = U[:, :g.nn]
        g.tf = np.array([[k*(vb@ul[nb]-va@u[na]) for na, va, nb, vb, k in g.tl] for u, ul in zip(U, g.Um)]); return U      # tf = 나사마다 뚜껑이 몸통에 주는 힘 (경우, 나사, 3)
    def stress(g, u, cells=None, dev=False):      # 작은 칸마다 응력 (c, n^3, 6) MPa. 출력 재료만 (카본 0). dev = GPU 에 둔 채로 (hot 이 그대로 받음)
        if GPU and cells is None: import fea_gpu; S = fea_gpu.stress(g, u); return S if dev else S.cpu().numpy()
        cells = np.arange(len(g.ck)) if cells is None else cells; B = np.einsum('ab,sbi->sai', C.C0, _B(shp(g.sub)[1]*2/g.h)); return (np.einsum('sai,ci->csa', B, u[g.con[cells]].reshape(len(cells), 60), optimize=True)*g.E).astype(np.float32)
def _B(d):
    B = np.zeros((len(d), 6, d.shape[1]*3)); x, y, z = d[..., 0], d[..., 1], d[..., 2]; B[:, 0, 0::3] = x; B[:, 1, 1::3] = y; B[:, 2, 2::3] = z; B[:, 3, 1::3] = z; B[:, 3, 2::3] = y; B[:, 4, 0::3] = z; B[:, 4, 2::3] = x; B[:, 5, 0::3] = y; B[:, 5, 1::3] = x; return B
def refill(g, f, name, keep=None):
    """12-25: 칸의 재료를 G-code 에서 잰 것 (gcode_fill.py 의 npz) 으로 바꿈. 벽·껍질·꽉 채운 선 = 칸에 놓인 몫 x E, 성긴 채움 = 0.3 rho^1.5 E. keep(점) → 그대로 둘 곳 (에폭시 틈). g.lo 는 0.5 의 배수여야 함 (org=(0, 0, 0)).
    돌려줌 = 꽉 찬 선 부피 (해석, G-code). 해석이 더 많으면 멈춤."""
    from scipy.ndimage import uniform_filter as uf; S, G_, lo = f[name+'_solid'], f[name+'_sparse'], f[name+'_lo']; n = g.n; assert abs(g.d-.5) < 1e-9; G0 = G_; dense = uf(S+G0, 5) > .85; S = S+np.where(dense, G0, 0); G0 = np.where(dense, 0, G0); s0 = np.minimum(S, 1)
    rho = np.minimum(uf(G0, 11)/np.maximum(uf(np.where(uf(G0, 7) > 1e-3, 1-s0, 0), 11), .05), 1); sc = np.stack(np.unravel_index(np.arange(n**3), (n,)*3), 1); J = g.cell[:, None]*n+sc[None]+np.round((g.lo-lo)/.5).astype(int); ok = np.all((J >= 0) & (J < S.shape), 2); at = lambda A: np.where(ok, A[tuple(np.clip(J, 0, np.array(S.shape)-1).reshape(-1, 3).T)].reshape(ok.shape), 0)
    fs, fr = at(s0), at(rho); cv = g.cov; e = g.E*fs+C.core_E(fr, g.E)*np.clip(cv-fs, 0, 1); k = g.tb > 0
    if keep is not None: k = k | keep(g.pts().reshape(-1, 3)).reshape(k.shape) & (cv > .3)
    g.Ee = np.where(k, g.Ee, e).astype(np.float32); g.skin = ~k & (fs > .3); g.cov = np.where(g.skin, 1, cv).astype(np.float32); used, real = float(fs[~k].sum())*.125, float(S.sum())*.125; print(f'  G-code 재료: 꽉 찬 선 해석 {used:.0f} / G-code {real:.0f} mm3 = {used/real:.3f}, 성긴 채움 평균 {float(fr[~k & (cv > .5) & (fs < .3)].mean()):.2f}', flush=True); assert used <= real*1.005; return used, real
def hot(g, S, nL, excl=None, R=2., only=None, si=C.S_IN, sl=C.S_LAY):
    """겉벽 점에서 (층 안, 층 사이) 가장 센 곳. 값 = 반지름 R 안 평균 텐서 (모서리 특이점에 덜 흔들림), 꼭대기 = 한 점 값. excl = f(점) → 뺄 곳 (힘을 넣은 자리)."""
    if GPU and os.environ.get('FEA_GPU_HOT', '1') == '1': import fea_gpu; return fea_gpu.hot(g, S, nL, excl, R, only, si, sl)
    if not isinstance(S, np.ndarray): S = S.cpu().numpy()
    p = g.pts(); m = g.skin & (g.cov > .6)
    for fn, inv in ((excl, True), (only, False)):
        if fn is not None: i = np.where(m); m[i] = fn(p[i]) != inv
    c = np.where(m); P = p[c]; T = S[c]; a, b = C.measure(T, nL); o = {}; sk = g.skin & (g.cov > .6); ca = np.where(sk); Pa = p[ca]; Ta = S[ca]; tr = cKDTree(Pa)
    for nm, v, lim in (('층 안', a, si), ('층 사이', b, sl)):
        if len(v) == 0: continue
        k = np.argsort(-v)[:3000]; k = k[::max(1, len(k)//600)]; q = tr.query_ball_point(P[k], R, workers=2); A = np.array([Ta[i].mean(0) for i in q]); w = C.measure(A, nL)[0 if nm == '층 안' else 1]; j = int(w.argmax()); o[nm] = dict(MPa=round(float(w[j]), 1), 안전율=round(float(lim/w[j]), 2), 자리=P[k[j]].round(1).tolist(), 한점꼭대기MPa=round(float(v[k].max()), 1), p999=round(float(np.percentile(v, 99.9)), 1))
    return o
