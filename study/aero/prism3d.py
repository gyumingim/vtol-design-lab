"""겉면 삼각형 -> 벽 층 프리즘 + 바깥 사면체 -> SU2. python prism3d.py <이름> <크기배율> [첫 칸 mm] [바깥 두께 mm]
층 두께는 오목한 구석·좁은 틈에서 저절로 줄이고, 뒤집힌 프리즘·겉 겹침이 0 이 될 때까지 줄임."""
from aerolib import *; import numba as nb, gmsh, time; from scipy.spatial import cKDTree
def facen(P, F): c = P[F]; n = np.cross(c[:, 1]-c[:, 0], c[:, 2]-c[:, 0]); return n
def normals(P, F, sym, it=30):      # 둘레 면 모두와 가장 잘 맞는 방향
    n = facen(P, F); n /= np.maximum(np.linalg.norm(n, axis=1), 1e-30)[:, None]; c = P[F]; ang = np.stack([np.arccos(np.clip(np.einsum('ij,ij->i', *(lambda a, b: (a/np.linalg.norm(a, axis=1)[:, None], b/np.linalg.norm(b, axis=1)[:, None]))(c[:, (k+1) % 3]-c[:, k], c[:, (k+2) % 3]-c[:, k])), -1, 1)) for k in range(3)], 1); w = ang.copy(); N = None
    for _ in range(it):
        N = np.zeros_like(P); [np.add.at(N, F[:, k], n*w[:, k:k+1]) for k in range(3)]; N[sym, 1] = 0; N /= np.maximum(np.linalg.norm(N, axis=1), 1e-30)[:, None]; d = np.einsum('ij,ikj->ik', n, N[F]); w = w*(1+1.5*np.clip(.9-d, 0, 2)); s = np.zeros(len(P)); [np.add.at(s, F[:, k], w[:, k]) for k in range(3)]; w /= s[F]
    m = np.full(len(P), 1.); [np.minimum.at(m, F[:, k], d[:, k]) for k in range(3)]; return N, m
def edges(F): e = np.sort(np.vstack([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]]), 1); return np.unique(e, axis=0)
@nb.njit(cache=True)
def limit(d, e, l, g, it):      # 이웃 사이 기울기 제한
    for _ in range(it):
        ch = 0
        for k in range(len(e)):
            a, b = e[k]; q = g*l[k]
            if d[a] > d[b]+q: d[a] = d[b]+q; ch += 1
            if d[b] > d[a]+q: d[b] = d[a]+q; ch += 1
        if ch == 0: break
    return d
@nb.njit(cache=True)
def tri_hit(p, q, a, b, c):      # 선분 pq 가 삼각형을 지나나
    e1 = b-a; e2 = c-a; d = q-p; h = np.array([d[1]*e2[2]-d[2]*e2[1], d[2]*e2[0]-d[0]*e2[2], d[0]*e2[1]-d[1]*e2[0]]); A = e1[0]*h[0]+e1[1]*h[1]+e1[2]*h[2]
    if abs(A) < 1e-14: return False
    f = 1/A; s = p-a; u = f*(s[0]*h[0]+s[1]*h[1]+s[2]*h[2])
    if u < -1e-9 or u > 1+1e-9: return False
    r = np.array([s[1]*e1[2]-s[2]*e1[1], s[2]*e1[0]-s[0]*e1[2], s[0]*e1[1]-s[1]*e1[0]]); v = f*(d[0]*r[0]+d[1]*r[1]+d[2]*r[2])
    if v < -1e-9 or u+v > 1+1e-9: return False
    t = f*(e2[0]*r[0]+e2[1]*r[1]+e2[2]*r[2]); return t > -1e-9 and t < 1+1e-9
@nb.njit(cache=True)
def grid_hits(P, E, F, h, lo, nx, ny, nz, start, items):
    bad = np.zeros(len(P), nb.boolean); n = 0
    for k in range(len(E)):
        p, q = P[E[k, 0]], P[E[k, 1]]; a = np.minimum(p, q); b = np.maximum(p, q); i0 = ((a-lo)/h).astype(np.int64); i1 = ((b-lo)/h).astype(np.int64)
        for x in range(i0[0], i1[0]+1):
            for y in range(i0[1], i1[1]+1):
                for z in range(i0[2], i1[2]+1):
                    c = (x*ny+y)*nz+z
                    for j in range(start[c], start[c+1]):
                        t = items[j]; f = F[t]
                        if f[0] == E[k, 0] or f[1] == E[k, 0] or f[2] == E[k, 0] or f[0] == E[k, 1] or f[1] == E[k, 1] or f[2] == E[k, 1]: continue
                        if tri_hit(p, q, P[f[0]], P[f[1]], P[f[2]]): bad[E[k, 0]] = bad[E[k, 1]] = bad[f[0]] = bad[f[1]] = bad[f[2]] = True; n += 1
    return bad, n
def selfhit(P, F, E, h=6.):
    lo = P.min(0)-1; nn = ((P.max(0)+1-lo)/h).astype(np.int64)+1; a = ((P[F].min(1)-lo)/h).astype(np.int64); b = ((P[F].max(1)-lo)/h).astype(np.int64); C, I = [], []
    s = (b-a+1).prod(1); one = s == 1; C.append((a[one, 0]*nn[1]+a[one, 1])*nn[2]+a[one, 2]); I.append(np.where(one)[0])
    for t in np.where(~one)[0]:
        g = np.stack(np.meshgrid(*[np.arange(a[t, k], b[t, k]+1) for k in range(3)], indexing='ij'), -1).reshape(-1, 3); C.append((g[:, 0]*nn[1]+g[:, 1])*nn[2]+g[:, 2]); I.append(np.full(len(g), t))
    C, I = np.concatenate(C), np.concatenate(I); o = np.argsort(C); start = np.searchsorted(C[o], np.arange(nn.prod()+1)); return grid_hits(P, E, F, h, lo, *nn, start, I[o])
def layers(P, F, y1=.02, H=7.0, r=None, n=None, g=.30, log=print):
    sym = P[:, 1] < 1e-6; E = edges(F); el = np.linalg.norm(P[E[:, 0]]-P[E[:, 1]], axis=1); N, vis = normals(P, F, sym); log('법선 가장 나쁜 cos', round(vis.min(), 3), '(<0.2:', int((vis < .2).sum()), ')')
    for _ in range(3):      # 법선 고르게 (면을 등지지 않게)
        A = N.copy(); np.add.at(A, E[:, 0], .3*N[E[:, 1]]); np.add.at(A, E[:, 1], .3*N[E[:, 0]]); A[sym, 1] = 0; A /= np.linalg.norm(A, axis=1)[:, None]; fn = facen(P, F); fn /= np.linalg.norm(fn, axis=1)[:, None]; d = np.einsum('ij,ikj->ik', fn, A[F]); m = np.full(len(P), 1.); [np.minimum.at(m, F[:, k], d[:, k]) for k in range(3)]; ok = m > np.minimum(.6, vis*.95); N[ok] = A[ok]; vis = np.where(ok, m, vis)
    T_ = cKDTree(P); d = np.full(len(P), H); sm = np.zeros(len(P)); ct = np.zeros(len(P)); np.add.at(sm, E.ravel(), np.repeat(el, 2)); np.add.at(ct, E.ravel(), 1); le = sm/ct
    for t in np.linspace(.1, 1.8, 18)*H:      # 막힘: 법선으로 t 나가서 가장 가까운 겉면이 0.6 t 보다 가까우면 그 앞에서 멈춤
        D, _ = T_.query(P+N*t, workers=2); hit = D < .6*t-.0*le; d = np.where(hit, np.minimum(d, .33*t), d)
    d = np.maximum(d, .15); d = np.minimum(d, 2.5*le+1.2); d = limit(d, E, el, g, 200)
    if r is None: r = 1.28
    n = n or int(np.ceil(np.log(1+H*(r-1)/y1)/np.log(r))); s = (r**np.arange(n+1)-1)/(r**n-1); log('층', n, '늘림', r)
    for it in range(60):
        Q = P+N*d[:, None]; f0 = facen(P, F); f0 /= np.linalg.norm(f0, axis=1)[:, None]; bad = np.zeros(len(P), bool); ab = 0
        for t in (.0, .5, 1.):      # 프리즘이 안 뒤집히나: 바닥·가운데·위 삼각형과 세 옆 변
            R = P+N*(d*t)[:, None]; fn = facen(R, F); a0 = np.linalg.norm(fn, axis=1); fn /= np.maximum(a0, 1e-30)[:, None]; q = (np.einsum('ij,ikj->ik', fn, N[F]) < .08).any(1) | (np.einsum('ij,ij->i', fn, f0) < .25); ab += q.sum(); bad[F[q].ravel()] = True
        hb, nh = selfhit(Q, F, E); bad |= hb
        if it % 5 == 0 or not bad.any(): log(it, '나쁜 프리즘', int(ab), '겹침', int(nh), '최소 두께', round(d.min(), 3))
        if not bad.any(): break
        d[bad] *= .7; d = limit(d, E, el, g, 200)
    else: raise SystemExit('층을 못 만듦')
    return N, d, s, vis
def volume_mesh(P, F, Q, h, name, bx=None):
    """바깥 층 Q 와 먼 상자 사이 사면체. 상자 = 앞 6 m, 뒤 10 m, 위아래·옆 7 m."""
    B = bx or dict(x0=-6000., x1=10000., y1=7000., z=7000.); e = np.sort(np.vstack([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]]), 1); ue, c = np.unique(e, axis=0, return_counts=True); op = ue[c == 1]; nx = {}
    for a, b in op: nx.setdefault(a, []).append(b); nx.setdefault(b, []).append(a)
    loops, seen = [], set()
    for a in nx:
        if a in seen: continue
        L = [a]; seen.add(a); p = a; 
        while True:
            w = [v for v in nx[p] if v not in seen]
            if not w: break
            p = w[0]; seen.add(p); L.append(p)
        loops.append(L)
    print('대칭면 고리', [len(l) for l in loops], flush=True)
    gmsh.initialize(); O = lambda k, v: gmsh.option.setNumber(k, v); O('General.Terminal', 0); O('General.NumThreads', 2); g = gmsh.model.geo; gmsh.model.add('a'); cl = []
    for L in loops: p = [g.addPoint(*Q[i]) for i in L]; l = [g.addLine(p[i], p[(i+1) % len(p)]) for i in range(len(p))]; [g.mesh.setTransfiniteCurve(q, 2) for q in l]; cl.append(g.addCurveLoop(l))
    X = [(B['x0'], 0, -B['z']), (B['x1'], 0, -B['z']), (B['x1'], 0, B['z']), (B['x0'], 0, B['z'])]; a = [g.addPoint(*p) for p in X]; b = [g.addPoint(p[0], B['y1'], p[2]) for p in X]; la = [g.addLine(a[i], a[(i+1) % 4]) for i in range(4)]; lb = [g.addLine(b[i], b[(i+1) % 4]) for i in range(4)]; lc = [g.addLine(a[i], b[i]) for i in range(4)]
    sy = g.addPlaneSurface([g.addCurveLoop(la)]+cl); fs = [g.addPlaneSurface([g.addCurveLoop(lb)])]+[g.addPlaneSurface([g.addCurveLoop([la[i], lc[(i+1) % 4], -lb[i], -lc[i]])]) for i in range(4)]; g.synchronize()
    step = max(1, len(Q)//60000); T_ = cKDTree(Q); el = np.zeros(len(Q)); ct = np.zeros(len(Q)); E = edges(F); ln = np.linalg.norm(Q[E[:, 0]]-Q[E[:, 1]], axis=1); np.add.at(el, E.ravel(), np.repeat(ln, 2)); np.add.at(ct, E.ravel(), 1); el /= ct
    # 크기 = 격자 틀에서 미리 계산한 것 (가까운 겉면 크기 + 0.28 x 거리), 뒤쪽 바람 자리는 촘촘히
    def sz(X):
        D, i = T_.query(X, workers=2); v = np.minimum(np.minimum(el[i], 12*h)+.26*D, 900.)
        x, y, z = X.T; w = lambda x0, x1, y0, y1, z0, z1, s: np.where((x > x0) & (x < x1) & (y > y0) & (y < y1) & (z > z0) & (z < z1), s*h, 1e9)
        return np.minimum.reduce([v, w(100, 520, -1, 160, -140, 35, 9.), w(520, 1100, -1, 180, -150, 60, 16.), w(-240, 760, 290, 415, 20, 115, 10.), w(330, 560, 60, 1015, 40, 110, 13.), w(560, 1100, 0, 1050, 0, 300, 26.), w(1100, 2200, 0, 1150, -200, 350, 60.)])
    gmsh.model.mesh.setSizeCallback(lambda dim, tag, x, y, z, lc: float(sz(np.array([[x, y, z]]))[0])); [O('Mesh.'+k, v) for k, v in dict(MeshSizeExtendFromBoundary=0, MeshSizeFromPoints=0, MeshSizeFromCurvature=0, Algorithm=5).items()]
    gmsh.model.mesh.generate(2); nt, nc, _ = gmsh.model.mesh.getNodes(); nt = nt.astype(int); ix = np.zeros(nt.max()+1, int); ix[nt] = np.arange(len(nt)); NP = nc.reshape(-1, 3)
    get = lambda t: ix[gmsh.model.mesh.getElements(2, t)[2][0].astype(int)].reshape(-1, 3); Sy, Fa = get(sy), np.vstack([get(t) for t in fs]); gmsh.finalize()
    al = np.vstack([Q, NP]); k = np.round(al/1e-6).astype(np.int64); _, a, inv = np.unique(k, axis=0, return_index=True, return_inverse=True); inv = inv.ravel(); o = np.argsort(a); rk = np.empty(len(a), int); rk[o] = np.arange(len(a)); V = al[a[o]]; m = rk[inv]; assert (m[:len(Q)] == np.arange(len(Q))).all(); Sy, Fa = m[len(Q)+Sy], m[len(Q)+Fa]
    # 닫힌 바깥 껍질 -> 사면체
    gmsh.initialize(); O('General.Terminal', 0); O('General.NumThreads', 2); gmsh.model.add('b'); gmsh.model.addDiscreteEntity(2, 1); gmsh.model.mesh.addNodes(2, 1, np.arange(1, len(V)+1), V.ravel()); A = np.vstack([F, Sy, Fa]); gmsh.model.mesh.addElementsByType(1, 2, [], (A+1).ravel()); e = np.sort(np.vstack([A[:, [0, 1]], A[:, [1, 2]], A[:, [2, 0]]]), 1); _, c = np.unique(e, axis=0, return_counts=True); print('바깥 껍질', len(A), '면, 안 닫힌 변', int((c != 2).sum()), flush=True); assert (c == 2).all()
    v = gmsh.model.geo.addVolume([gmsh.model.geo.addSurfaceLoop([1])]); gmsh.model.geo.synchronize(); gmsh.model.mesh.setSizeCallback(lambda dim, tag, x, y, z, lc: float(sz(np.array([[x, y, z]]))[0])); [O('Mesh.'+k, q) for k, q in dict(MeshSizeExtendFromBoundary=0, MeshSizeFromPoints=0, MeshSizeFromCurvature=0, Algorithm3D=1, Optimize=1).items()]
    gmsh.model.mesh.generate(3); nt, nc, _ = gmsh.model.mesh.getNodes(); nt = nt.astype(int); ix = np.zeros(nt.max()+1, int); ix[nt] = np.arange(len(nt)); NP = nc.reshape(-1, 3); K = ix[gmsh.model.mesh.getElementsByType(4)[1].astype(int)].reshape(-1, 4); gmsh.finalize(); return NP, K, V, Sy, Fa
def write(name, P, F, L, N, d, s, NP, K, V, Sy, Fa):
    n, nl = len(P), len(s)-1; lay = np.vstack([P+N*(d*t)[:, None] for t in s]); T_ = cKDTree(V); D, i = cKDTree(NP).query(V); assert D.max() < 1e-4, D.max()      # 사면체 쪽 마디 번호 -> 우리 번호
    gid = np.full(len(NP), -1, int); gid[i[:n]] = nl*n+np.arange(n); fr = np.where(gid < 0)[0]; gid[fr] = (nl+1)*n+np.arange(len(fr)); X = np.vstack([lay, NP[fr]])/1e3; X[np.abs(X[:, 1]) < 1e-9, 1] = 0.
    vm = lambda f: gid[i[f]]; pr = np.vstack([np.hstack([F+k*n, F+(k+1)*n]) for k in range(nl)]); T4 = gid[K]; c = X[T4]; vol = np.einsum('ij,ij->i', np.cross(c[:, 1]-c[:, 0], c[:, 2]-c[:, 0]), c[:, 3]-c[:, 0]); T4[vol < 0] = T4[vol < 0][:, [0, 2, 1, 3]]
    c = X[pr]; pv = np.einsum('ij,ij->i', np.cross(c[:, 1]-c[:, 0], c[:, 2]-c[:, 0]), c[:, 3]-c[:, 0]); print('프리즘', len(pr), '음수', int((pv <= 0).sum()), '사면체', len(T4), '가장 작은 부피', float(abs(vol).min()/6), '마디', len(X), flush=True); assert (pv > 0).all()
    e = np.vstack([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]]); k = np.sort(e, 1); _, j, ct = np.unique(k, axis=0, return_index=True, return_counts=True); op = e[j[ct == 1]]; sq = np.vstack([np.hstack([op+q*n, op[:, ::-1]+(q+1)*n]) for q in range(nl)]); f = WORK/f'{name}.su2'
    with open(f, 'w') as h_:
        W_ = lambda a: np.savetxt(h_, a, fmt='%d'); h_.write('NDIME= 3\nNELEM= %d\n' % (len(pr)+len(T4))); W_(np.c_[np.full(len(pr), 13), pr]); W_(np.c_[np.full(len(T4), 10), T4]); h_.write('NPOIN= %d\n' % len(X)); np.savetxt(h_, X, fmt='%.12e'); pt = sorted(set(L)); h_.write('NMARK= %d\n' % (len(pt)+2))
        for q in pt: t = F[L == q]; h_.write(f'MARKER_TAG= {q}\nMARKER_ELEMS= {len(t)}\n'); W_(np.c_[np.full(len(t), 5), t])
        t = vm(Sy); h_.write(f'MARKER_TAG= sym\nMARKER_ELEMS= {len(t)+len(sq)}\n'); W_(np.c_[np.full(len(t), 5), t]); W_(np.c_[np.full(len(sq), 9), sq]); t = vm(Fa); h_.write(f'MARKER_TAG= far\nMARKER_ELEMS= {len(t)}\n'); W_(np.c_[np.full(len(t), 5), t])
    return dict(마디=len(X), 프리즘=len(pr), 사면체=len(T4), 겉면삼각형=len(F), 층=nl, 부품=[str(q) for q in pt], MB=f.stat().st_size//2**20)
def make(name, h, y1=.02, H=7., r=1.28):
    t = time.time(); z = np.load(WORK/f'surf_{name}.npz'); P, F, L = z['P'], z['F'], z['L']; N, d, s, vis = layers(P, F, y1, H, r); print('층 끝', round(time.time()-t), 's', flush=True); Q = P+N*d[:, None]; Q[P[:, 1] < 1e-6, 1] = 0.; NP, K, V, Sy, Fa = volume_mesh(P, F, Q, h, name); print('사면체 끝', round(time.time()-t), 's', flush=True); R = write(name, P, F, L, N, d, s, NP, K, V, Sy, Fa); R.update(크기배율=h, 첫칸mm=y1, 층두께mm=H, 늘림=r, 층두께_실제=[float(np.percentile(d, q)) for q in (0, 5, 50, 100)], 초=time.time()-t); (WORK/f'{name}.json').write_text(json.dumps(R, ensure_ascii=False), encoding='utf8'); print(R); return R
if __name__ == '__main__': make(sys.argv[1], float(sys.argv[2]), *(float(v) for v in sys.argv[3:]))
