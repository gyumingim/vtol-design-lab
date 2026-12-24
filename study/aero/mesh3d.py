"""3D RANS 격자: 반쪽 기체 (y >= 0). OCC 도형 -> 겉면 삼각형 (gmsh) -> 벽 층 프리즘 (직접 만든 밀어내기) -> 바깥 사면체 (gmsh) -> .su2
python mesh3d.py <이름> <도형키 json> <크기배율>. 단위: 도형 mm, 저장 m.
단순하게 한 것: 앞 프롭·리프트 프롭 없음, 스피너 = 타원체 (모터 식힘 구멍 막음), 허브 = 둥근 기둥, 꼬리 블록 = 타원체, 에일러론·러더베이터 틈·나사·ESC·선·피토 없음, 모터 = 매끈한 원통."""
from aerolib import *; import gmsh, numba as nb; from scipy.spatial import cKDTree; from collections import defaultdict
HH = 7.0      # 벽 층 전체 두께 mm
def foil_pts(closed=None):
    X = FOIL.copy(); i = int(np.argmin(X[:, 0])); return X[:i+1], X[i:]
def naca10(te=.0035, n=60):
    x = (1-np.cos(np.linspace(0, np.pi, n)))/2; y = .5*(.2969*np.sqrt(x)-.126*x-.3516*x**2+.2843*x**3-.1036*x**4)+te*x; return np.c_[x, y][::-1], np.c_[x, -y]
def build(o):
    """o: dict(body, wing, tail, boom, motor, legs: 0/1/'fair', ...) -> OCC 도형 (반쪽)."""
    k = gmsh.model.occ; vol = []
    def wire(up, lo):      # 뒷전 두께가 있는 단면 3D 점
        pu = [k.addPoint(*p) for p in up]; pl = [pu[-1]]+[k.addPoint(*p) for p in lo[1:]]; return k.addWire([k.addBSpline(pu), k.addBSpline(pl), k.addLine(pl[-1], pu[0])])
    if o.get('wing', 1):
        up, lo = foil_pts(); c = 204.; W_ = []; ws = o.get('wash', -2.); inc = 2.
        ys = [(0. if o.get('body', 1) or 1 else 0., inc), (408.75, inc), (1000., inc+ws)]
        for y, t in ys:
            r = -np.radians(t); f = lambda P: [(146.625+c*(p[0]*np.cos(r)-p[1]*np.sin(r)), y, 78.+c*(p[0]*np.sin(r)+p[1]*np.cos(r))) for p in P]; W_.append(wire(f(up), f(lo)))
        for a, b in zip(W_[:-1], W_[1:]): vol += [(3, t) for d, t in k.addThruSections([a, b], makeSolid=True, makeRuled=True) if d == 3]
    if o.get('body', 1):
        R = PG['rings']; P5 = json.loads(pathlib.Path(os.environ['TEMP'], 'vtol_page_5fa3d175efb8162db38231619cac3041.json').read_text(encoding='utf8'))['rings']; xs = np.array([r[0] for r in P5]); W_ = []
        for x in (-123., -119., -110., -95., -79., -63.75, -45, -20, 15, 60, 110, 150, 172, 190, 215, 245, 275, 305, 335, 370, 410, 455, 510, 560, 608):
            q = np.array(P5[int(np.argmin(abs(xs-x)))][1][0]); zc = (q[:, 1].max()+q[:, 1].min())/2; n = 32; t = -np.pi+2*np.pi*(np.arange(n)+.0)/n      # 가운데에서 같은 각도로 (단면마다 점이 맞게)
            Q = np.vstack([q, q[:1]]); q = np.vstack([Q[i]+(Q[i+1]-Q[i])*np.arange(40)[:, None]/40 for i in range(len(q))]); a_ = np.mod(np.arctan2(q[:, 1]-zc, q[:, 0])+np.pi, 2*np.pi)-np.pi; r_ = np.hypot(q[:, 0], q[:, 1]-zc); ii = np.argsort(a_); a_, r_ = a_[ii], r_[ii]; a_, jj = np.unique(np.round(a_, 6), return_index=True); r_ = r_[jj]; rr = np.interp(np.mod(t+np.pi, 2*np.pi)-np.pi, np.r_[a_-2*np.pi, a_, a_+2*np.pi], np.r_[r_, r_, r_]); p = np.c_[rr*np.cos(t), zc+rr*np.sin(t)]
            
            if x < -64: rr = 30.2*np.sqrt(1-((x+63.75)/60)**2); p = np.c_[rr*np.cos(t), 43.1+rr*np.sin(t)]      # 스피너 (타원체)
            pt = [k.addPoint(x, a, b) for a, b in p]; W_.append(k.addWire([k.addBSpline(pt+[pt[0]])]))
        vol += [v for v in k.addThruSections(W_, makeSolid=True, continuity='C1', maxDegree=3) if v[0] == 3]
        vol.append((3, k.addCylinder(590, 0, 46.5, 260, 0, 0, 11))); s = k.addSphere(867.5, 0, 46.5, 24.); k.dilate([(3, s)], 867.5, 0, 46.5, 70/24, 1, 1); vol.append((3, s))
    if o.get('body', 1) and o.get('wing', 1):      # 날개 뒤쪽 아랫면과 몸통 윗면 사이 1 mm 아래 쐐기 틈을 메움 (격자용, 실물 안장 자리)
        up, lo = foil_pts(); r = -np.radians(2.); mz = lambda q: (lambda zu, zl: (146.625+204*(q*np.cos(r)-(.45*zu+.55*zl)*np.sin(r)), 78+204*(q*np.sin(r)+(.45*zu+.55*zl)*np.cos(r))))(np.interp(q, up[::-1, 0], up[::-1, 1]), np.interp(q, lo[:, 0], lo[:, 1])); pp = [mz(q) for q in (.70, .80, .90, .975)]+[(346.5, 58.), (289., 58.)]; pt = [k.addPoint(x, 0, z) for x, z in pp]; w_ = k.addWire([k.addLine(pt[i], pt[(i+1) % len(pt)]) for i in range(len(pt))]); vol += [v for v in k.extrude([(2, k.addPlaneSurface([w_]))], 0, 48.5, 0) if v[0] == 3]
    if o.get('tail', 1):
        up, lo = naca10(); c = 140.; g = np.radians(42); W_ = []; n = np.array([0, -np.sin(g), np.cos(g)]); e = np.array([0, np.cos(g), np.sin(g)])
        for s in (-20., 340.): f = lambda P: [tuple(np.array([850+c*p[0], 0, 46.5])+e*s+n*c*p[1]) for p in P]; W_.append(wire(f(up), f(lo)))
        vol += [v for v in k.addThruSections(W_, makeSolid=True, makeRuled=True) if v[0] == 3]
    if o.get('boom', 1):
        Y, Z = 352.5, 51.01; vol += [(3, k.addCylinder(-212.3, Y, Z, 845., 0, 0, 12.5)), (3, k.addSphere(-212.3, Y, Z, 12.5)), (3, k.addSphere(632.7, Y, Z, 12.5))]
        for x in (131, 315): pass
        b = k.addBox(152.5, 335.6, 29, 141, 43, 50); c1 = k.addCylinder(152.5, 357.1, 29, 0, 0, 50, 21.5); c2 = k.addCylinder(293.5, 357.1, 29, 0, 0, 50, 21.5); vol += [(3, b), (3, c1), (3, c2)]
        if o.get('joint', 1): vol += [(3, k.addCylinder(-7.3, Y, Z, 34.6, 0, 0, 20)), (3, k.addCylinder(390.7, Y, Z, 34.6, 0, 0, 20))]
        if o.get('motor', 1): vol += [(3, k.addCylinder(x, Y, 57., 0, 0, 40.4, 27.8)) for x in (-194.775, 600.225)]
        if o.get('joint', 1) == 'cone':      # 접이 이음 앞뒤에 원뿔 경사 (앞 25, 뒤 50 mm)
            for x in (-7.3, 390.7): vol += [(3, k.addCone(x-25, Y, Z, 25, 0, 0, 12.2, 20)), (3, k.addCone(x+34.6, Y, Z, 50, 0, 0, 20, 12.2)), (3, k.addCylinder(x, Y, Z, 34.6, 0, 0, 20))]
        if o.get('block') == 'fair':      # 날개-붐 블록 뒤를 물방울로 (뒤 90 mm)
            u, l = naca10(te=.004); cc = 290.; f = lambda P, z: [(128+cc*p[0], 357.1+cc*p[1]*1.55, z) for p in P]; vol += [v for v in k.addThruSections([wire(f(u, z), f(l, z)) for z in (29.5, 76.)], makeSolid=True, makeRuled=True) if v[0] == 3]
        if o.get('prop'):      # 멈춘 18 인치 리프트 프롭: 날 = 납작한 8각 단면 (시위 38→20, 두께 4→2.5, 비틀림 12 도), along = 붐 방향, across = 가로
            for xm in (-194.775, 600.225):
                vol.append((3, k.addCylinder(xm, Y, 95., 0, 0, 14., 14.)))
                for sg in (-1, 1):
                    w_ = []
                    for r_, c_, t_ in ((4., 22., 6.), (60., 38., 4.5), (228., 20., 2.5)):
                        q = np.radians(12.)*sg; e1 = c_*np.array([.5, .25, -.25, -.5, -.5, -.25, .25, .5]); e2 = np.array([.35, .5, .5, .35, -.35, -.5, -.5, -.35])*t_; a1 = e1*np.cos(q)-e2*np.sin(q); a2 = 103.+e1*np.sin(q)+e2*np.cos(q); pt = [k.addPoint(xm+sg*r_, Y+a, b) if o['prop'] == 'along' else k.addPoint(xm+a, Y+sg*r_, b) for a, b in zip(a1, a2)]; w_.append(k.addWire([k.addLine(pt[i], pt[(i+1) % 8]) for i in range(8)]))
                    vol += [v for v in k.addThruSections(w_, makeSolid=True, makeRuled=True) if v[0] == 3]
    L = o.get('legs', 1)
    if L:
        for i, x in enumerate((121., 284.)):
            ys = 121.5; q = []
            if L in ('fair', 'fair2'):      # 물방울 덮개: 가로대·세로 관 둘레 대칭 익형 (두께비 0.30)
                def tear(d, tc=.30): c_ = d/tc; u, l = naca10(te=.004); m = tc/.10; return c_, u*[1, m], l*[1, m]
                c_, u, l = tear(26.); f = lambda P, y: [(x-.3*c_+c_*p[0], y, -14+c_*p[1]) for p in P]; q += [v for v in k.addThruSections([wire(f(u, y), f(l, y)) for y in (0., ys)], makeSolid=True, makeRuled=True) if v[0] == 3]
                f = lambda P, z: [(x-.3*c_+c_*p[0], ys+c_*p[1], z) for p in P]; q += [v for v in k.addThruSections([wire(f(u, z), f(l, z)) for z in (-109.8, 0.)], makeSolid=True, makeRuled=True) if v[0] == 3]; q.append((3, k.addCylinder(x, ys, -125.8, 0, 0, 30, 8.5)))
                if L == 'fair': q.append((3, k.addBox(x-20, 0, -27.2, 60, 40, 32)))
                else:      # 받침 07 도 앞뒤 42도 경사로 (옆에서 본 사다리꼴)
                    pt = [k.addPoint(a, 0, b) for a, b in ((x-50, 20), (x-57, 8), (x-18, -27.2), (x+28, -27.2), (x+67, 8), (x+60, 20))]; w_ = k.addWire([k.addLine(pt[i], pt[(i+1) % 6]) for i in range(6)]); q += [v for v in k.extrude([(2, k.addPlaneSurface([w_]))], 0, 34., 0) if v[0] == 3]
            else:
                q += [(3, k.addCylinder(x, 0, -14, 0, ys, 0, 10)), (3, k.addCylinder(x, 86.3, -14, 0, ys-86.3, 0, 13)), (3, k.addCylinder(x, ys, -70, 0, 0, 87.5, 10.4)), (3, k.addCylinder(x, ys, -125.8, 0, 0, 60, 7)), (3, k.addCylinder(x, ys, -125.8, 0, 0, 16, 8.5))]
                x0 = 96.5 if i == 0 else 261.5; q.append((3, k.addBox(x0, 0, -20., 47, 40.5, 25))); q.append((3, k.addCylinder(x, 0, -14, 0, 44, 0, 13.2)))
            vol += q
    if len(vol) > 1: out, _ = k.fuse([vol[0]], vol[1:])
    else: out = vol
    if o.get('half', 1): out, _ = k.intersect(out, [(3, k.addBox(-3000, 0, -3000, 6000, 3000, 6000))])
    k.synchronize(); return [v for v in out if v[0] == 3]
def label(c, o):      # 삼각형 가운데 -> 부품
    x, y, z = c.T; L = np.full(len(c), 'body', dtype=object); g = np.radians(42)
    L[(y > 300) & (y < 405) & (z < 98)] = 'boom'; w = (x > 142) & (x < 356) & (y > 44)
    # 날개 겉면: 단면 안팎으로 판단 (z 가 시위선 근처)
    r = np.radians(2.+np.clip((y-408.75)/591.25, 0, 1)*o.get('wash', -2.)); xc = ((x-146.625)*np.cos(r)-(z-78)*np.sin(r))/204; zc = ((x-146.625)*np.sin(r)+(z-78)*np.cos(r))/204; up, lo = foil_pts(); u = np.interp(xc, up[::-1, 0], up[::-1, 1]); l = np.interp(xc, lo[:, 0], lo[:, 1]); L[w & (np.minimum(abs(zc-u), abs(zc-l)) < .006) & (xc > -.01) & (xc < 1.01)] = 'wing'; L[w & (xc > .97) & (abs(zc) < .02)] = 'wing'; L[(y > 999)] = 'wing'
    for xm in (-194.775, 600.225): L[(np.hypot(x-xm, y-352.5) < 28.3) & (z > 57) & (L == 'boom')] = 'motor'
    L[(z < -.5) & (y < 135)] = 'legs'; L[(y > 100) & (y < 140) & (z < 20) & (x < 330)] = 'legs'
    if o.get('prop'): L[(z > 98) & (y > 100) & (y < 600) & ((x < 100) | (x > 360))] = 'prop'
    s = y*np.cos(g)+(z-46.5)*np.sin(g); nn = -y*np.sin(g)+(z-46.5)*np.cos(g); L[(x > 849) & (abs(nn) < 8) & (s > 27)] = 'tail'; return L
def skip(P, uk, n):      # 몸통 뒤끝 마감 (작은 면이 겹치는 자리) 은 안 쪼갬
    m = (P[uk//n]+P[uk % n])/2; return (m[:, 0] > 540) & (m[:, 0] < 640) & (np.abs(m[:, 1]) < 45)
def curv_split(P, T_, tags, ix, deg, lmin, passes=14):
    """굽은 곳 변만 쪼갬: 변 양 끝 겉면 법선이 deg 도보다 많이 꺾이면 가운데 점을 더하고 진짜 도형 (OCC) 위로 옮김 -> 앞전·관은 둘레 방향만 촘촘 (길이 방향은 그대로)."""
    M = gmsh.model; F = np.vstack(T_); fc = np.concatenate([np.full(len(t), i) for i, t in enumerate(T_)]); P = [p for p in P]; cur = {}
    for t in tags:
        for d, c in M.getBoundary([(2, t)], oriented=False):
            et, _, en = M.mesh.getElements(1, c)
            if len(et): q = ix[en[0].astype(int)].reshape(-1, 2); cur.update({(min(a, b), max(a, b)): c for a, b in q})
    NM = {}
    def need(fi, vs):      # (면, 점) 법선
        vs = [v for v in vs if (fi, v) not in NM]
        if not vs: return
        X = np.array([P[v] for v in vs]); uv = np.array(M.getParametrization(2, tags[fi], X.ravel())); n = np.array(M.getNormal(tags[fi], uv)).reshape(-1, 3); NM.update({(fi, v): q for v, q in zip(vs, n)})
    for it in range(passes):
        [need(fi, np.unique(F[fc == fi]).tolist()) for fi in range(len(tags))]; E = np.sort(np.stack([F[:, [1, 2]], F[:, [2, 0]], F[:, [0, 1]]], 1), 2); PA = np.array(P); ln = np.linalg.norm(PA[E[:, :, 0]]-PA[E[:, :, 1]], axis=2); an = np.array([[np.degrees(np.arccos(np.clip(NM[f, a] @ NM[f, b], -1, 1))) for a, b in e] for f, e in zip(fc.tolist(), E.tolist())])
        key = E[:, :, 0].astype(np.int64)*(len(P)+1)+E[:, :, 1]; uk, inv = np.unique(key, return_inverse=True); inv = inv.reshape(-1, 3); A = np.zeros(len(uk)); np.maximum.at(A, inv, an); lk = np.zeros(len(uk)); np.maximum.at(lk, inv, ln); A[(A <= deg) | (lk < 2*lmin) | (A > 120)] = 0; A[skip(PA, uk, len(P)+1)] = 0; sc = A+1e-6*lk*(A > 0); used = np.zeros(len(F), bool); tri = [[] for _ in uk]; [tri[e].append(t) for t in range(len(F)) for e in inv[t]]; pick = []
        for e in np.argsort(-sc):
            if sc[e] <= 0: break
            if any(used[t] for t in tri[e]): continue
            used[tri[e]] = True; pick.append(e)
        print('굽은 변 쪼갬', it, len(pick), '/', int((A > 0).sum()), flush=True)
        if not pick: break
        keep = np.ones(len(F), bool); nF, nc_ = [], []
        for e in pick:
            t0 = tri[e][0]; j = int(np.where(inv[t0] == e)[0][0]); a, b = E[t0, j]; mid = (P[a]+P[b])/2; c = cur.pop((a, b), None); q, _ = M.getClosestPoint(1, c, mid) if c is not None else M.getClosestPoint(2, tags[fc[t0]], mid); q = np.array(q)
            if np.linalg.norm(q-mid) > .16*np.linalg.norm(P[a]-P[b]): q = mid
            v = len(P); P.append(q)
            if c is not None: cur[(a, v)] = c; cur[(b, v)] = c
            for t in tri[e]: j = int(np.where(inv[t] == e)[0][0]); o_, p1, p2 = F[t, j], F[t, (j+1) % 3], F[t, (j+2) % 3]; keep[t] = False; nF += [[o_, p1, v], [o_, v, p2]]; nc_ += [fc[t]]*2
        F = np.vstack([F[keep], nF]); fc = np.r_[fc[keep], nc_]
    return np.array(P), [F]
def surface(o, h):
    """겉면 삼각형. h = 크기 배율."""
    gmsh.initialize(); gmsh.option.setNumber('General.Terminal', 0); gmsh.model.add('s'); V = build(o); print('부피 개수', len(V), flush=True); S = gmsh.model.getBoundary(V, oriented=False); S = [abs(t) for d, t in S]; far = []
    sym = [t for t in S if abs(gmsh.model.getBoundingBox(2, t)[4]) < 1e-3] if o.get('half', 1) else []; wall = [t for t in S if t not in sym]
    s0 = o.get('h', {})
    def size(dim, tag, x, y, z, lc):
        v = 9.
        if y > 44 and 140 < x < 360 and 45 < z < 100 and not (abs(y-357) < 24 and z < 66):
            xc = (x-146.6)/204; v = 1.7+max(0, xc-.02)*38 if xc < .25 else 9.5; v = min(v, 2.6+max(0, .985-xc)*32); v = min(v, o.get('wcap', 99.), 1.7+max(0, xc-.02)*(12 if 'wcap' in o else 38)); v = min(v, 2.6+.22*max(0, 1000-y))
        elif x > 845 and (y > 18 or z > 71): xc = (x-850)/140; v = min(1.6+max(0, xc-.02)*28, 7., 2.2+max(0, .985-xc)*24)
        elif z > 96 and 100 < y < 600: v = 2.8
        elif z < 20 and y > 85: v = 2.4 if y < 140 else 9
        elif z < 1 and 90 < x < 320: v = 2.8
        elif y > 300: v = 3.0 if (abs(x+195) < 40 or abs(x-600) < 40) else 3.2 if abs(x-10) < 25 or abs(x-408) < 25 else 3.6
        elif x < -40: v = 4.
        elif x > 590: v = 3.2 if x < 845 else 3.4
        elif x < 380 and z > 60 and y > 25: v = 5.
        else: v = 7.
        return v*h
    gmsh.model.mesh.setSizeCallback(size); [gmsh.option.setNumber('Mesh.'+a, b) for a, b in dict(MeshSizeExtendFromBoundary=0, MeshSizeFromPoints=0, MeshSizeFromCurvature=0, Algorithm=6, MeshSizeMin=.3*h).items()]
    gmsh.model.mesh.generate(2); X = {}; 
    nt, nc, _ = gmsh.model.mesh.getNodes(); ix = np.zeros(int(nt.max())+1, int); ix[nt.astype(int)] = np.arange(len(nt)); P = nc.reshape(-1, 3); T_ = []
    for t in wall:
        et, _, en = gmsh.model.mesh.getElements(2, t)
        if len(et): q = ix[en[0].astype(int)].reshape(-1, 3); T_.append(q)
    if o.get('curv', 1): P, T_ = curv_split(P, T_, [t for t in wall if len(gmsh.model.mesh.getElements(2, t)[0])], ix, o.get('curv_deg', 8.)*h, .22*h)
    F = np.vstack(T_); gmsh.finalize(); u, inv = np.unique(F, return_inverse=True); P = P[u]; F = inv.reshape(-1, 3)
    # 같은 점 합치기, 방향 맞추기
    key = np.round(P/1e-5).astype(np.int64); _, a, b = np.unique(key, axis=0, return_index=True, return_inverse=True); P = P[a]; F = b.ravel()[F]; F = F[(F[:, 0] != F[:, 1]) & (F[:, 1] != F[:, 2]) & (F[:, 0] != F[:, 2])]
    import trimesh; m = trimesh.Trimesh(P, F, process=False); trimesh.repair.fix_winding(m); F = m.faces.copy(); P = np.array(m.vertices); P[np.abs(P[:, 1]) < 1e-4, 1] = 0.
    c = P[F]; n = np.cross(c[:, 1]-c[:, 0], c[:, 2]-c[:, 0]); vol = np.einsum('ij,ij->', c.mean(1)*np.array([1, 1, 1]), n)/6      # 반쪽은 열린 면: y=0 이라 y 몫은 닫힌 것과 같음
    vy = (c.mean(1)[:, 1]*n[:, 1]).sum()/2
    if vy < 0: F = F[:, ::-1]
    e = np.sort(np.vstack([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]]), 1); ue, ct = np.unique(e, axis=0, return_counts=True); bad = (ct > 2).sum(); op = ue[ct == 1]; print('겉면', len(P), '마디', len(F), '삼각형, 열린 변', len(op), '(y=0 아닌 것', int((np.abs(P[op][:, :, 1]).max(1) > 0).sum()), '), 겹친 변', bad, flush=True); return P, F
if __name__ == '__main__':
    o = json.loads(sys.argv[2]) if len(sys.argv) > 2 else {}; h = float(sys.argv[3]) if len(sys.argv) > 3 else 1.5; import time; t = time.time(); P, F = surface(o, h); L = label(P[F].mean(1), o); print({k: int((L == k).sum()) for k in set(L)}, round(time.time()-t), 's'); np.savez(WORK/f'surf_{sys.argv[1]}.npz', P=P, F=F, L=L.astype(str))
