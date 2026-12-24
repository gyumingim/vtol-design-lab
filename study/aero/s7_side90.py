"""6단계 나: 옆바람 90도 (옆미끄럼 +90 = 바람이 오른쪽에서) 전 기체 RANS 한 점. 앞 프롭·리프트 프롭 없음. python s7_side90.py mesh <이름> <h>|run <이름> <km/h> <반복>|post <이름..>
반쪽 겉면을 거울로 붙인 온 기체. 정상 풀이라 크게 떨어진 흐름의 흔들림은 평균만 봄."""
import prism3d as p3
from s4_rans3d import *; import gmsh, time
def full(name):
    z = np.load(WORK/f'surf_{name}.npz'); P, F, L = z['P'], z['F'], z['L']; n = len(P); on = P[:, 1] < 1e-6; M = P*[1, -1, 1]; mp = np.arange(n)+n; mp[on] = np.where(on)[0]; Q = np.vstack([P, M]); G = np.vstack([F, mp[F][:, ::-1]]); u, inv = np.unique(G, return_inverse=True); Q = Q[u]; G = inv.reshape(-1, 3); e = np.sort(np.vstack([G[:, [0, 1]], G[:, [1, 2]], G[:, [2, 0]]]), 1); _, c = np.unique(e, axis=0, return_counts=True); assert (c == 2).all(), (c != 2).sum()
    c = Q[G]; assert np.einsum('ij,ij->', c.mean(1), np.cross(c[:, 1]-c[:, 0], c[:, 2]-c[:, 0])) > 0; return Q, G, np.r_[L, L]
def mesh(name, h):
    P, F, L = full(name); print('겉면', len(P), len(F), flush=True); Y = P.copy(); Y[:, 1] += 5000.      # 대칭면 처리 (y<1e-6) 를 피하려고 옮겨서 층을 만듦
    N, d, s, vis = p3.layers(Y, F, .0133*h, 7., 1.28**(h/1.5)); Q = P+N*d[:, None]; T_ = cKDTree(Q); E = p3.edges(F); ln = np.linalg.norm(Q[E[:, 0]]-Q[E[:, 1]], axis=1); el = np.zeros(len(Q)); ct = np.zeros(len(Q)); np.add.at(el, E.ravel(), np.repeat(ln, 2)); np.add.at(ct, E.ravel(), 1); el /= ct
    def sz(x, y, z):
        D, i = T_.query([x, y, z]); v = min(min(el[i], 12*h)+.26*D, 1000.); w = lambda x0, x1, y0, y1, z0, z1, q: q*h if x0 < x < x1 and y0 < y < y1 and z0 < z < z1 else 1e9
        return min(v, w(-90, 700, -300, 0, -80, 130, 14.), w(820, 1010, -550, 260, 20, 300, 11.), w(-250, 1050, -1200, 300, -160, 330, 32.))      # 바람 뒤 (-y)
    gmsh.initialize(); O = lambda k, v: gmsh.option.setNumber(k, v); O('General.Terminal', 0); O('General.NumThreads', 2); gmsh.model.add('b'); B = [-7000, -10000, -7000, 14000, 17000, 14000]; bx = gmsh.model.occ.addBox(*B); gmsh.model.occ.synchronize(); O('Mesh.MeshSizeMin', 900); O('Mesh.MeshSizeMax', 1100); gmsh.model.mesh.generate(2); nt, nc, _ = gmsh.model.mesh.getNodes(); ix = np.zeros(int(nt.max())+1, int); ix[nt.astype(int)] = np.arange(len(nt)); BP = nc.reshape(-1, 3); BF = np.vstack([ix[gmsh.model.mesh.getElements(2, t)[2][0].astype(int)].reshape(-1, 3) for _, t in gmsh.model.getEntities(2)]); gmsh.finalize()
    c = BP[BF]; nn = np.cross(c[:, 1]-c[:, 0], c[:, 2]-c[:, 0]); ctr = np.array(B[:3])+np.array(B[3:])/2; fl = np.einsum('ij,ij->i', c.mean(1)-ctr, nn) < 0; BF[fl] = BF[fl][:, ::-1]
    V = np.vstack([Q, BP]); gmsh.initialize(); O('General.Terminal', 0); O('General.NumThreads', 2); gmsh.model.add('c'); m = gmsh.model.mesh
    gmsh.model.addDiscreteEntity(2, 1); m.addNodes(2, 1, np.arange(1, len(Q)+1), Q.ravel()); m.addElementsByType(1, 2, [], (F+1).ravel()); gmsh.model.addDiscreteEntity(2, 2); m.addNodes(2, 2, np.arange(len(Q)+1, len(V)+1), BP.ravel()); m.addElementsByType(2, 2, [], (BF+len(Q)+1).ravel()); g = gmsh.model.geo; g.addVolume([g.addSurfaceLoop([2]), g.addSurfaceLoop([1])]); g.synchronize(); m.setSizeCallback(lambda a, b, x, y, z, lc: sz(x, y, z)); [O('Mesh.'+k, q) for k, q in dict(MeshSizeExtendFromBoundary=0, MeshSizeFromPoints=0, MeshSizeFromCurvature=0, MeshSizeMin=0, MeshSizeMax=1e22, Algorithm3D=1, Optimize=1).items()]
    m.generate(3); nt, nc, _ = m.getNodes(); nt = nt.astype(int); ix = np.zeros(nt.max()+1, int); ix[nt] = np.arange(len(nt)); NP = nc.reshape(-1, 3); K = ix[m.getElementsByType(4)[1].astype(int)].reshape(-1, 4); gmsh.finalize(); print('사면체', len(K), flush=True)
    n, nl = len(P), len(s)-1; lay = np.vstack([P+N*(d*t)[:, None] for t in s]); D, i = cKDTree(NP).query(V); assert D.max() < 1e-4; gid = np.full(len(NP), -1, int); gid[i[:n]] = nl*n+np.arange(n); fr = np.where(gid < 0)[0]; gid[fr] = (nl+1)*n+np.arange(len(fr)); X = np.vstack([lay, NP[fr]])/1e3; T4 = gid[K]; c = X[T4]; v = np.einsum('ij,ij->i', np.cross(c[:, 1]-c[:, 0], c[:, 2]-c[:, 0]), c[:, 3]-c[:, 0]); T4[v < 0] = T4[v < 0][:, [0, 2, 1, 3]]; pr = np.vstack([np.hstack([F+k*n, F+(k+1)*n]) for k in range(nl)]); c = X[pr]; pv = np.einsum('ij,ij->i', np.cross(c[:, 1]-c[:, 0], c[:, 2]-c[:, 0]), c[:, 3]-c[:, 0]); assert (pv > 0).all(); assert abs(np.abs(v).min()) > 0
    f = WORK/f'{name}S.su2'; pt = sorted(set(map(str, L)))
    with open(f, 'w') as h_:
        W_ = lambda a: np.savetxt(h_, a, fmt='%d'); h_.write('NDIME= 3\nNELEM= %d\n' % (len(pr)+len(T4))); W_(np.c_[np.full(len(pr), 13), pr]); W_(np.c_[np.full(len(T4), 10), T4]); h_.write('NPOIN= %d\n' % len(X)); np.savetxt(h_, X, fmt='%.12e'); h_.write('NMARK= %d\n' % (len(pt)+1))
        for q in pt: t = F[L == q]; h_.write(f'MARKER_TAG= {q}\nMARKER_ELEMS= {len(t)}\n'); W_(np.c_[np.full(len(t), 5), t])
        t = gid[i[n:]][BF]; h_.write(f'MARKER_TAG= far\nMARKER_ELEMS= {len(t)}\n'); W_(np.c_[np.full(len(t), 5), t])
    vol = (np.abs(v).sum()/6); J = dict(마디=len(X), 프리즘=len(pr), 사면체=len(T4), 층=nl, 부품=pt, 크기배율=h, 바깥부피_m3=float(vol)); (WORK/f'{name}S.json').write_text(json.dumps(J, ensure_ascii=False), encoding='utf8'); print(J)
def run90(name, kmh, it):
    J = json.loads((WORK/f'{name}S.json').read_text(encoding='utf8')); f = W3/f'side_{name}_v{kmh:g}'; f.mkdir(exist_ok=True); d = cfg3(name+'S', 0., 'SA', it, kmh/3.6, J['부품']); d.pop('MARKER_SYM'); d.update(INC_VELOCITY_INIT=f'( 0, {-kmh/3.6:.6f}, 0 )', REF_AREA=.408, CONV_CAUCHY_EPS='1E-7', INC_DENSITY_REF=RHO); r = run(f, d, max(2, J['마디']*7e-6)); (f/'done.json').write_text(json.dumps(dict(r, kmh=kmh, 마디=J['마디']))); print(r, flush=True)
def post(names):
    O = {}
    for n in names:
        f = W3/n; kmh = float(n.split('_v')[1]); h = hist(f); N = len(h['CMz'])//3; J = json.loads((WORK/(n.split('_')[1]+'S.json')).read_text(encoding='utf8')); c = .204/2.      # CM 은 q S c 기준 -> 몸축 Cn = -CMz c/b (z 아래), 힘은 CF 로
        sgn = -1.; R = dict(kmh=kmh, 마디=J['마디'], 반복=len(h['CMz']), CY=float(h['CFy'][-N:].mean()), CY흔들림=float(np.ptp(h['CFy'][-N:])/2), Cn=float(sgn*h['CMz'][-N:].mean()*c), Cn흔들림=float(np.ptp(h['CMz'][-N:])/2*c), rms=float(h['rms[P]'][-1]), 부위Cn={k[4:-1]: float(sgn*v[-N:].mean()*c) for k, v in h.items() if k.startswith('CMz(')}, 부위CY={k[4:-1]: float(v[-N:].mean()) for k, v in h.items() if k.startswith('CFy(')}); O[n] = R; print(n, json.dumps(R, ensure_ascii=False))
    save('s7_side90.json', dict(stamp(풀이='SU2 정상 SA, 옆미끄럼 +90도 받음각 0, 프롭 없음'), **O))
if __name__ == '__main__':
    a = sys.argv[1:]; {'mesh': lambda: mesh(a[1], float(a[2])), 'run': lambda: run90(a[1], float(a[2]), int(a[3])), 'post': lambda: post(a[1:])}[a[0]]()
