"""붐 고리 (C3 앞·뒤) 를 진짜 단면으로 푼 평면 응력 (사각 요소 0.2 mm). 두 쪽 (C3I, C3O) 은 y 391 에서 붙은 한 덩어리로 봄. python hub_ring_fe.py -> out/hub_ring.json
단면은 저장된 STEP 을 x 로 자름. 꽉 찬 자리만 살로 셈: 보강 고리 (params hub.ring_D) 안 + 겉껍질 0.8 (자이로이드는 안 셈). 조립 전에 떼는 0.5 살은 뺌. 힘은 덧관이 누르는 반쪽에 cos 꼴 (풀 없음 = 반대쪽 접착도 관의 굳기도 안 셈). 풀 있음 = 덧관 28/26 이 온 둘레에 붙어 함께 버팀 (둘레 방향 8 GPa 가정), 되받는 힘은 겉껍질을 따라 흐르는 전단처럼 단면 전체에 나눔 (높이 가운데가 가장 큼)."""
from wall_check import *; import shapely, scipy.sparse as sp, scipy.sparse.linalg as sl
from shapely.ops import unary_union
from shapely.geometry import Polygon
JLD = json.load(open(HERE.parents[1]/'layout.json', encoding='utf8'))['loads']['joint_loads']['3.6']; r0, r1 = H['rings']; F = JLD['boom']*1e3/(np.mean(r1)-np.mean(r0))
def cut(m, x):
    P = None; s = trimesh.intersections.mesh_plane(m, [1., 0, 0], [x, 0, 0]); from shapely.ops import polygonize; R = []
    ls = shapely.union_all(shapely.set_precision(shapely.linestrings(s[:, :, 1:]), 1e-4)); c = [q for q in polygonize(ls)]; k = m.triangles
    for q in c:      # 안쪽 점이 몸 안인지 (빛 한 줄로 셈)
        p = q.representative_point(); A, E1, E2 = k[:, 0], k[:, 1]-k[:, 0], k[:, 2]-k[:, 0]; d = np.array([.0123, .0321, 1.]); o = np.array([x, p.x, p.y]); h = np.cross(d, E2); det = (E1*h).sum(1); g = abs(det) > 1e-12; f = np.where(g, 1/np.where(g, det, 1), 0); s_ = o-A; U = f*(s_*h).sum(1); cc = np.cross(s_, E1); V = f*(cc@d); t = f*(E2*cc).sum(1); (g & (U >= 0) & (V >= 0) & (U+V <= 1) & (t > 0)).sum() % 2 and R.append(q)
    return unary_union(R)
def fe(S, sgn, RD=35., glued=False, h=.125, nu=.36, E=2700., c0=(BY, BZ), r0_=14.15, sh=.8, rmax=22.):
    if glued: S = S.union(shapely.Point(BY, BZ).buffer(14.3, 64).difference(shapely.Point(BY, BZ).buffer(13., 64)))
    rin = 13. if glued else r0_
    S0 = S; x0, z0, x1, z1 = S.bounds; xs, zs = np.arange(x0, x1, h)+h/2, np.arange(z0, z1, h)+h/2; X, Z = np.meshgrid(xs, zs, indexing='ij'); r = np.hypot(X-c0[0], Z-c0[1]); I_ = shapely.contains_xy(S0, X, Z); K = I_ & ((r < RD/2) | ~shapely.contains_xy(S0.buffer(-sh), X, Z)); from scipy.ndimage import label; lb, n_ = label(K); K = lb == np.bincount(lb[(r < r0_+.85) & K]).argmax()
    I, J = np.nonzero(K); ny, nz = K.shape; g = 1/np.sqrt(3); D = E/(1-nu**2)*np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1-nu)/2]])
    def B(a, b): dx = np.array([-(1-b), (1-b), (1+b), -(1+b)])/2/h; dz = np.array([-(1-a), -(1+a), (1+a), (1-a)])/2/h; M = np.zeros((3, 8)); M[0, ::2] = dx; M[1, 1::2] = dz; M[2, ::2] = dz; M[2, 1::2] = dx; return M
    ke = sum(B(a, b).T@D@B(a, b) for a in (-g, g) for b in (-g, g))*h*h/4; q = np.c_[I*(nz+1)+J, (I+1)*(nz+1)+J, (I+1)*(nz+1)+J+1, I*(nz+1)+J+1]; us, q = np.unique(q, return_inverse=True); q = q.reshape(-1, 4); N = len(us); d = np.stack([2*q, 2*q+1], -1).reshape(-1, 8)
    y, z = xs[I]-c0[0], zs[J]-c0[1]; rr = np.hypot(y, z); em = np.where(rr < 14., 8000./E, 1.) if glued else np.ones(len(q))
    A = sp.coo_matrix(((ke.ravel()[None]*em[:, None]).ravel(), (np.repeat(d, 8, 1).ravel(), np.tile(d, (1, 8)).ravel())), (2*N, 2*N)).tocsc(); c = np.where((rr < rin+1.3*h) & (z*sgn > 0), z*sgn/rr, 0.); w = (c*abs(z)/rr).sum(); fy, fz = c*y/rr/w, c*z/rr/w      # 합 = sgn (N/mm 1)
    zc = z.mean(); a = np.maximum(1-((z-zc)/(np.ptp(z)/2))**2, 0); fz = fz-a/a.sum()*fz.sum(); m0 = (y*fz-z*fy).sum(); r2 = (y-y.mean())**2+(z-zc)**2; fy += m0*(z-zc)/r2.sum(); fz -= m0*(y-y.mean())/r2.sum()
    f = np.zeros(2*N); [np.add.at(f, 2*q[:, k], fy/4) or np.add.at(f, 2*q[:, k]+1, fz/4) for k in range(4)]; L_ = np.argmin(us); M_ = np.argmax(us); fx = np.array([2*L_, 2*L_+1, 2*M_+1]); fr = np.setdiff1d(np.arange(2*N), fx); u = np.zeros(2*N); u[fr] = sl.spsolve(A[fr][:, fr], f[fr]); s = (D@B(0, 0)@u[d].T).T*em[:, None]; mm, dd = (s[:, 0]+s[:, 1])/2, np.hypot((s[:, 0]-s[:, 1])/2, s[:, 2]); v = np.maximum(abs(mm+dd), abs(mm-dd)); k = (rr > r0_+1.5*h) & (rr < rmax); i = np.argmax(v*k); fe.comp = float(f@u); return float(v[i]), [round(float(y[i]+c0[0]), 1), round(float(z[i]+c0[1]), 1)], round(float(np.percentile(v[k], 99.5)), 2)
if __name__ == '__main__' and sys.argv[-1] != 'c6':
    A, B_ = load('C3I_R'), load('C3O_R'); o = []; opt = [(None, None)] if len(sys.argv) < 2 else [(None, 35.), (31., 35.), (31., 37.), (30.6, 38.)]; from shapely.geometry import box as sb
    for nm, (a, b) in (('앞', r0), ('뒤', r1)):
        for x in np.linspace(a+.6, b-.6, 5):
            Lr = b-a
            S0 = unary_union([cut(A, x).buffer(.01), cut(B_, x).buffer(.01)]); hull = Polygon(max([S0] if S0.geom_type == 'Polygon' else S0.geoms, key=lambda q: q.area).exterior); S0 = S0.difference(sb(BY-13.3, 20, BY+13.1, 21.3))
            for zt, RD in opt:
                RD = RD or H['ring_D'][nm == '뒤']
                S = S0 if zt is None else S0.union(sb(BY-14, zt, BY+14, 34.5).intersection(hull).difference(shapely.Point(BY, BZ).buffer(14.15, 64))); S = S if S.geom_type == 'Polygon' else max(S.geoms, key=lambda q: q.area)
                for gl in (False, True):
                    q = max((fe(S, s, RD, gl, h=.2)+(s,) for s in (1, -1)), key=lambda q: q[0]); v = q[0]*F/Lr; o.append(dict(ring=nm, x=round(x, 1), bay_top=zt or H['bay_z'][1], ring_D=RD, glued=gl, dir=q[3], F=round(F, 1), peak=round(v, 2), p995=round(q[2]*F/Lr, 2), at=q[1], sf=round(20/v, 2))); print(*o[-1].values(), flush=True)
    len(sys.argv) < 2 and (HERE/'out/hub_ring.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), rows=o), ensure_ascii=False, indent=1), encoding='utf8')

def c6():      # V 판 봉 소켓: 봉 축에 수직인 단면. (봉 방향, 앞뒤, 판 두께 쪽) 으로 돌려서 봄. 손 50 N 을 판 면에 수직으로, 팔 140
    m = load('C6_R'); q = (m.vertices-C6[:, 3])@C6[:, :3]; m = trimesh.Trimesh(q[:, [2, 0, 1]], m.faces, process=False); o = []; M0, Ls = 50*140., 42.
    for w_ in (33., 36., 39., 43., 47.):
        S = cut(m, w_); S = S if S.geom_type == 'Polygon' else max(S.geoms, key=lambda q: q.area); t = abs(w_-27)/(Ls/2); p = 6*M0/Ls**2*min(t, 1)+50/Ls
        for D_, lim, nm, sh_ in [(d_, 20., f'고리 {d_:g} + 겉벽 {h_:g}', h_) for d_, h_ in (((17.4, 1.35), (17.4, 1.7), (20., 1.35), (20., 1.7), (32., .45)) if 'try' in sys.argv else ((C['pod']['mouth_D'], C['pod']['mouth_sh']),))]:
            q = max((fe(S, s, D_, h=.125, c0=(910., 0.), r0_=5.2, sh=sh_, rmax=16.) for s in (1, -1)), key=lambda q: q[0]); o.append(dict(w=w_, how=nm, N_mm=round(p, 1), peak=round(q[0]*p, 1), p995=round(q[2]*p, 1), at=q[1], lim=lim, sf=round(lim/(q[0]*p), 2))); print(*o[-1].values(), round(S.intersection(shapely.Point(910, 0).buffer(D_/2)).area), flush=True)
    'try' in sys.argv or (HERE/'out/c6_socket.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), rows=o), ensure_ascii=False, indent=1), encoding='utf8')
if __name__ == '__main__' and sys.argv[-1] == 'c6': c6()
