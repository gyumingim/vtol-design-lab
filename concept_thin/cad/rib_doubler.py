"""쓰지 말 것 (12-30 감사): 그물에 따라 값이 0.3 ~ 1.83 으로 바뀐다. 리브 값은 감사가 따로 푼 2.38 (덧판 있음), 1.90 (없음) 을 쓴다. 아래는 예전 설명.
날개 리브 (y 115) + 핀 둘레 2 mm 덧판 두 층 풀이. 둥근 구멍에 맞춘 2차 삼각형 그물, 두 층 사이는 풀 (전단 용수철 G/t). python runjob.py 14 rib_doubler.py <핀 z> <구멍 가장자리 칸 mm> [dw=9 dz=0]   (dw, dz = 피토 튜브 구멍 (189.2, 83.4) 의 지름, 내림)
하중 = 뿌리 비틀림 32.9 N·m (착지 3.6 km/h): 핀 416 N (cos 압력) 과 둘레의 비틀림 전단 흐름, 스파 구멍 고정. 가정: 등방 카본 55 GPa, 층 사이 G 1 GPa·두께 0.15, 핀은 단단함. 시험 아님. -> out 은 화면"""
import sys, os, pathlib; H_ = pathlib.Path(__file__).resolve().parent; sys.path[:0] = [str(H_/'joints'), str(H_.parent)]; os.chdir(H_/'joints')
import numpy as np, shapely, gmsh, scipy.sparse as sp, scipy.sparse.linalg as sl; from shapely.geometry import Polygon, Point, box as sb; from jwing import wsec; import make_wing as W_
from skfem import MeshTri, Basis, FacetBasis, ElementTriP2, ElementVector, BilinearForm, LinearForm, asm; from skfem.helpers import sym_grad, trace, ddot, dot, eye
kv = dict(q.split('=') for q in sys.argv[3:]); PZ, hs = float(sys.argv[1]), float(sys.argv[2]); DW, DZ = float(kv.get('dw', 9)), float(kv.get('dz', 0)); T = 32.9e3; F = T/79; RP = 7.05; TOP, DX, TD, RC = .5, (262, 312), 2., float(kv.get('rc', 2)); KG = 1000/.15; EC, EP, NU = 55000., 2700., .3
sec = lambda y: Polygon(np.vstack([(q := wsec(y))[0][:, [0, 2]], q[1][::-1][:, [0, 2]]])).buffer(0); SE = sec(115.); net = W_.rib_net(); base = Polygon(net.exterior)
RIB = base.union(base.intersection(sb(272, 75, 300, 100)).buffer(TOP).intersection(sb(272, 75, 300, 100))).buffer(0); DB = RIB.buffer(-.3).intersection(sb(DX[0], 50, DX[1], 100)); pocket = RIB.buffer(.25, join_style=2)
print('C1 살: 주머니 둘레에서 겉면까지 가장 얇은 곳 (y 110~116.1)', round(min(sec(y).exterior.distance(pocket.intersection(sb(*(270, 50, 302, 100)))) for y in np.linspace(110, 116.1, 7)), 2), '| 핀 구멍 위 리브 살', round(RIB.exterior.distance(Point(286, PZ))-RP, 2), '| 덧판 g', round((DB.area-np.pi*RP**2)*TD*1.55e-3, 2), flush=True)
WH = next(q for q in W_.RB['holes'] if abs(q[0]-189.2) < 1); hole = [Point(WH[0], WH[1]-DZ).buffer(DW/2, 64)]+[Polygon(r).buffer(-RC).buffer(RC, 16) for r in net.interiors if len(r.coords) < 9]
corner = [(x, z) for r in net.interiors if len(r.coords) < 9 for x, z in np.array(r.coords)[:-1]]; print('네모 창 모서리 (둥글림 R2)', np.round(corner, 1).tolist())
def mesh():
    g = gmsh; g.initialize(); g.option.setNumber('General.Terminal', 0); o = g.model.occ
    def surf(P): c = np.array(P.simplify(.02).exterior.coords)[:-1]; p = [o.addPoint(x, z, 0) for x, z in c]; return (2, o.addPlaneSurface([o.addCurveLoop([o.addLine(a, b) for a, b in zip(p, p[1:]+p[:1])])]))
    A = [surf(SE)]; C = [surf(q) for q in hole]+[(2, o.addDisk(207, 73.5, 0, 10.2, 10.2)), (2, o.addDisk(286, PZ, 0, RP, RP))]; A, _ = o.cut(A, C); r = [surf(RIB)]; r2, _ = o.cut(r, [(2, o.addDisk(286, PZ, 0, RP, RP))]+[(2, o.addDisk(207, 73.5, 0, 10.2, 10.2))]+[surf(q) for q in hole]); d, _ = o.cut([surf(DB)], [(2, o.addDisk(286, PZ, 0, RP, RP))]); o.fragment(A, r2+d); o.removeAllDuplicates(); o.synchronize()
    f = g.model.mesh.field; f.add('MathEval', 1); f.setString(1, 'F', f'{hs}+0.16*Fabs(Sqrt((x-286)^2+(y-{PZ})^2)-{RP})'); f.add('Constant', 3); f.setNumber(3, 'VIn', 2.5); f.setNumber(3, 'VOut', 2.5); L_ = [1, 3]; [(f.add('MathEval', 10+i), f.setString(10+i, 'F', f'{1.4*hs}+0.16*Sqrt((x-{x})^2+(y-{z})^2)'), L_.append(10+i)) for i, (x, z) in enumerate(corner+[(WH[0], WH[1]-DZ+DW/2)])]; f.add('Min', 2); f.setNumbers(2, 'FieldsList', L_); f.setAsBackgroundMesh(2); [g.option.setNumber('Mesh.'+k, v) for k, v in (('MeshSizeExtendFromBoundary', 0), ('MeshSizeFromPoints', 0), ('MeshSizeFromCurvature', 0), ('Algorithm', 6))]; g.model.mesh.generate(2)
    t, X, _ = g.model.mesh.getNodes(); X = X.reshape(-1, 3)[:, :2]; ix = np.zeros(int(t.max())+1, int); ix[t] = np.arange(len(t)); e = ix[g.model.mesh.getElementsByType(2)[1]].reshape(-1, 3); g.finalize(); u, e = np.unique(e, return_inverse=True); X = X[u]; e = e.reshape(-1, 3); _, i, v = np.unique(X.round(6), axis=0, return_index=True, return_inverse=True); return MeshTri(X[i].T, v.ravel()[e].T)
m = mesh(); c = m.p[:, m.t].mean(1); inR = shapely.contains_xy(RIB, *c); inD = shapely.contains_xy(DB, *c); inR &= np.hypot(c[0]-286, c[1]-PZ) > RP*.999; E2 = ElementVector(ElementTriP2()); V = Basis(m, E2); N = V.N; mD = m.restrict(np.nonzero(inD)[0])
lam = lambda E: (E/(1-NU**2)*NU, E/2/(1+NU))
@BilinearForm
def st(u, v, w): e, d = sym_grad(u), sym_grad(v); return w.a*trace(e)*trace(d)+2*w.b*ddot(e, d)
@BilinearForm
def gl(u, v, w): return KG*w.k*dot(u, v)
P0 = V.with_element(__import__('skfem').ElementTriP0()); one = lambda a: P0.interpolate(np.asarray(a, float)); LC, LP = lam(EC), lam(EP)
K1 = asm(st, V, a=one(2*LC[0]*inR+LP[0]), b=one(2*LC[1]*inR+LP[1])); K2 = asm(st, V, a=one(TD*LC[0]*inD), b=one(TD*LC[1]*inD)); G = asm(gl, V, k=one(inD)); K = sp.bmat([[K1+G, -G], [-G, K2+G]]).tocsr()
hf = m.facets_satisfying(lambda x: np.abs(np.hypot(x[0]-286, x[1]-PZ)-RP) < .02, boundaries_only=True); of = m.facets_satisfying(lambda x: shapely.distance(SE.exterior, shapely.points(x[0], x[1])) < .03, boundaries_only=True); sf = m.facets_satisfying(lambda x: np.abs(np.hypot(x[0]-207, x[1]-73.5)-10.2) < .05, boundaries_only=True)
FB, FO = FacetBasis(m, E2, facets=hf), FacetBasis(m, E2, facets=of); fix = V.get_dofs(sf).flatten(); q = T/2/SE.area; fix = np.r_[fix, fix+N]; used = np.unique(np.r_[V.element_dofs.ravel(), N+V.element_dofs[:, inD].ravel()]); fr = np.setdiff1d(used, fix); LU = sl.splu(K[fr][:, fr].tocsc()); print('마디', m.p.shape[1], '구멍 둘레 칸', len(hf), flush=True)
for s in (1, -1):
    @LinearForm
    def pin(v, w): x, z = w.x[0]-286, w.x[1]-PZ; r = np.hypot(x, z); cc = np.maximum(s*z/r, 0); return cc*(x*v[0]+z*v[1])/r
    @LinearForm
    def flow(v, w): return q*s*(w.n[1]*v[0]-w.n[0]*v[1])
    p = asm(pin, FB); ez = V.project(lambda x: np.array([0*x[0], 0*x[0]+1])); p *= F/abs(p@ez); o = asm(flow, FO)
    for nm, a in (('두께대로 나눔', .5), ('리브만', 1.), ('덧판만', 0.)):
        u = np.zeros(2*N); u[fr] = LU.solve(np.r_[o+a*p, (1-a)*p][fr]); r = dict()
        for L_, uu, ins in (('리브', u[:N], inR), ('덧판', u[N:], inD)):
            w = FacetBasis(m, E2, facets=hf).interpolate(uu); e = sym_grad(w); t = LC[0]*trace(e)*eye(1+0*trace(e), 2)+2*LC[1]*e; mm = (t[0, 0]+t[1, 1])/2; R_ = np.hypot((t[0, 0]-t[1, 1])/2, t[0, 1]); pk = np.maximum(np.abs(mm+R_), np.abs(mm-R_)); e = sym_grad(V.interpolate(uu)); t = LC[0]*trace(e)*eye(1+0*trace(e), 2)+2*LC[1]*e; mm = (t[0, 0]+t[1, 1])/2; R_ = np.hypot((t[0, 0]-t[1, 1])/2, t[0, 1]); al = np.maximum(np.abs(mm+R_), np.abs(mm-R_))[ins]; cc = c[:, ins]; far = np.hypot(cc[0]-207, cc[1]-73.5) > 14; i = np.where(far, al.max(1), 0).argmax(); r[L_] = f'구멍 {pk.max():.0f} MPa SF {200/pk.max():.2f}, 어디서나 {al.max(1)[i]:.0f} SF {200/al.max(1)[i]:.2f} {cc[:, i].round(1).tolist()}'
        d = V.interpolate(u[:N]-u[N:]); tau = KG*np.hypot(d[0], d[1])[inD]; ar = V.dx[inD]; need = (1-a)*F/ar.sum(); r['풀 MPa'] = f'넘겨야 할 힘/넓이 {need:.2f} (허용 1.25 이면 SF {1.25/max(need, 1e-9):.2f}), 크기 평균 {(tau*ar).sum()/ar.sum():.2f}, 1 % 넓은 가장 센 {np.sort((tau*ar).sum(1)/ar.sum(1))[-max(1, len(tau)//100):].min():.1f}, 꼭대기 {tau.max():.1f}'; print('핀', '위로' if s > 0 else '아래로', nm, r, flush=True)
print('하중 합 확인', round(float(o@ez), 1), round(float(p@ez), 1))
