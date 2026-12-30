"""옆판과 덧판을 겉선에 맞춘 세모 그물 (2차) 로 푼 평면 응력. plate_edge.py 의 네모 그물은 완만한 겉선을 계단으로 만들어 가장자리 값이 그물마다 5~8 % 흔들려서 만들었다 (12-30).
python runjob.py 15 plate_fit.py <가장 작은 그물 mm> t=2 [in=0.3|0] [oin=바깥 덧판 아랫변을 안으로 mm] [to=바깥 핀 덧판 두께] [sl=뒤를 비스듬히 + 앞 아랫변 안으로 mm] [cr=바깥 덧판 앞 모서리 반지름]   in = 안쪽 덧판 아랫변을 옆판보다 안으로 넣은 폭 (기본 = iface 의 겉선)
하중과 가정은 plate_edge.py 와 같음: 등방 55 GPa, 허용 200 MPa, 층은 다 붙어 있음, 앞 스파 구멍 고정, 핀은 cos 누름, 옆 휨과 벗겨짐은 못 봄
판정 (12-30, 고친 그물의 결과를 보기 전에 정함): 덧판이 판의 겉선에서 시작하는 점은 수학적 모서리라 그물을 줄일수록 값이 커진다. 그래서 (가) 겉선 위 어느 점이든 반지름 1.0 mm (판 두께의 절반) 안 응력의 넓이 평균 (모서리도 넣음) 과 (나) 그 모서리에서 1.0 mm 밖의 한 점 최고값, 둘 가운데 낮은 안전율을 쓰고, 그물 두 개 가운데 낮은 쪽을 쓴다."""
import sys, json, pathlib, numpy as np, shapely, gmsh, skfem as fe
from shapely.geometry import Polygon, Point, box, LineString; from shapely.ops import unary_union, polygonize
from skfem.helpers import ddot, sym_grad, eye, trace
def outer_doubler(O, inset=1., cr=5.):      # 바깥 핀 덧판의 겉선 (12-30): 앞 아랫변을 판보다 inset 안으로, 앞 모서리 둥글게, 뒤 아랫변은 (300, 63.5) ~ (342, 65.5) 로 비스듬히 (body 가 잰 B2 까지 0.32)
    lo = LineString(sorted(q for q in O.exterior.coords[:-1] if q[1] < 68 and 255 < q[0] < 296)); A = box(276, 55, 300, 84).intersection(O).difference(lo.buffer(inset, quad_segs=32)) if inset else box(276, 55, 300, 84).intersection(O)
    B = Polygon([(296, 63.3), (300, 63.5), (342, 65.5), (342, 84), (296, 84)]).intersection(O.union(box(300, 60, 342, 76.3))); S = A.union(B); F = S.buffer(-cr, quad_segs=32).buffer(cr, quad_segs=32).intersection(box(0, 0, 290, 200)) if cr else S.intersection(box(0, 0, 290, 200)); return F.union(S.intersection(box(289.9, 0, 400, 200)))
K = json.load(open(pathlib.Path(__file__).with_name('iface.json'), encoding='utf8'))['keel']; h = float(sys.argv[1]); a_ = dict(q.split('=') for q in sys.argv[2:]); ti = float(a_.get('t', 2)); E, nu = 55000., .3
W = box(196, 40, 345, 110); O = Polygon(K['outline']).intersection(W); D = Polygon(K['tail_doubler']['outline']).intersection(W)
if 'in' in a_:
    D = O.intersection(box(196, 58, 334, 95)); e = float(a_['in'])
    if e: D = D.difference(LineString(sorted(q for q in O.exterior.coords[:-1] if q[1] < 68)).buffer(e, quad_segs=32))
pd = K['pin_doubler']; T = pd['tail']; out = box(*[pd['x'][0], pd['z'][0], pd['x'][1], pd['z'][1]]).intersection(O.union(box(T['x'][0], T['z'][0], T['x'][1], T['z'][1])))
if 'oin' in a_: out = out.difference(LineString(sorted(q for q in O.exterior.coords[:-1] if q[1] < 68)).buffer(float(a_['oin']), quad_segs=32))      # 바깥 덧판 아랫변도 안으로
out = Polygon(pd['outline']) if 'outline' in pd else out
if 'sl' in a_: out = outer_doubler(O, float(a_['sl']), float(a_.get('cr', 0)))
elif 'cr' in a_: q_ = float(a_['cr']); out = out.buffer(-q_, quad_segs=32).buffer(q_, quad_segs=32).intersection(box(0, 0, 290, 200)).union(out.intersection(box(290, 0, 400, 200)))      # 앞 모서리 둥글게
nt = K['outer_notch']; fr = O.intersection(box(196, 58, 232, 95)).difference(Point(nt['x'], nt['z']).buffer(nt['d']/2, 32))
SP, PF, PR, PZ = (207., 73.5, 10.2), (236., 76.48, 4.1), (310., 73.73, 4.1), (286., 73., 7.2); SC = [(229., 66.), (229., 86.), (256., 75.5), (272., 69.), (300., 73.), (320., 71.6)]
HO = [SP, PF, PR, PZ]+[(*q, 1.7) for q in SC]+[(337., 71., 1.7)]; hol = unary_union([Point(x, z).buffer(r, 48) for x, z, r in HO]); L = [(S.difference(hol), t) for S, t in ((O, float(a_.get('tp', 2))), *(() if 'noout' in a_ else ((out.intersection(O).intersection(box(*[float(v) for v in a_['pat'].split(',')][:1], 0, float(a_['pat'].split(',')[1]), 99)), float(a_.get('to', 2))),) if 'pat' in a_ else ((out, float(a_.get('to', pd['t']))), (fr, 2.5))), (D, ti))]      # tp= 옆판 두께, noout=1 바깥 덧판 없음
F = [f for f in polygonize(shapely.union_all([S.boundary for S, _ in L], grid_size=.02).geoms) if any(S.buffer(.005).contains(f.representative_point()) for S, _ in L)]; thin = [(round(f.area/f.length*2, 3), [round(v, 1) for v in f.centroid.coords[0]]) for f in F if f.area/f.length*2 < .15]; print('면', len(F), '얇은 조각 (폭, 자리)', thin)
gmsh.initialize(); gmsh.option.setNumber('General.Terminal', 0); g = gmsh.model.geo; PT, LN = {}, {}
def pt(q):
    q = (round(q[0], 4), round(q[1], 4))
    if q not in PT: PT[q] = g.addPoint(*q, 0)
    return PT[q]
def ln(a, b): a, b = pt(a), pt(b); k = (min(a, b), max(a, b)); LN.setdefault(k, None); LN[k] = LN[k] or g.addLine(*k); return LN[k] if a < b else -LN[k]
for f in F: g.addPlaneSurface([g.addCurveLoop([ln(a, b) for a, b in zip(R.coords[:-1], R.coords[1:]) if a != b]) for R in [f.exterior, *f.interiors]])
g.synchronize(); fl = gmsh.model.mesh.field; fl.add('Distance', 1); near = [s for s in LN.values()]; fl.setNumbers(1, 'CurvesList', near); fl.setNumber(1, 'Sampling', 20); fl.add('Threshold', 2)
for k, v in dict(InField=1, SizeMin=h, SizeMax=2., DistMin=.4, DistMax=6.).items(): fl.setNumber(2, k, v)
fl.setAsBackgroundMesh(2)
for o in ('MeshSizeExtendFromBoundary', 'MeshSizeFromPoints', 'MeshSizeFromCurvature'): gmsh.option.setNumber('Mesh.'+o, 0)
gmsh.model.mesh.generate(2); id_, xy, _ = gmsh.model.mesh.getNodes(); tr = np.array(gmsh.model.mesh.getElementsByType(2)[1]).reshape(-1, 3); gmsh.finalize(); M_ = np.zeros(int(id_.max())+1, int); M_[id_.astype(int)] = np.arange(len(id_)); xy = xy.reshape(-1, 3)[:, :2]; tr = M_[tr.astype(int)]; us = np.unique(tr); M_ = np.zeros(len(xy), int); M_[us] = np.arange(len(us)); m = fe.MeshTri(xy[us].T, M_[tr].T)
c = m.p[:, m.t].mean(1); rim_ = [S0.exterior for S0 in (out, fr)] if 'tap' in a_ and 'noout' not in a_ else []      # tap=mm: 바깥 덧판의 둘레를 0.3 mm 까지 비스듬히 (tap2=앞 끝만 이면 x 276, 232 끝만)
def thin_(k, t): d = shapely.distance(shapely.points(*c), rim_[k]) if a_.get('only') != 'end' else np.where(c[0] > 260, c[0]-276, 232-c[0]); d = np.where(c[0] > 260, shapely.distance(shapely.points(*c), rim_[0])+np.maximum(0, c[0]-float(a_['fx'])), 232-c[0]) if 'fx' in a_ else d; return np.clip(.3+(t-.3)*np.maximum(d, 0)/float(a_['tap']), .3, t)
th = sum((thin_(k-1, t) if rim_ and k in (1, 2) else t)*shapely.contains_xy(S, *c) for k, (S, t) in enumerate(L)); V = fe.ElementVector(fe.ElementTriP2()); ib = fe.Basis(m, V); p0 = fe.Basis(m, fe.ElementTriP0(), quadrature=ib.quadrature); t_ = p0.interpolate(th)
sig = lambda e: E/(1-nu**2)*((1-nu)*e+nu*eye(trace(e), 2)); A = fe.BilinearForm(lambda u, v, w: w.t*ddot(sig(sym_grad(u)), sym_grad(v))).assemble(ib, t=t_)
bf = m.boundary_facets(); mid = m.p[:, m.facets[:, bf]].mean(1); ring = lambda x, z, r: bf[abs(np.hypot(mid[0]-x, mid[1]-z)-r) < .06]
def pin(x, z, r, Fz):
    fb = fe.FacetBasis(m, V, facets=ring(x, z, r)); T_ = fb.with_element(fe.ElementTriP0()).interpolate(th); s = np.sign(Fz)
    def tr_(w): d = w.x-np.array([x, z])[:, None, None]; d = d/np.sqrt((d**2).sum(0)); return np.maximum(0, d[1]*s)*w.t, d
    n = fe.Functional(lambda w: tr_(w)[0]*tr_(w)[1][1]).assemble(fb, t=T_); return fe.LinearForm(lambda v, w: tr_(w)[0]*(tr_(w)[1][0]*v[0]+tr_(w)[1][1]*v[1])).assemble(fb, t=T_)*Fz/n
def cheek(N):
    k = lambda w: (w.x[0] > 222)*(w.x[0] < 334)*(w.x[1] > 62)*(w.x[1] < 88)*1.; xm = fe.Functional(lambda w: k(w)*w.x[0]).assemble(ib)/fe.Functional(k).assemble(ib); n = fe.Functional(lambda w: k(w)*(w.x[0]-xm)*w.x[0]).assemble(ib)
    return fe.LinearForm(lambda v, w: k(w)*(w.x[0]-xm)*v[1]).assemble(ib)*N/n+pin(*PZ, -N/79)
def screws(N): w = np.array([q[0] for q in SC]); w -= w.mean(); f = N/(w*[q[0] for q in SC]).sum()*w; return sum(pin(*q, 1.7, v) for q, v in zip(SC, f))+pin(*PZ, -N/79)
pins = lambda P: pin(*PR, P)+pin(*PF, -P)+pin(*PZ, -P*74/79)
X = m.p[:, m.t]; tv = np.c_[m.t.ravel(), np.tile(np.arange(m.t.shape[1]), 3)]; lo_ = np.full(m.p.shape[1], 99.); hi_ = np.zeros(m.p.shape[1]); np.minimum.at(lo_, tv[:, 0], th[tv[:, 1]]); np.maximum.at(hi_, tv[:, 0], th[tv[:, 1]])
bn = np.unique(m.facets[:, bf]); oe = np.array([O.exterior.distance(Point(*q)) < .03 for q in m.p[:, bn].T]); K_ = bn[oe & (hi_[bn]-lo_[bn] > .5) & (m.p[0, bn] > 222) & (m.p[0, bn] < 334)]; CO = m.p[:, K_].T; print('겉선 모서리', sorted({(round(float(x)), round(float(z))) for x, z in CO}))
from scipy.spatial import cKDTree
e1, e2 = m.p[:, m.t[1]]-m.p[:, m.t[0]], m.p[:, m.t[2]]-m.p[:, m.t[0]]; ar = abs(e1[0]*e2[1]-e1[1]*e2[0])/2; SAM = m.p[:, bn[oe & (m.p[0, bn] > 240) & (m.p[0, bn] < 330)]].T; NB = cKDTree(c.T).query_ball_point(SAM, 1.); far = cKDTree(CO).query(X.reshape(2, -1).T)[0].reshape(X.shape[1:]) > 1. if len(CO) else np.ones(X.shape[1:], bool)
C = lambda s: [('핀 760 N (2.0)', pins(760.*s)), ('핀 930 N (1.2)', pins(930.*s)), ('56 N·m 볼 접착 (2.0)', cheek(56e3*s)), ('56 N·m 나사만 (2.0)', screws(56e3*s)), ('69 N·m 볼 접착 (1.2)', cheek(69e3*s))]
fx = ib.get_dofs(ring(*SP)).all(); I = np.setdiff1d(np.arange(A.shape[0]), fx); import scipy.sparse.linalg as sl; LU = sl.splu(A[I][:, I].tocsc()); lb = fe.Basis(m, V, quadrature=(np.array([[0, 1, 0], [0, 0, 1.]]), np.ones(3)/6))      # 응력은 세모 꼭짓점에서, 평균 안 냄
print('h', h, a_, '세모', m.t.shape[1], '나사 구멍 고리 칸', len(ring(*SC[3], 1.7)), '안쪽 덧판 g 2장', round(2*1.55e-3*ti*D.area, 1), flush=True)
R = lambda x, z, r: np.hypot(X[0]-x, X[1]-z)-r
inn = (X[0] > 222)&(X[0] < 334)
Z = {'아랫변 x 255~300': inn&(X[1] < 63)&(X[0] > 255)&(X[0] < 300), '윗변 x 270~300': (X[1] > 82.5)&(X[0] > 270)&(X[0] < 300), '뿌리 핀 가장자리 1 mm': R(*PZ) < 1, '앞 핀 가장자리 1 mm': R(*PF) < 1, '뒤 핀 가장자리 1 mm': R(*PR) < 1, '나사 가장자리 1 mm': np.min([R(*q, 1.7) for q in SC], 0) < 1}; Z['그 밖'] = inn&~np.any(list(Z.values()), 0)
for s in (1, -1):
    for nm, f in C(s):
        u = np.zeros(A.shape[0]); u[I] = LU.solve(f[I]); S = np.asarray(sig(sym_grad(lb.interpolate(u)))); a = (S[0, 0]+S[1, 1])/2; b = np.hypot((S[0, 0]-S[1, 1])/2, S[0, 1]); P = np.maximum(a+b, b-a).T; o = {}
        for k, q in Z.items(): i = np.where(q, P, 0).argmax(); i = np.unravel_index(i, P.shape); o[k] = (round(float(200/P[i]), 2), [round(float(v), 1) for v in X[(slice(None), *i)]], '당김' if (a+b).T[i] > (b-a).T[i] else '누름')
        if 'prof' in a_: q = Z['아랫변 x 255~300']; e = [(x, round(200/max(P[q&(abs(X[0]-x) < .5)].max(), 1), 2)) for x in range(258, 300, 2)]; print('     아랫변', [(x, float(v)) for x, v in e if 268 <= x <= 284])
        pm = P.mean(0); av = np.array([(pm[q]*ar[q]).sum()/ar[q].sum() if len(q) else 0 for q in NB]); i = av.argmax(); e_ = np.where(far&inn&(Z['아랫변 x 255~300']|Z['윗변 x 270~300']|Z['그 밖']), P, 0); j = np.unravel_index(e_.argmax(), P.shape); print('  ', nm, '방향', s, '판정', round(200/max(av[i], e_[j]), 2), '(가)', round(200/av[i], 2), SAM[i].round(1).tolist(), '(나)', round(200/e_[j], 2), X[(slice(None), *j)].round(1).tolist()); print('      점값', o, flush=True)
