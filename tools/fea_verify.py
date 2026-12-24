"""구조 해석 도구 검산: 답을 아는 문제 4개. python tools/fea_verify.py -> results_2m/fea_verify.json"""
import functools; print = functools.partial(print, flush=True)
import fea_core as C, numpy as np, json, datetime, math, time, trimesh, manifold3d as m3
def man(m): q = m.to_mesh(); return np.asarray(q.vert_properties)[:, :3].astype(float), np.asarray(q.tri_verts)
def cyl(r, L, n=96): return m3.Manifold.cylinder(L, r, r, n)
def solve(M, E, fixed, F, Cx=None):
    A = C.springs(M, C.assemble(M, E, Cx), fixed, 1e7); S = C.Solver(A); u = S(F.ravel())[:, 0]; S.free(); return u, S.res
R = {}
# 1 외팔보 관 Ø20/18, 길이 200, 끝 힘 10 N, 카본 E 70 GPa (등방)
P, L, E0 = 10., 200., 70e3; I = math.pi/64*(20**4-18**4); th = P*L**3/(3*E0*I)+P*L/(.5*E0/2.7*math.pi/4*(400-324))
for h in (3., 1.5):
    M = C.mesh('v_tube', *man(cyl(10, L)-cyl(9, L+2).translate([0, 0, -1])), h=h); E = np.full(M.qx.shape[:2], E0); fx = np.where(M.X[:, 2] < .01)[0]; n, w = C.face_w(M, np.where((M.Fn[:, 2] > .99) & (M.Fc[:, 2] > L-.1))[0]); F = C.wrench(M, n, w, (P, 0, 0), (0, 0, 0), (0, 0, L))
    t = time.time(); u, r = solve(M, E, fx, F); s = C.stress(M, u, E); q = M.qx; m = np.abs(q[..., 2]-L/2) < 3; pr = s[m][:, 2]; ex = -P*(L-q[m][:, 2])*q[m][:, 0]/I*-1
    k = (pr@ex)/(ex@ex); d = u.reshape(-1, 3)[n, 0].mean(); R[f'외팔보 관 (망 {h} mm)'] = dict(처짐=round(d, 4), 식=round(th, 4), 처짐오차pct=round(100*(d/th-1), 2), 응력오차pct=round(100*(abs(k)-1), 2), 요소=len(M.T), 초=round(time.time()-t, 1)); print(list(R.items())[-1])
# 2 구멍 난 판: 폭 40, 두께 3, 구멍 Ø10, 당김. Kt = 순단면 기준 (Heywood) 2 + (1-d/W)^3
W, d, t_, H = 40., 10., 3., 120.; Kt = 2+(1-d/W)**3; nom = 1*W/(W-d)
for h in (2., 1.):
    M = C.mesh('v_hole', *man(m3.Manifold.cube([W, H, t_]).translate([-W/2, -H/2, 0])-cyl(d/2, 10, 128).translate([0, 0, -2])), h=h); E = np.full(M.qx.shape[:2], C.E_PLA); F = np.zeros((M.nn, 3))
    for sg in (1, -1): n, w = C.face_w(M, np.where(M.Fn[:, 1]*sg > .99)[0]); F[n, 1] += sg*w
    ce = np.argsort(np.linalg.norm(M.X-[0, -H/2, 1.5], axis=1))[:30]; A = C.springs(M, C.assemble(M, E), ce, 1e2); S = C.Solver(A); u = S(F.ravel())[:, 0]; S.free(); U = u.reshape(-1, 3); g, _ = C.gmats(M.X[M.T], np.eye(4)); Hh = np.einsum('eqnx,eny->eqxy', g, U[M.T10]); ep = np.stack([Hh[..., 0, 0], Hh[..., 1, 1], Hh[..., 2, 2]], -1); la = C.NU*C.E_PLA/((1+C.NU)*(1-2*C.NU)); sy = la*ep.sum(-1)+C.E_PLA/(1+C.NU)*ep[..., 1]
    q = M.X[M.T]; m = (np.abs(np.hypot(q[..., 0], q[..., 1])-d/2) < .03) & (np.abs(q[..., 1]) < .35); pk = sy[m].mean(); r2 = (np.hypot(q[..., 0], q[..., 1]) < 1e9)
    R[f'구멍 난 판 Kt (망 {h} mm)'] = dict(계산=round(float(pk/nom), 3), 식=round(Kt, 3), 오차pct=round(float(100*(pk/nom/Kt-1)), 2), 요소=len(M.T)); print(R[f'구멍 난 판 Kt (망 {h} mm)'])
# 3 출력 벽: 속이 거의 빈 상자 보 (벽 3 mm 껍데기 = 0.5 + 채움 5 % + 0.5), 4점 굽힘 대신 순수 굽힘. 답 = 껍질만 센 단면
b, hh, L = 60., 50., 200.; box = m3.Manifold.cube([b, hh, L]).translate([-b/2, -hh/2, 0])-m3.Manifold.cube([b-6, hh-6, L+2]).translate([-b/2+3, -hh/2+3, -1])
Ib = lambda x, y: x*y**3/12; EI = C.E_PLA*(Ib(60, 50)-Ib(59, 49)+Ib(55, 45)-Ib(54, 44))+C.core_E(.05)*(Ib(59, 49)-Ib(55, 45))
for h in (4., 2.5):
    M = C.mesh('v_box', *man(box), h=h); dp = M.depth(); d_side = np.minimum(1e9, dp); q = M.qx; end = np.minimum(q[..., 2], L-q[..., 2]); d3 = np.minimum.reduce([np.abs(np.abs(q[..., 0])-b/2), np.abs(np.abs(q[..., 1])-hh/2)]); ins = np.maximum(np.abs(q[..., 0])-(b/2-3), np.abs(q[..., 1])-(hh/2-3)); dd = np.minimum(d3, np.abs(ins)); E = np.where(dd < .5, C.E_PLA, C.core_E(.05)); E2 = np.where(dp < .5, C.E_PLA, C.core_E(.05))
    n, w = C.face_w(M, np.where((M.Fn[:, 2] > .99))[0]); F = C.wrench(M, n, w, (0, 0, 0), (1e4, 0, 0), (0, 0, L)); o = {}
    for nm, EE in (('벽', E), ('자동깊이', E2)):
        u, r = solve(M, EE, np.where(M.X[:, 2] < .01)[0], F); s = C.stress(M, u, EE); m = (np.abs(q[..., 2]-L/2) < 15) & (EE > 1e3); ex = C.E_PLA*1e4*q[m][:, 1]/EI; k = (s[m][:, 2]@ex)/(ex@ex); th_ = 1e4*L/EI; U = u.reshape(-1, 3); a = np.polyfit(M.X[n, 1], U[n, 2], 1)[0]; o[nm] = dict(회전오차pct=round(100*(abs(a)/th_-1), 2), 응력오차pct=round(100*(abs(k)-1), 2))
    R[f'출력 벽 상자 보 (망 {h} mm)'] = dict(**o, 껍질부피_오차pct=round(100*float((M.vol[:, None]*C.QW*(dp < .5)).sum()/(L*(60*50-59*49+55*45-54*44))-100/100)*1, 2), 요소=len(M.T)); print(R[f'출력 벽 상자 보 (망 {h} mm)'])
# 4 다른 풀이와 비교: scikit-fem 으로 같은 망·같은 하중 (외팔보 관 3 mm)
from skfem import MeshTet, Basis, ElementVector, ElementTetP2, condense; from skfem.models.elasticity import linear_elasticity, lame_parameters
M = C.mesh('v_tube', h=3.); E = np.full(M.qx.shape[:2], E0); fx = np.where(M.X[:, 2] < .01)[0]; n, w = C.face_w(M, np.where((M.Fn[:, 2] > .99) & (M.Fc[:, 2] > 199.9))[0]); F = C.wrench(M, n, w, (P, 0, 0), (0, 0, 0), (0, 0, 200)); u, _ = solve(M, E, fx, F)
mm = MeshTet(M.X[:M.nv].T, M.T.T); B = Basis(mm, ElementVector(ElementTetP2()), intorder=4); K = linear_elasticity(*lame_parameters(E0, C.NU)).assemble(B); X = B.doflocs; tr = C.cKDTree(M.X); dn, ix = tr.query(X.T); comp = np.zeros(B.N, int); comp[B.nodal_dofs] = np.arange(3)[:, None]; comp[B.edge_dofs] = np.arange(3)[:, None]; f = F[ix, comp]; Dd = np.where(X[2] < .01)[0]; us = solve_ = __import__('skfem').solve(*condense(K, f, D=Dd)); d1, d2 = u.reshape(-1, 3)[ix, comp], us
R['다른 유한요소 (scikit-fem) 와 차이'] = dict(처짐차이pct=round(float(100*np.abs(d1-d2).max()/np.abs(d2).max()), 4)); print(R['다른 유한요소 (scikit-fem) 와 차이'])
# 5 격자 방법 (fea_grid, 몸통에 씀): 비스듬히 놓은 구멍 판과 출력 벽 상자 보
import fea_grid as Q
for h in (3., 2., 1.5):
    m = (m3.Manifold.cube([W, H, t_]).translate([-W/2, -H/2, 0])-cyl(5, 10, 128).translate([0, 0, -2])).rotate([0, 0, 20]); g = Q.Grid(*man(m), h=h, walls=9, name='구멍 판'); a = math.radians(20); e = np.array([-math.sin(a), math.cos(a), 0]); f = 0
    for q in (1, -1): k = (g.N@e)*q > .99; f = f+g.fpoint(g.P[k], q*e[None]*g.W[k][:, None])
    g.spring(g.P[np.argsort(np.linalg.norm(g.P, axis=1))[:400]], .01); g.solve_setup(); S = g.stress(g.solve(f[None])[0]); p = g.pts(); syy = S[..., 0]*e[0]**2+S[..., 1]*e[1]**2+2*S[..., 5]*e[0]*e[1]; al = p@e; far = (np.abs(al) > 28) & (np.abs(al) < 35) & (g.cov > .9)
    r1 = np.hypot(p[..., 0], p[..., 1]); ed = (r1 > 5) & (r1 < 5.4) & (np.abs(al) < .8) & (g.cov > .6); R[f'격자 방법: 구멍 난 판 (칸 {h} mm)'] = dict(고른곳오차pct=round(100*(float(syy[far].mean())-1), 1), 가장자리한점_Kt오차pct=round(100*(float(syy[g.cov > .6].max())/nom/Kt-1), 1)); print(R[f'격자 방법: 구멍 난 판 (칸 {h} mm)'])
for h in (3., 2.):
    ang = 15; g = Q.Grid(*man(box.rotate([0, 0, ang])), h=h, walls=1, name='상자 보'); a = math.radians(ang); X = np.array([math.cos(a), math.sin(a), 0]); Y = np.array([-math.sin(a), math.cos(a), 0]); g.spring(g.P[g.N[:, 2] < -.99], 1e3); f = g.patch(g.N[:, 2] > .99, (0, 0, 0), 1e4*X, (0, 0, L)); g.solve_setup(); u = g.solve(f[None])[0]; S = g.stress(u); p = g.pts(); m = g.skin & (g.cov > .9) & (np.abs(p[..., 2]-L/2) < 15); ex = C.E_PLA*1e4*(p@Y)[m]/EI; k = (S[..., 2][m]@ex)/(ex@ex); i, s = g.locate(np.array([Y*25+[0, 0, L-.1], -Y*25+[0, 0, L-.1]])); N = Q.shp(s)[0]; uz = np.einsum('ma,ma->m', N, u[g.con[i]][..., 2])
    R[f'격자 방법: 출력 벽 상자 보 (칸 {h} mm)'] = dict(응력오차pct=round(100*(abs(float(k))-1), 1), 회전오차pct=round(100*(abs(float(uz[0]-uz[1]))/50/(1e4*L/EI)-1), 1)); print(R[f'격자 방법: 출력 벽 상자 보 (칸 {h} mm)'])
json.dump(C.clean(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 도구='fTetWild (pytetwild 0.4.2) 망 + 10절점 사면체 (tools/fea_core.py) + PARDISO (pypardiso)', 결과=R)), open(C.ROOT/'results_2m/fea_verify.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
