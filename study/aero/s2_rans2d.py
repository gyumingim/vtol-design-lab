"""2단계 나: 2D RANS (SU2 비압축성) ↔ UIUC 풍동, SD7062 (우리 날개꼴) Re 30만. 난류 모델·천이 모델 유무·격자 3단계. python s2_rans2d.py mesh|run <이름>...|post"""
from su2run import *; import gmsh, itertools
C = .204; RE = 3e5; V = RE*NU/C; W2 = WORK/'r2d'; W2.mkdir(exist_ok=True); GR = dict(c=1.5, m=1.0, f=1/1.5, k=1.5, j=5., q=1.5)      # 격자 간격 비 1.5
def mesh(g):
    r = GR[g]; gmsh.initialize(); gmsh.option.setNumber('General.Terminal', 0); gmsh.model.add('a'); X = FOIL.copy(); up = X[:np.argmin(X[:, 0])+1]; lo = X[np.argmin(X[:, 0]):]
    # 뒷전을 닫음: 두께 0.7 % 를 앞에서부터 선형으로 뺌
    m = (up[0, 1]+lo[-1, 1])/2; up = np.c_[up[:, 0], up[:, 1]-up[:, 0]*(up[0, 1]-m)]; lo = np.c_[lo[:, 0], lo[:, 1]-lo[:, 0]*(lo[-1, 1]-m)]; G_ = gmsh.model.geo
    n = int(round(130/r)); s = (1-np.cos(np.linspace(0, np.pi, n+1)))/2; s = .7*s+.3*np.linspace(0, 1, n+1)
    def res(P): d = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]; from scipy.interpolate import CubicSpline; cs = CubicSpline(d, P); return cs(s*d[-1])
    P = np.vstack([res(up)[:-1], res(lo)[:-1]])*C; p = [G_.addPoint(x, y, 0) for x, y in P]; L = [G_.addLine(p[i], p[(i+1) % len(p)]) for i in range(len(p))]; [G_.mesh.setTransfiniteCurve(l, 2) for l in L]
    R = 40*C; f = [G_.addPoint(R*np.cos(t)+C/2, R*np.sin(t), 0, 6*C*r) for t in np.arange(4)*np.pi/2]; o = G_.addPoint(C/2, 0, 0); A = [G_.addCircleArc(f[i], o, f[(i+1) % 4]) for i in range(4)]
    S = G_.addPlaneSurface([G_.addCurveLoop(A), G_.addCurveLoop(L)]); G_.synchronize(); F = gmsh.model.mesh.field
    b = F.add('BoundaryLayer'); F.setNumbers(b, 'CurvesList', L); K3 = g in 'kjq'; F.setNumber(b, 'Size', 2.67e-5 if K3 else 1.0e-5*r); F.setNumber(b, 'Ratio', (1.2 if g == 'q' else 1.39) if K3 else 1.12**r); F.setNumber(b, 'Thickness', .007 if K3 else .010); F.setNumber(b, 'Quads', 1); F.setNumbers(b, 'FanPointsList', [p[0]]); F.setNumbers(b, 'FanPointsSizesList', [int(20/r)]); F.setAsBoundaryLayer(b)
    d = F.add('Distance'); F.setNumbers(d, 'CurvesList', L); F.setNumber(d, 'Sampling', 3); t = F.add('Threshold'); F.setNumber(t, 'InField', d); F.setNumber(t, 'SizeMin', .012*C*r); F.setNumber(t, 'SizeMax', 6*C*r); F.setNumber(t, 'DistMin', .1*C); F.setNumber(t, 'DistMax', 38*C)
    bx = F.add('Box'); [F.setNumber(bx, k, v) for k, v in dict(VIn=.03*C*r, VOut=6*C*r, XMin=0, XMax=4*C, YMin=-.25*C, YMax=.35*C, Thickness=8*C).items()]; mn = F.add('Min'); F.setNumbers(mn, 'FieldsList', [t, bx]); F.setAsBackgroundMesh(mn)
    [gmsh.option.setNumber('Mesh.'+k, v) for k, v in dict(MeshSizeExtendFromBoundary=0, MeshSizeFromPoints=0, MeshSizeFromCurvature=0, Algorithm=5).items()]
    gmsh.model.addPhysicalGroup(1, L, name='foil'); gmsh.model.addPhysicalGroup(1, A, name='far'); gmsh.model.addPhysicalGroup(2, [S], name='v'); gmsh.model.mesh.generate(2); N = len(gmsh.model.mesh.getNodes()[0]); gmsh.write(str(W2/f'{g}.su2')); gmsh.finalize(); print(g, N, '마디'); return N
# 격자 k = 3D A20 과 같은 벽 층 (늘림 1.39) + 겉면은 c, j = 벽 층·겉면 둘 다 3D 만큼 거침, q = 늘림만 1.2
def cfg(g, turb, a, it=6000):
    q = np.radians(a); d = dict(SOLVER='INC_RANS', KIND_TURB_MODEL='SA' if turb == 'SA' else 'SST', RESTART_SOL='NO', INC_DENSITY_MODEL='CONSTANT', INC_DENSITY_INIT=RHO, INC_VELOCITY_INIT=f'( {V*np.cos(q):.6f}, {V*np.sin(q):.6f}, 0 )', INC_NONDIM='DIMENSIONAL', VISCOSITY_MODEL='CONSTANT_VISCOSITY', MU_CONSTANT=RHO*NU, FREESTREAM_TURBULENCEINTENSITY=.0008, FREESTREAM_TURB2LAMVISCRATIO=1. if 'LM' in turb else 5.,
        REF_ORIGIN_MOMENT_X=.25*C, REF_ORIGIN_MOMENT_Y=0, REF_ORIGIN_MOMENT_Z=0, REF_LENGTH=C, REF_AREA=C, MARKER_HEATFLUX='( foil, 0.0 )', MARKER_FAR='( far )', MARKER_PLOTTING='( foil )', MARKER_MONITORING='( foil )', NUM_METHOD_GRAD='GREEN_GAUSS', CFL_NUMBER=1, CFL_ADAPT='YES', CFL_ADAPT_PARAM="( 0.5, 1.05, 1, 100 )", LINEAR_SOLVER='FGMRES', LINEAR_SOLVER_PREC='ILU', LINEAR_SOLVER_ERROR='1E-4', LINEAR_SOLVER_ITER=8, CONV_NUM_METHOD_FLOW='FDS', MUSCL_FLOW='YES', SLOPE_LIMITER_FLOW='NONE', TIME_DISCRE_FLOW='EULER_IMPLICIT', CONV_NUM_METHOD_TURB='SCALAR_UPWIND', MUSCL_TURB='NO', TIME_DISCRE_TURB='EULER_IMPLICIT', CFL_REDUCTION_TURB=.5, ITER=it, CONV_FIELD='( DRAG, LIFT )', CONV_RESIDUAL_MINVAL=-12, CONV_CAUCHY_ELEMS=200, CONV_CAUCHY_EPS='2E-6', CONV_STARTITER=1000, MESH_FILENAME=f'../{g}.su2', MESH_FORMAT='SU2', TABULAR_FORMAT='CSV', CONV_FILENAME='history', HISTORY_OUTPUT='( ITER, RMS_RES, AERO_COEFF )', SCREEN_OUTPUT='( INNER_ITER, RMS_PRESSURE, RMS_TKE, LIFT, DRAG )', OUTPUT_FILES='( RESTART, SURFACE_CSV )', OUTPUT_WRT_FREQ=20000, SCREEN_WRT_FREQ_INNER=100)
    if turb != 'SA': d['SST_OPTIONS'] = 'V2003m'
    if 'LM' in turb: d.update(KIND_TRANS_MODEL='LM')
    return d
CASES = {f'{g}_{t}_a{a}': (g, t, a) for g, t, a in [('m', t, a) for t in ('SA', 'SST', 'SSTLM') for a in (0, 4, 8, 11)]+[(g, t, 4) for g in 'cf' for t in ('SA', 'SST', 'SSTLM')]+[('k', 'SA', 4), ('j', 'SA', 4), ('q', 'SA', 4)]}
def do(n):
    g, t, a = CASES[n]; f = W2/n; f.mkdir(exist_ok=True); r = run(f, cfg(g, t, a), 1, n=2); s = tail_stat(f, ('CL', 'CD', 'CMz')); (f/'done.json').write_text(json.dumps(dict(r, **s))); print(n, r, {k: (round(v['mean'], 5), round(v['amp'], 6)) for k, v in s.items()}, flush=True)
if __name__ == '__main__':
    if sys.argv[1] == 'mesh1': mesh(sys.argv[2])
    if sys.argv[1] == 'mesh': save('s2_mesh2d.json', dict(stamp(gmsh='4.15.2'), 마디={g: mesh(g) for g in GR}))
    if sys.argv[1] == 'run': [do(n) for n in (sys.argv[2:] or CASES) if not (W2/n/'done.json').exists()]
    if sys.argv[1] == 'post':
        S = {}
        for n in CASES:
            f = W2/n/'done.json'
            if f.exists(): J = json.loads(f.read_text()); S[n] = dict(CL=J['CL']['mean'], CD=J['CD']['mean'], Cm_풀이부호=J['CMz']['mean'], CL흔들림=J['CL']['amp'], CD흔들림=J['CD']['amp'], 판정='발산 (버림)' if J['rc'] or abs(J['CL']['mean']) > 5 else '수렴' if J['CD']['amp'] < .02*abs(J['CD']['mean']) else '흔들림 (버림)')
        save('s2_rans2d.json', dict(stamp(풀이='SU2 8.5.0 2D 정상, SD7062, Re 30만', 격자='c 거침, m 중간, k·q·j 는 벽 층 바꿈'), 풀이=S)); [print(n, {a: (round(b, 4) if not isinstance(b, str) else b) for a, b in v.items()}) for n, v in S.items()]
