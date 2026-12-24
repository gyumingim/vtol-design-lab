"""2단계 다: 다리 관 (원기둥, Re 2.6만) 과 물방울 덮개를 3D 와 같은 풀이 설정으로. 실험: 원기둥 2D Cd 1.2 (Re 1e4~1e5, Hoerner·Schlichting), 유선형 받침 (두께비 0.3) 정면 기준 Cd 0.06~0.12.
python s2_cyl.py mesh|run <cyl|tear>_<SA|SST>_<st|un>"""
from s2_rans2d import *
D = .02; V0 = 69/3.6; W5 = WORK/'cyl'; W5.mkdir(exist_ok=True)
def cmesh(k):
    from mesh3d import naca10
    gmsh.initialize(); gmsh.option.setNumber('General.Terminal', 0); gmsh.model.add('a'); G_ = gmsh.model.geo
    if k == 'cyl': t = np.linspace(0, 2*np.pi, 161)[:-1]; P = D/2*np.c_[np.cos(t), np.sin(t)]
    else: c_ = .026/.30; u, l = naca10(te=.004, n=90); u = u*[1, 3.]; l = l*[1, 3.]; u[0, 1] = l[-1, 1] = 0; P = np.vstack([u[:-1], l[:-1]])*c_-[.3*c_, 0]
    p = [G_.addPoint(x, y, 0) for x, y in P]; L = [G_.addLine(p[i], p[(i+1) % len(p)]) for i in range(len(p))]; [G_.mesh.setTransfiniteCurve(l, 2) for l in L]; R = 40*D; f = [G_.addPoint(R*np.cos(t), R*np.sin(t), 0) for t in np.arange(4)*np.pi/2]; o = G_.addPoint(0, 0, 0); A = [G_.addCircleArc(f[i], o, f[(i+1) % 4]) for i in range(4)]; S = G_.addPlaneSurface([G_.addCurveLoop(A), G_.addCurveLoop(L)]); G_.synchronize(); F = gmsh.model.mesh.field
    b = F.add('BoundaryLayer'); F.setNumbers(b, 'CurvesList', L); [F.setNumber(b, a, v) for a, v in dict(Size=2e-5, Ratio=1.2, Thickness=.0025, Quads=1).items()]
    if k == 'tear': F.setNumbers(b, 'FanPointsList', [p[0]]); F.setNumbers(b, 'FanPointsSizesList', [15])
    F.setAsBoundaryLayer(b); d = F.add('Distance'); F.setNumbers(d, 'CurvesList', L); t = F.add('Threshold'); F.setNumber(t, 'InField', d); [F.setNumber(t, a, v) for a, v in dict(SizeMin=.04*D, SizeMax=4*D, DistMin=.2*D, DistMax=38*D).items()]; bx = F.add('Box'); [F.setNumber(bx, a, v) for a, v in dict(VIn=.06*D, VOut=4*D, XMin=0, XMax=6*D, YMin=-1.2*D, YMax=1.2*D, Thickness=20*D).items()]; mn = F.add('Min'); F.setNumbers(mn, 'FieldsList', [t, bx]); F.setAsBackgroundMesh(mn)
    [gmsh.option.setNumber('Mesh.'+a, v) for a, v in dict(MeshSizeExtendFromBoundary=0, MeshSizeFromPoints=0, MeshSizeFromCurvature=0, Algorithm=5).items()]; gmsh.model.addPhysicalGroup(1, L, name='foil'); gmsh.model.addPhysicalGroup(1, A, name='far'); gmsh.model.addPhysicalGroup(2, [S], name='v'); gmsh.model.mesh.generate(2); print(k, len(gmsh.model.mesh.getNodes()[0]), '마디'); gmsh.write(str(W5/f'{k}.su2')); gmsh.finalize()
def crun(n):
    k, t, m = n.split('_'); f = W5/n; f.mkdir(exist_ok=True); ref = D if k == 'cyl' else .026; d = cfg(k, t, 0, 3000); d.update(INC_VELOCITY_INIT=f'( {V0}, 0, 0 )', REF_LENGTH=ref, REF_AREA=ref, REF_ORIGIN_MOMENT_X=0, SLOPE_LIMITER_FLOW='VENKATAKRISHNAN', VENKAT_LIMITER_COEFF=.05, FREESTREAM_TURBULENCEINTENSITY=.002, FREESTREAM_TURB2LAMVISCRATIO=5., CFL_ADAPT_PARAM='( 0.5, 1.05, 1, 60 )')
    if m == 'un':      # 흔들림 한 번 = D/(0.2 V) = 5.2 ms, 한 번에 65 걸음, 약 20 번
        d.update(TIME_DOMAIN='YES', TIME_MARCHING='DUAL_TIME_STEPPING-2ND_ORDER', TIME_STEP=8e-5, MAX_TIME=1, TIME_ITER=1300, INNER_ITER=15, CFL_NUMBER=20, CFL_ADAPT='NO', INC_VELOCITY_INIT=f'( {V0}, 0.4, 0 )', OUTPUT_WRT_FREQ=100000, SCREEN_OUTPUT='( TIME_ITER, INNER_ITER, RMS_PRESSURE, LIFT, DRAG )', HISTORY_WRT_FREQ_INNER=0); d.pop('ITER'); d['CONV_STARTITER'] = 5; d['CONV_CAUCHY_ELEMS'] = 100
    r = run(f, d, 1, n=2); s = tail_stat(f, ('CL', 'CD'), .4 if m == 'un' else .2); (f/'done.json').write_text(json.dumps(dict(r, **s))); print(n, r, s, flush=True)
if __name__ == '__main__': [cmesh(k) for k in ('cyl', 'tear')] if sys.argv[1] == 'mesh' else [crun(n) for n in sys.argv[2:]]
