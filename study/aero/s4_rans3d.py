"""4·5단계: 반쪽 기체 3D RANS (SU2 8.5 비압축성, 벽까지 푸는 격자). python s4_rans3d.py run <격자이름> <받음각> [난류모델] [반복] [시작값폴더] [속도 km/h]
기준: 넓이 반쪽 0.204 m², 길이 0.204 m, 모멘트 기준 = 무게중심 (앞끝에서 279.8 mm). 멈춘 프롭 없음, 대칭면 = y 0."""
from su2run import *; from scipy.spatial import cKDTree
W3 = WORK/'r3d'; W3.mkdir(exist_ok=True); PARTS = ['body', 'boom', 'legs', 'motor', 'tail', 'wing']
def cfg3(mesh, a, turb='SA', it=1500, V=69/3.6, parts=PARTS, start=False):
    q = np.radians(a); m = '( '+', '.join(parts)+' )'
    d = dict(SOLVER='INC_RANS', KIND_TURB_MODEL='SA' if turb == 'SA' else 'SST', RESTART_SOL='YES' if start else 'NO', INC_DENSITY_MODEL='CONSTANT', INC_DENSITY_INIT=RHO, INC_VELOCITY_INIT=f'( {V*np.cos(q):.6f}, 0, {V*np.sin(q):.6f} )', INC_NONDIM='DIMENSIONAL', VISCOSITY_MODEL='CONSTANT_VISCOSITY', MU_CONSTANT=RHO*NU, FREESTREAM_TURBULENCEINTENSITY=.002, FREESTREAM_TURB2LAMVISCRATIO=5.,
        REF_ORIGIN_MOMENT_X=.21605, REF_ORIGIN_MOMENT_Y=0, REF_ORIGIN_MOMENT_Z=.0574, REF_LENGTH=.204, REF_AREA=.204, MARKER_HEATFLUX='( '+', '.join(f'{p}, 0.0' for p in parts)+' )', MARKER_FAR='( far )', MARKER_SYM='( sym )', MARKER_PLOTTING=m, MARKER_MONITORING=m, NUM_METHOD_GRAD='GREEN_GAUSS', CFL_NUMBER=1, CFL_ADAPT='YES', CFL_ADAPT_PARAM='( 0.5, 1.05, 1, 25 )', LINEAR_SOLVER='FGMRES', LINEAR_SOLVER_PREC='ILU', LINEAR_SOLVER_ERROR='1E-2', LINEAR_SOLVER_ITER=6, CONV_NUM_METHOD_FLOW='FDS', MUSCL_FLOW='YES', SLOPE_LIMITER_FLOW='VENKATAKRISHNAN', VENKAT_LIMITER_COEFF=2., TIME_DISCRE_FLOW='EULER_IMPLICIT', CONV_NUM_METHOD_TURB='SCALAR_UPWIND', MUSCL_TURB='NO', TIME_DISCRE_TURB='EULER_IMPLICIT', CFL_REDUCTION_TURB=.5, ITER=it, CONV_FIELD='( DRAG, LIFT )', CONV_RESIDUAL_MINVAL=-12, CONV_CAUCHY_ELEMS=150, CONV_CAUCHY_EPS='1E-5', CONV_STARTITER=300, MESH_FILENAME=f'../../{mesh}.su2', MESH_FORMAT='SU2', TABULAR_FORMAT='CSV', CONV_FILENAME='history', HISTORY_OUTPUT='( ITER, RMS_RES, AERO_COEFF, AERO_COEFF_SURF )', SCREEN_OUTPUT='( INNER_ITER, WALL_TIME, RMS_PRESSURE, LIFT, DRAG, AVG_CFL )', OUTPUT_FILES='( RESTART, SURFACE_PARAVIEW )', OUTPUT_WRT_FREQ=500, SCREEN_WRT_FREQ_INNER=10)
    if start: d.update(SOLUTION_FILENAME='start', READ_BINARY_RESTART='YES')
    if turb != 'SA': d['SST_OPTIONS'] = 'V2003m'
    return d
def read_restart(f):      # SU2 이진: int32 x5 (매직 535532, 변수 수, 점 수, ..), 이름 33 글자씩, 배열 double
    b = open(f, 'rb').read(); h = np.frombuffer(b, np.int32, 5); nv, n = int(h[1]), int(h[2]); nm = [b[20+33*i:20+33*(i+1)].split(b'\0')[0].decode() for i in range(nv)]; return h, nm, b[20:20+33*nv], np.frombuffer(b, np.float64, nv*n, 20+33*nv).reshape(n, nv), b[20+33*nv+8*nv*n:]
def mesh_points(name):
    with open(WORK/f'{name}.su2') as f:
        for l in f:
            if l.startswith('NPOIN'): n = int(l.split('=')[1].split()[0]); return np.array([[float(v) for v in next(f).split()[:3]] for _ in range(n)])
def interp_start(src, mesh, out):      # 다른 격자의 답을 시작값으로 (가까운 점 4개 거리 가중)
    h, nm, raw, A, tail = read_restart(src); X = mesh_points(mesh); T_ = cKDTree(A[:, :3]); D, i = T_.query(X, k=4, workers=2); w = 1/np.maximum(D, 1e-9)**2; w /= w.sum(1)[:, None]; B = np.einsum('ij,ijk->ik', w, A[i]); B[:, :3] = X; h = h.copy(); h[2] = len(X); open(out, 'wb').write(h.tobytes()+raw+B.tobytes()+tail)
def do(mesh, a, turb='SA', it=1500, src=None, kmh=69., tag=''):
    n = f'{mesh}_{turb}_a{a:g}'+(f'_v{kmh:g}' if kmh != 69 else '')+tag; f = W3/n; f.mkdir(exist_ok=True)
    if (f/'done.json').exists(): return
    J = json.loads((WORK/f'{mesh}.json').read_text(encoding='utf8')) if (WORK/f'{mesh}.json').exists() else {}
    if src: interp_start(W3/src/'restart.dat', mesh, f/'start.dat')
    r = run(f, cfg3(mesh, a, turb, it, kmh/3.6, J.get('부품', PARTS), bool(src)), max(2, J.get('마디', 5e5)*7e-6)); s = tail_stat(f, [k for k in hist(f) if k[:2] in ('CL', 'CD', 'CM')], .1); (f/'done.json').write_text(json.dumps(dict(r, 격자=mesh, 받음각=a, 모델=turb, kmh=kmh, 반복=len(hist(f)['CD']), 만든시각=str(datetime.datetime.now()), **s))); print(n, r, {k: (round(s[k]['mean'], 5), round(s[k]['amp'], 6)) for k in ('CL', 'CD', 'CMy')}, flush=True)
if __name__ == '__main__':
    q = sys.argv[2:]; do(q[0], float(q[1]), q[2] if len(q) > 2 else 'SA', int(q[3]) if len(q) > 3 else 1500, q[4] if len(q) > 4 and q[4] != '-' else None, float(q[5]) if len(q) > 5 else 69.)
