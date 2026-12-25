"""12-25 다리 틀의 센 자리만 1 mm 칸으로 따로 풀어 3 mm 칸 읽기가 맞는지 봄. 자른 면 = 3 mm 풀이의 변위 (fea_keep 저장), 상자 속 닿음·나사 스프링과 재료 (G-code 채움) 는 온 모델과 같은 것.
python tools/fea_leg_sub.py leg h=3 → FEA_WORK/leg_sub.json (경우 = 단위 힘마다, 값은 몸무게 1 g 일 때). BOX=이름:x0:x1:y0:y1:z0:z1,... HF=1 KEYS=0,1"""
import os, sys, json, runpy, pathlib, contextlib, io; sys.path.insert(0, str(pathlib.Path(__file__).parent))
import fea_core as C, fea_grid as Q, fea_surf as FS, numpy as np, manifold3d as m3
def cut(V, F, bx): m = m3.Manifold(m3.Mesh(np.asarray(V, np.float32), np.asarray(F, np.uint32))); assert m.status() == m3.Error.NoError, m.status(); q = (m ^ m3.Manifold.cube(list(bx[:, 1]-bx[:, 0])).translate(list(bx[:, 0]))).to_mesh(); return np.asarray(q.vert_properties)[:, :3].astype(float), np.asarray(q.tri_verts).astype(int)
I0, S0, P0, R0 = Q.Grid.__init__, Q.Grid.spring, Q.Grid.solve_setup, Q.refill; TR0, SV0 = Q.Grid.stress, Q.Grid.solve
HF = float(os.environ.get('HF', 1)); BX = [(b.split(':')[0], np.array([float(v) for v in b.split(':')[1:]]).reshape(3, 2)) for b in os.environ['BOX'].split(',')]; KEYS = [int(k) for k in os.environ['KEYS'].split(',')] if os.environ.get('KEYS') else None
def init(g, *a, **k): I0(g, *a, **k); g.kw = (a, k); g.sp = []; g.fp = []
def spring(g, p, k, dirs=None):
    if not g.extra: g.sp = []
    g.sp.append((np.asarray(p, float), np.broadcast_to(k, len(p)).astype(float), dirs)); return S0(g, p, k, dirs)
def refill(g, f, name, keep=None): g.rf = (f, name, keep); return R0(g, f, name, keep)
Q.Grid.__init__, Q.Grid.spring, Q.refill = init, spring, refill
import fea_leg_reread_core as RR      # 저장 변위 읽기 + 읽는 법
OUT = {}; FINE = {}; rst = RR.stress
def stress(g, u, cells=None):
    r = rst(g, u, cells); i = RR.st(g)[1]-1
    if KEYS is not None and i not in KEYS: return r
    nm = g.rf[1]
    for b, bx in BX:
        if not b.startswith(nm): continue
        if (nm, b) not in FINE:
            a, k = g.kw; k = dict(k, h=HF, n=int(round(HF/.5)), name=f'{b} {HF} mm'); f = Q.Grid(*cut(*a[:2], bx), **k); refill_part(f, *g.rf); on = np.zeros(len(f.P), bool)
            for ax in range(3):
                for v in bx[ax]: on |= (np.abs(f.P[:, ax]-v) < 1e-2) & (np.abs(f.N[:, ax]) > .99)
            f.tw = np.full(len(f.P), 2.5); FINE[nm, b] = (f, on); print('   확대', b, '마디', f.nn, '자른 면', round(float(f.W[on].sum())), 'mm2', flush=True)
        f, on = FINE[nm, b]; pt, kw = f.P[on], 3e4*f.W[on]; ci, s = g.locate(pt); ub = np.einsum('ma,max->mx', Q.shp(s)[0], u[g.con[ci]]); f.extra = []; S0(f, pt, kw)
        for p, k, d in g.sp:
            q = np.all((p > bx[:, 0]) & (p < bx[:, 1]), 1)
            if q.any(): S0(f, p[q], k[q], None if d is None else np.asarray(d)[q])
        with contextlib.redirect_stdout(io.StringIO()): P0(f); uf = SV0(f, f.fpoint(pt, ub*kw[:, None])[None])[0]; f.S.free()
        inn = lambda x: np.all((x > bx[:, 0]+(2.5*(bx[:, 0] > g.lo+3))) & (x < bx[:, 1]-(2.5*(bx[:, 1] < g.lo+g.D*g.h-3))), 1); nL = (0, 0, 1.) if abs(bx[1]).max() < 60 else (1., 0, 0); r = {}
        for lab, q, v in (('3 mm', g, u), (f'{HF} mm', f, uf)):
            r[lab] = {}
            for R in (1., 2.):
                for fx in (True, False): r[lab][f'R{R:.0f}{"" if fx else " 그대로"}'] = {a: (w['MPa'], w['자리']) for a, w in FS.hot(q, v, nL, None, inn, R=R, FS=FS.field(q, v, None, fx)).items()}
            print('   ', b, i, lab, r[lab], flush=True)
        OUT[f'{b} | 단위힘 {i}'] = r; (C.WORK/'leg_sub.json').write_text(json.dumps(OUT, ensure_ascii=False, indent=1), encoding='utf8')
    return r
def refill_part(f, F, name, keep):      # 상자 밖 재료가 있으니 부피 검사는 건너뜀
    try: R0(f, F, name, keep)
    except AssertionError: pass
Q.Grid.stress = stress; f = str(pathlib.Path(__file__).with_name('fea_local.py')); sys.argv[0] = f; runpy.run_path(f, run_name='__main__')
