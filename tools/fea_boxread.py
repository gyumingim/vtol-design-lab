"""저장된 확대 풀이 변위 (u_<VAR>_<자리>_<칸>.npz) 를 다시 풀지 않고 지금 fea_surf 로 다시 읽기 (12-25). 격자도 저장된 것을 그대로 씀 (다시 안 만듦).
FEA_WORK=<폴더> python tools/fea_boxread.py <VAR> [칸 1.5] [자리 이름 조각] -> results_2m/fea_boxread.json. fea_body 의 sub 와 같은 읽기: 겉면, 못 읽은 벽, 접착 겉면 (맞댄 면)"""
import sys, json, datetime, numpy as np; VAR, h, *ON = sys.argv[1:]; h = float(h); sys.argv = ['x', '3', '--var='+VAR]
import fea_body as B, fea_surf as SF, fea_grid as Q, fea_core as C
def load(nm):
    z = np.load(C.WORK/f'u_{VAR}_{nm}_{h}.npz'.replace(' ', '_').replace('·', '_'), allow_pickle=True); g = Q.Grid.__new__(Q.Grid)
    for k in ('X', 'con', 'lo', 'cov', 'skin', 'tb', 'Ee', 'cell'): setattr(g, k, z[k])
    V, F = B.cutgeo(B.SUB[nm]); g.h = h; g.n = round(g.Ee.shape[1]**(1/3)); g.d = h/g.n; g.E = C.E_PLA; g.nn = len(g.X); g.D = np.maximum(1, np.ceil((V.max(0)-g.lo)/h+1e-6)).astype(int); g.ck = np.ravel_multi_index(g.cell.T, g.D); assert (np.diff(g.ck) > 0).all(); g.cx = g.lo+(g.cell+.5)*h
    g.P, g.N, g.W = Q.surf_samples(V, F, .6); q = g.P-.3*g.N; g.tw = .5*B.walls_v(q); L = B.LAY      # 겉면 점마다 벽 두께: Grid 와 같은 식
    if L is not None: g.tw = np.where(np.abs(g.N[np.arange(len(g.P)), L[0](g.P)] if callable(L[0]) else g.N[:, L[0]]) > .9, L[1](q) if callable(L[1]) else L[1], g.tw)
    g.tw = np.where(B.solid(q), 99., g.tw); return g, z['U'], [str(x) for x in z['names']]
R = {}
for nm, box in B.SUB.items():
    if ON and not any(o in nm for o in ON) or not (C.WORK/f'u_{VAR}_{nm}_{h}.npz'.replace(' ', '_').replace('·', '_')).exists(): continue
    g, U, names = load(nm); R[nm] = {}; dm = lambda x: np.min([np.abs(x[:, a]-v) for a in range(3) for v in box[a]], 0); ex5 = lambda x: B.excl(x) | (dm(x) < 5); print(f'== {nm}: 칸 {len(g.ck)}, 칸 안 {g.n}', flush=True)
    for k, u in zip(names, U):
        u = np.asarray(u, float); r = dict(겉면=SF.hot(g, u, (1, 0, 0), ex5, FS=SF.field(g, u))); r['못 읽은 벽'] = SF.read_check(g, ex5)
        for n, J in (('이음12_접착', B.J12), ('이음23_접착', B.J23)):
            if box[0][0]+8 < J < box[0][1]-8: r[n] = B.bondsurf(g, u, J, lambda x: dm(x) > 5)
        R[nm][k] = r; print('  ', k, {a: (b['MPa'], b['안전율'], b['자리'], b['막MPa']) for a, b in r['겉면'].items()}, {n: (r[n]['안전율'], r[n]['자리']) for n in r if '접착' in n}, flush=True)
    if hasattr(g, '_pc'): R[nm]['거의 빈 칸'] = g._pc
T = {nm: {c: min((r['겉면'][c]['안전율'], k, r['겉면'][c]['자리']) for k, r in v.items() if '겉면' in r and c in r['겉면']) for c in ('층 안', '층 사이', '층 사이 (전단 11.4)')} for nm, v in R.items()}
print('\n최저'); [print('  ', nm, v, flush=True) for nm, v in T.items()]
f = C.ROOT/'results_2m/fea_boxread.json'; J = json.loads(f.read_text(encoding='utf8')) if f.exists() else {}; J[f'{VAR} {h}'] = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻=__doc__, 최저=T, 자리=R); f.write_text(json.dumps(C.clean(J), ensure_ascii=False, indent=1), encoding='utf8')
