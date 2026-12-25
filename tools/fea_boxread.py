"""저장된 확대 풀이 변위 (u_<VAR>_<자리>_<칸>.npz) 를 다시 풀지 않고 지금 fea_surf 로 다시 읽기 (12-25). 격자도 저장된 것을 그대로 씀 (다시 안 만듦).
FEA_WORK=<폴더> python tools/fea_boxread.py <VAR> [칸 1.5] [자리 이름 조각] -> results_2m/fea_boxread.json. fea_body 의 sub 와 같은 읽기: 겉면, 못 읽은 벽, 접착 겉면 (맞댄 면). 끝에 자리마다 종류별 (평벽·모서리·구멍) 최저와 문턱 견줌"""
import sys, json, datetime, numpy as np; VAR, h, *ON = sys.argv[1:]; h = float(h); sys.argv = ['x', '3', '--var='+VAR, '--맞은편']
import fea_body as B, fea_surf as SF, fea_grid as Q, fea_core as C
def load(nm):
    z = np.load(C.WORK/f'u_{VAR}_{nm}_{h}.npz'.replace(' ', '_').replace('·', '_'), allow_pickle=True); g = Q.Grid.__new__(Q.Grid)
    for k in ('X', 'con', 'lo', 'cov', 'skin', 'tb', 'Ee', 'cell'): setattr(g, k, z[k])
    V, F = B.cutgeo(B.SUB[nm]); g.h = h; g.n = round(g.Ee.shape[1]**(1/3)); g.d = h/g.n; g.E = C.E_PLA; g.nn = len(g.X); g.D = np.maximum(1, np.ceil((V.max(0)-g.lo)/h+1e-6)).astype(int); g.ck = np.ravel_multi_index(g.cell.T, g.D); assert (np.diff(g.ck) > 0).all(); g.cx = g.lo+(g.cell+.5)*h
    g.P, g.N, g.W = Q.surf_samples(V, F, .6); q = g.P-.3*g.N; g.tw = .5*B.walls_v(q); L = B.LAY      # 겉면 점마다 벽 두께: Grid 와 같은 식
    if L is not None: g.tw = np.where(np.abs(g.N[np.arange(len(g.P)), L[0](g.P)] if callable(L[0]) else g.N[:, L[0]]) > .9, L[1](q) if callable(L[1]) else L[1], g.tw)
    g.tw = np.where(B.solid(q), 99., g.tw); return g, z['U'], [str(x) for x in z['names']]
LIM = {'평벽': 1.5, '모서리': 1.7, '구멍': 1.8}; CR = ('층 안', '층 사이', '층 사이 (전단 11.4)')      # 12-25 독립 점검의 문턱 (읽기 오차 몫 포함, 정적 경우만)
def kinds(g):      # 겉면 점마다 0 평벽 / 1 모서리·뿌리·얇은 살 (둘레 2 mm 안에 딴 쪽을 보는 면, 또는 살 0.8 밑) / 2 구멍 둘레 (오목하고 반지름 3.4 밑인 면과 거기서 2 mm 안. 작은 오목 모깎기도 여기 = 나쁜 쪽) / -1 살 0.6 밑 (판정 안 함)
    P, N = g.P, g.N; tr = C.cKDTree(P); K = np.zeros(len(P), int); hol = np.zeros(len(P), bool)
    for a in range(0, len(P), 10000):
        s = slice(a, a+10000); d, i = tr.query(P[s], k=160, distance_upper_bound=2., workers=2); ok = np.isfinite(d); i = np.where(ok, i, 0); dt = np.einsum('mkx,mx->mk', N[i], N[s]); K[s] = (ok & (dt < .9) & (dt > -.9)).any(1)
        h_ = np.where((ok & (dt < .97) & (dt > .3)).any(1))[0]; i, ok, dt = i[h_], ok[h_], dt[h_]      # 휜 면만 원에 맞춤
        if not len(h_): continue
        q = (ok & (dt > .3))[..., None]; n = np.maximum(q.sum(1, keepdims=True), 1); p, m = P[i], N[i]; dP = (p-(p*q).sum(1, keepdims=True)/n)*q; dN = (m-(m*q).sum(1, keepdims=True)/n)*q; v = (dN**2).sum((1, 2)); r = -(dP*dN).sum((1, 2))/np.maximum(v, 1e-9)
        ax = np.linalg.eigh(np.einsum('mkx,mky->mxy', dN, dN))[1][:, :, 0]; f = dP+r[:, None, None]*dN; e = np.linalg.norm(f-np.einsum('mkx,mx->mk', f, ax)[..., None]*ax[:, None], axis=-1).max(1); hol[a+h_] = (v/n[:, 0, 0] > .02) & (r > .8) & (r < 3.4) & (e < .25)
    if hol.any(): K[np.isfinite(C.cKDTree(P[hol]).query(P, distance_upper_bound=2.)[0])] = 2
    T = np.minimum(SF.thick(g), SF.solidto(g)); K[(T < .8) & (K == 0)] = 1; K[T < .6] = -1; return K
R = {}; TB = []
for nm, box in B.SUB.items():
    if ON and not any(o in nm for o in ON) or not (C.WORK/f'u_{VAR}_{nm}_{h}.npz'.replace(' ', '_').replace('·', '_')).exists(): continue
    g, U, names = load(nm); R[nm] = {}; dm = lambda x: np.min([np.abs(x[:, a]-v) for a in range(3) for v in box[a]], 0); ex5 = lambda x: B.excl(x) | (dm(x) < B.EDGE.get(nm, 5)); kd = kinds(g); print(f'== {nm}: 칸 {len(g.ck)}, 칸 안 {g.n}, 겉면 몫 (살 0.6 밑, 평벽, 모서리, 구멍)', [round(float(g.W[kd == j].sum()/g.W.sum()), 3) for j in (-1, 0, 1, 2)], flush=True); key = C.cKDTree(g.P)
    for k, u in zip(names, U):
        u = np.asarray(u, float); FS = SF.field(g, u); r = dict(겉면=SF.hot(g, u, (1, 0, 0), ex5, FS=FS)); r['종류별'] = {w: SF.hot(g, u, (1, 0, 0), ex5, only=lambda x, j=j: kd[key.query(x, workers=2)[1]] == j, FS=FS) for j, w in ((0, '평벽'), (1, '모서리'), (2, '구멍'), (-1, '얇음'))}; r['못 읽은 벽'] = SF.read_check(g, ex5)
        for n, J in (('이음12_접착', B.J12), ('이음23_접착', B.J23)):
            if box[0][0]+8 < J < box[0][1]-8: r[n] = B.bondsurf(g, u, J, lambda x: dm(x) > 5)
        R[nm][k] = r; print('  ', k, {a: (b['MPa'], b['안전율'], b['자리'], b['막MPa']) for a, b in r['겉면'].items()}, {n: (r[n]['안전율'], r[n]['자리']) for n in r if '접착' in n}, flush=True)
    if hasattr(g, '_pc'): R[nm]['거의 빈 칸'] = g._pc
T = {nm: {c: min((r['겉면'][c]['안전율'], k, r['겉면'][c]['자리']) for k, r in v.items() if '겉면' in r and c in r['겉면']) for c in ('층 안', '층 사이', '층 사이 (전단 11.4)')} for nm, v in R.items()}
for nm, v in R.items():
    for w in (*LIM, '얇음'):
        q = {c: min(((r['종류별'][w][c]['안전율'], r['종류별'][w][c]['자리'], k) for k, r in v.items() if r.get('종류별', {}).get(w, {}).get(c)), default=None) for c in CR}
        if all(q.values()): m = min(q.values()); TB.append([nm, w, h, *[q[c][0] for c in CR], LIM.get(w), '판정 안 함' if w not in LIM else '넘음' if m[0] >= LIM[w] else '모자람', m[1], m[2]])
print('\n표 | 자리 | 종류 | 칸 | 층 안 | 층 사이 | 전단 포함 | 문턱 | 판정 | 가장 낮은 점 | 경우'); [print('표 |', ' | '.join(map(str, t)), flush=True) for t in TB]
print('\n최저'); [print('  ', nm, v, flush=True) for nm, v in T.items()]
f = C.ROOT/'results_2m/fea_boxread.json'; J = json.loads(f.read_text(encoding='utf8')) if f.exists() else {}; J[f'{VAR} {h}'] = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻=__doc__, 최저=T, 표=TB, 자리=R); f.write_text(json.dumps(C.clean(J), ensure_ascii=False, indent=1), encoding='utf8')
