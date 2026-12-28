"""C6b 풀이. 굳힌 c6_gusset.py 를 고치지 않고 읽어서, (1) 풀 줄마다 진짜 두께 (판 gp, 덧관 gs, 꼬리관 gt), (2) 판 끝 모양, (3) 다른 STEP 과 치수 (params_c6b.json) 만 바꿔 돌림 -> out/c6b_*.json
python c6b_fe.py h [gp= gs= gt=] [stiff] [part=C6b_R] [land] [이름=값 ...]     land = 착지만, 살펴보기용. stiff = 풀이 안 늘어난다고 봄. 이름=값 은 params_c6b.json 의 gusset 값을 덮음"""
import sys, json, pathlib
A = sys.argv[1:]; kv = dict(a.split('=') for a in A if '=' in a); fl = {a for a in A[1:] if '=' not in a}; B = json.load(open('params_c6b.json', encoding='utf8'))['pod']; part = kv.pop('part', 'C6b_R'); G3 = [0, 0, 0] if 'stiff' in fl else [float(kv.pop(k, B['glue'][k])) for k in ('gp', 'gs', 'gt')]
kv_dead = kv.pop('dead', None); GONE = kv.pop('gone', None); SCK = float(kv.pop('kill', 0)); nm = kv.pop('nm', '_'.join(a.replace('=', '') for a in A)); ov = {k: json.loads(v) for k, v in kv.items()}; f = f'out/c6b_{nm}.json'; EX = []
src = pathlib.Path('c6_gusset.py').read_text(encoding='utf8')
def rep(a, b, n=1):
    global src; assert src.count(a) == n, (a, src.count(a)); src = src.replace(a, b)
rep("P_ = C['pod']; tag", "P_ = C['pod']; UPD(P_); tag"); rep("m2 = load('C6_R')", f"m2 = load('{part}')")
rep('    return out\n', '    patch(globals(), s, nm, tau if isP.any() else None, out)\n    return out\n')
rep("import make_pod as MP;", "import make_pod as MP; MP.P.update(P_);")
rep("((px*(-1 if fr else 1) > xi) & (px*(-1 if fr else 1) < xi+1.05) &", "((abs(X-XC(fr)) < .5) &")      # 진짜 판은 비행기 x 에 나란한 평면. c6_gusset.py 는 1.0 도 기운 계단이라 판과 홈이 어긋났음
rep("PL.ravel()[k[f_ < -.2]] = True; I0 |= PL", "k = k[f_ < -.2]; PL.ravel()[k] = True; q_1 = np.zeros_like(PL); q_1.ravel()[k] = True; I0 |= q_1; I0[1:] |= q_1[:-1]; I0[:-1] |= q_1[1:]")      # 판 양옆 칸은 홈 속 풀 + 살 (전에는 안쪽 면이 빈칸으로 끊겨 있었음)
rep("(X < 903.8)", "(X < XC(True)+P_['gusset']['slot']/2)", 2); rep("(abs(px) < 6.2)", "(abs(px) < P_['gusset'].get('rodx', 6)+.2)")
rep("(w < 47.2)).ravel()", "(w < 47.2) & TIP(v, w)).ravel()")      # 판 끝을 깎는 모양
rep("em[nb_] /= 1+gl/hx*(em[nb_]*2.7-1); em[nr_] /= 1+gl/h*np.maximum(em[nr_]*2.7-1, 0)", "SOFT(globals())")
rep("gl = q_('gl', 0)      #", "gl = sum(G3)      #")
if 'land' in fl: rep("for g, cp in ((.15, 1.), (.25, .8)):", "for g, cp in ((.15, 1.),):"); rep("for sg in (1, -1):\n            sig = {}", "for sg in (-1,):\n            sig = {}"); rep("            for bc in 'SA': sig['손'", "            for bc in '': sig['손'"); rep("(('비행 대칭', sig['비행', 'S']), ('비행 반대칭 (러더)', sig['비행', 'A']), ('비행 한쪽만', (sig['비행', 'S']+sig['비행', 'A'])/2), ('착지 3.6 대칭', sig['착지', 'S']), ('손 50 N 한쪽', (sig['손', 'S']+sig['손', 'A'])/2), ('손 50 N 두 쪽', sig['손', 'S']))", "(('착지 3.6 대칭', sig['착지', 'S']),)"); rep("CS = {k: Case(k) for k in 'SA'}", "CS = {k: Case(k) for k in 'S'}")
if 'rud' in fl: rep("for g, cp in ((.15, 1.), (.25, .8)):", "for g, cp in ((.15, 1.),):"); rep("for bc in 'SA': sig['손', bc], p1 = CS[bc].solve(50., 167., sg, g, cp); sig", "for bc in 'A': p1 = 0; sig"); rep("            sig['착지', 'S'], _ = CS['S'].solve(3.4e3/149, 197., sg, g, cp)\n", ''); rep("(('비행 대칭', sig['비행', 'S']), ('비행 반대칭 (러더)', sig['비행', 'A']), ('비행 한쪽만', (sig['비행', 'S']+sig['비행', 'A'])/2), ('착지 3.6 대칭', sig['착지', 'S']), ('손 50 N 한쪽', (sig['손', 'S']+sig['손', 'A'])/2), ('손 50 N 두 쪽', sig['손', 'S']))", "(('비행 반대칭 (러더)', sig['비행', 'A']),)"); rep("CS = {k: Case(k) for k in 'SA'}", "CS = {k: Case(k) for k in 'A'}")
PG = json.load(open('params.json', encoding='utf8'))['pod']['gusset']
def UPD(P): g = {} if part.startswith('C6_') else dict(B['gusset']); g.update({k: v for k, v in ov.items()}); P['gusset'].update(g); [P.__setitem__(k, v) for k, v in B.items() if k not in ('gusset', 'glue')]
XC = lambda fr: 909.792+(-1 if fr else 1)*(lambda g: g['x0']+g['slot']/2)(dict(PG, **ov) if part.startswith('C6_') else dict(B['gusset'], **ov))
def TIP(v, w):      # 판 끝 톱니 (scallop: 깊이 d, 폭 p) — 판 면 안에서만 자름, 0 이면 없음
    import numpy as np; g = {**PG, **B['gusset'], **ov}; s = g.get('scallop')
    return w > -1e9 if not s else w < g['w1']-s[0]*np.abs(np.sin(np.pi*(v-s[2])/s[1]))
def NS(g):      # 덧관 둘레 풀 칸 = 덧관 칸과 면으로 닿는 살 칸 모두 (r 로만 고르면 군데군데 빠짐)
    import numpy as np; Q = np.pad(g['SL'], 1); n = Q[:-2, 1:-1, 1:-1] | Q[2:, 1:-1, 1:-1] | Q[1:-1, :-2, 1:-1] | Q[1:-1, 2:, 1:-1] | Q[1:-1, 1:-1, :-2] | Q[1:-1, 1:-1, 2:]; I, J, K = g['I'], g['J_'], g['K_']
    return n[I, J, K] & ~g['isP'] & ~g['isS'] & (g['r'][I, J, K] > 5.9) & (g['w'][I, J, K] > 5.5) & (g['w'][I, J, K] < 48.3)
def SOFT(g):      # 풀 줄 하나마다 진짜 두께만큼: 칸 = 살 + 풀 (E 1000) 이 이어진 용수철
    import numpy as np; em, PL, I, J_, K_, GL, isP, isS, ax, h, hx = (g[k] for k in ('em', 'PL', 'I', 'J_', 'K_', 'GL', 'isP', 'isS', 'ax', 'h', 'hx')); gp, gs, gt = G3; P0 = np.pad(PL, 1); nb = (P0[:-2, 1:-1, 1:-1] | P0[2:, 1:-1, 1:-1])[I, J_, K_] & ~isP; rt = np.hypot(ax[1][J_], ax[2][K_]-np.array([g['G'].tube_z(q) for q in ax[0]])[I]); ns = NS(g); nt = (rt < 15.2+h) & (ax[0][I] < g['P_']['x_tube_end']+hx) & ~isP & ~isS & ~ns
    em[nb] /= 1+gp/hx*np.maximum(em[nb]*2.7-1, 0); em[ns] /= 1+gs/h*np.maximum(em[ns]*2.7-1, 0); em[nt] /= 1+gt/h*np.maximum(em[nt]*2.7-1, 0); dead = kv_dead and np.load(kv_dead); g['DEAD'] = np.zeros(len(em), bool)
    if kv_dead: key = lambda a: np.floor(a*20+1e-3).astype(np.int64)@np.array([1, 10**5, 10**10]); g['DEAD'] = np.isin(key(np.c_[ax[0][I], ax[1][J_], ax[2][K_]]), key(dead)); em[g['DEAD']] *= 1e-4      # 떨어진 풀 칸: 아무 힘도 못 넘김 (누름도 0 = 불리하게)
    if GONE:      # 판 풀 없음: all 두 판 다, front 앞 판, outer 바깥 절반 (w > 24), inner 안쪽 절반
        w_ = g['w'][I, J_, K_]; q = nb & {'all': w_ > -99, 'front': ax[0][I] < 909.8, 'outer': w_ > 24, 'inner': w_ <= 24}[GONE]; g['DEAD'] |= q; em[q] *= 1e-4; print('없앤 판 풀', GONE, int(q.sum()), '/', int(nb.sum()))
    print('풀 칸 (판, 덧관, 꼬리관)', int(nb.sum()), int(ns.sum()), int(nt.sum()), G3, flush=True)
def patch(g, s, nm_, tau, out):
    import numpy as np; CX, T3, isP, h, hx = (g[k] for k in ('CX', 'T3', 'isP', 'h', 'hx'))
    if 'nr_' not in g or len(g['nr_']) != len(isP) or 'NR' not in g: L = T3.query_ball_point(CX, hx*1.05); g['NR'] = np.array([isP[q].any() for q in L]) & ~isP
    nr = g['NR']; o = {'1칸': round(2.5/float(tau.max()), 2)}
    for A_ in (5.6, 25., 88.):
        r = (A_/np.pi)**.5; b = (0, 0)
        for j in np.argsort(-tau)[:4000]:
            q = [k for k in T3.query_ball_point(CX[j], r) if nr[k] and abs(CX[k][0]-CX[j][0]) < .3]
            if len(q) >= .4*A_/h/h: b = max(b, (float(np.average(tau[q])), int(j)))
        o[f'{A_:g}'] = round(2.5/b[0], 2); o[f'{A_:g}_at'] = CX[b[1]].round(1).tolist()
        q = [k for k in T3.query_ball_point(CX[b[1]], r) if nr[k] and abs(CX[k][0]-CX[b[1]][0]) < .3]; o[f'{A_:g}_xx_xy_xz'] = [round(float(np.mean(np.abs(s[q, c]))), 2) for c in (0, 3, 5)]
    if 'land' in fl:      # 풀 지도: 면마다 4 mm 칸 평균
        TM = g['TM_']; W = (CX-TM[:, 3])@TM[:, :3]
        for x in sorted({round(float(q), 1) for q in CX[nr][:, 0]}):
            k = nr & (abs(CX[:, 0]-x) < .11)
            if k.sum() < 200: continue
            print('면 x', x, '(가로 w 2~48, 세로 v: 위가 위쪽)'); v0 = range(-14, 12, 3)
            for v_ in v0: print(f'{v_:4d}', ' '.join('    .' if not (q := k & (abs(W[:, 1]-v_-1.5) < 1.5) & (abs(W[:, 2]-w_-2) < 2)).sum() > 8 else f'{tau[q].mean():5.2f}' for w_ in range(0, 48, 4)))
    I, J, K = g['I'], g['J_'], g['K_']; k = np.nonzero(NS(g))[0]; TM = g['TM_']; n = (g['px'][I, J, K][k]/g['r'][I, J, K][k])[:, None]*TM[:, 0]+(g['v'][I, J, K][k]/g['r'][I, J, K][k])[:, None]*TM[:, 1]; S_ = s[k]; t = np.stack([S_[:, 0]*n[:, 0]+S_[:, 3]*n[:, 1]+S_[:, 5]*n[:, 2], S_[:, 3]*n[:, 0]+S_[:, 1]*n[:, 1]+S_[:, 4]*n[:, 2], S_[:, 5]*n[:, 0]+S_[:, 4]*n[:, 1]+S_[:, 2]*n[:, 2]], 1); sn = (t*n).sum(1); ts = np.hypot(np.linalg.norm(t-sn[:, None]*n, axis=1), np.maximum(sn, 0)); T_ = __import__('scipy.spatial', fromlist=['cKDTree']).cKDTree(CX[k]); Wk = (CX[k]-TM[:, 3])@TM[:, :3]; o['덧관1칸'] = round(2.5/float(ts.max()), 2)      # 덧관 풀: 반지름 면의 전단 + 당김
    for A_ in (5.6, 25., 88.):
        b = max((float(ts[q].mean()), int(j)) for j in np.argsort(-ts)[:1500] for q in [T_.query_ball_point(CX[k][j], (A_/np.pi)**.5)]); o[f'덧관{A_:g}'] = round(2.5/b[0], 2); o[f'덧관{A_:g}_at'] = Wk[b[1]].round(1).tolist()
    if SCK < 0: g.setdefault('KILL', []).append(np.r_[CX[nr], CX[k][(sn > 0) & ~g['DEAD'][k]], CX[g['DEAD']]])      # kill=-1: 판 풀 모두, 덧관 풀은 당기는 쪽 모두
    elif SCK: g.setdefault('KILL', []).append(np.r_[CX[nr][tau[nr] > SCK], CX[k][ts > SCK], CX[g['DEAD']]])
    out['patch'] = o; EX.append(dict(case=nm_, **o))
sys.argv = ['c6_gusset.py', A[0], f'out={f}']; g = {'__name__': '__main__', '__file__': str(pathlib.Path('c6_gusset.py').resolve()), 'patch': patch, 'UPD': UPD, 'TIP': TIP, 'SOFT': SOFT, 'XC': XC, 'G3': G3}
if pathlib.Path(f).exists(): pathlib.Path(f).unlink()
exec(compile(src, 'c6_gusset.py', 'exec'), g); W = {}; O = json.load(open(f, encoding='utf8')); O.update(gusset=dict(B['gusset'], **ov), glue=G3, part=part, args=A); pathlib.Path(f).write_text(json.dumps(O, ensure_ascii=False, indent=1), encoding='utf8')
for q in EX: W.setdefault(q['case'], []).append(q)
for c, Q in W.items(): print('##', nm, c, {k: min(q[k] for q in Q) for k in ('1칸', '5.6', '25', '88', '덧관1칸', '덧관5.6', '덧관25', '덧관88')}, min(Q, key=lambda q: q['25'])['25_at'], min(Q, key=lambda q: q['25'])['25_xx_xy_xz'], flush=True)

if SCK: import numpy as np; k = np.unique(np.concatenate(g['KILL']).round(3), axis=0); np.save(f'out/c6b_{nm}_dead.npy', k); print('다음에 떨어뜨릴 풀 칸', len(k), '이미', int(g['DEAD'].sum()), flush=True)
