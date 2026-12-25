"""12-25 클램프를 볼트로 바꾸는 안: 날개 핀 (Ø10) 을 y 45.2 에서 자르고 끝에 M4 나사산, M4 볼트 + 강철 와셔 (바깥 Ø20) 가 받침 판 (PETG 3.9 mm, 턱 길·멈춤 턱 없음) 을 몸통 벽에 누름. 턱·레버·M3 축 없음.
python tools/fea_clamp_bolt.py prep / F=508,840 [glue=0] [od=20] [h=2]. 와셔 힘은 Ø10.3~od 고리에 고르게. 받침-벽 = 접착 또는 밀기만 하는 닿음. 합격선 출력물 1.5. 계산값, 실물 시험 전."""
import os, sys; ARG = sys.argv[1:]; opt = {a.split('=')[0]: a.split('=')[1] for a in ARG if '=' in a}; sys.argv = sys.argv[:1]
import fea_core as C, fea_grid as Q, fea_surf as FS, numpy as np, scipy.sparse as sp, pickle, json
if 'prep' in ARG:
    import make_v3 as M; from fea_geom import arr
    K = pickle.load(open(C.WORK/'clamp.pkl', 'rb')); CP = M.CP; X, Z = CP['x'], CP['z']; lo = float(opt.get('lo', 36)); pl = M.prism_y([(X-13, Z-lo), (X+13, Z-lo)]+[(X+u, z-.1) for u, z in CP['roof']], CP['g1'], 49.4)-M.cyl((X, 30, Z), (X, 60, Z), CP['d']+M.PIN_FIT); pl = __import__('clamp_bolt_parts').part() if 'nose' in ARG else pl; pickle.dump(dict(받침=arr(pl), 벽=K['벽'], CP=CP), open(C.WORK/f"bolt{opt.get('v', '')}.pkl", 'wb')); sys.exit()
K = pickle.load(open(C.WORK/f"bolt{opt.get('v', '')}.pkl", 'rb')); CP = K['CP']; X, Z = CP['x'], CP['z']; FL = .95; od = float(opt.get('od', 20)); h = float(opt.get('h', 2)); full = lambda p: np.ones(len(p), bool)
g = Q.Grid(*K['받침'], h=h, n=int(h*2), E=2000*FL, solid=full, org=(X, 45.5, Z), name='받침'); w = Q.Grid(*K['벽'], h=3, n=6, walls=3, E=C.E_PLA, solid=full, org=(0, 0, 0), name='벽'); Q.refill(w, np.load(C.WORK/'fill_wall.npz'), 'wall'); g.tw = np.full(len(g.P), 99.); w.tw = np.full(len(w.P), 1.5); G = [g, w]; O = [0, 3*g.nn]; ND = 3*(g.nn+w.nn); print('자유도', ND)
def rows(k, p, d): q = G[k]; i, s = q.locate(p); N = Q.shp(s)[0]; c = (q.con[i][:, :, None]*3+np.arange(3)+O[k]).reshape(len(p), 60); return sp.csr_matrix(((N[:, :, None]*d[:, None]).reshape(-1), (np.repeat(np.arange(len(p)), 60), c.ravel())), shape=(len(p), ND))
E3 = np.eye(3); up = lambda A: sp.triu(A, format='csr'); B = sp.block_diag([q.solve_setup(raw=True) for q in G], format='csr'); P = w.P; m = (P[:, 0] < 236.05) | (P[:, 0] > 295.95) | (P[:, 2] < 30.05) | (P[:, 1] < 38.05)
def spring(k, m, kk, ax): R = rows(k, G[k].P[m], np.tile(E3[ax], (m.sum(), 1))); return up(R.T@sp.diags(kk*G[k].W[m])@R)
for a in range(3): B = B+spring(1, m, 3000., a)+spring(0, np.ones(len(g.P), bool), 1e-3, a)
s = (g.N[:, 1] > .95) & (g.P[:, 1] > 49.3); dd, j = C.cKDTree(w.P).query(g.P[s]); o = dd < .35; pa, pb, wa = g.P[s][o], w.P[j[o]], g.W[s][o]; J = [rows(0, pa, np.tile(e, (len(pa), 1)))-rows(1, pb, np.tile(e, (len(pa), 1))) for e in E3]; print('받침-벽 점', len(pa), '넓이', wa.sum().round()); glue = opt.get('glue') != '0'
if glue: B = B+up(sum(R.T@sp.diags(3e4*wa)@R for R in J))
r_ = np.hypot(g.P[:, 0]-X, g.P[:, 2]-Z); y_ = float(opt.get('seat', 45.5)); wm = (g.N[:, 1] < -.95) & (np.abs(g.P[:, 1]-y_) < .06) & (r_ < od/2); print('와셔 자리', round(float(g.W[wm].sum()), 1), 'mm2'); q = lambda x: B@x+B.T@x-B.diagonal()*x; RES = {}
for F in [float(a) for a in opt.get('F', '508,840').split(',')]:
    f = np.zeros(ND); f[:3*g.nn] = g.fpoint(g.P[wm], np.outer(g.W[wm]/g.W[wm].sum(), [0, F, 0])).ravel(); x = np.zeros(ND); kw = 2e4*wa; a = np.zeros(len(pa), bool) if glue else np.ones(len(pa), bool)
    for it in range(40):      # 닿은 점을 정하고 다시 풂, 바뀌는 점이 없으면 끝
        S = C.Solver((B+up(J[1][a].T@sp.diags(kw[a])@J[1][a])).tocsr() if a.any() else B); x = S(f[:, None])[:, 0]; S.free(); 
        if glue: break
        n = J[1]@x > 0; print('  되풀이', it, int((n != a).sum()), flush=True)
        if (n != a).sum() == 0: break
        a = n
    else: raise SystemExit('덜 풀림: 결과로 안 씀')
    U = [x[:3*g.nn].reshape(-1, 3), x[3*g.nn:].reshape(-1, 3)]; r = {}; near = lambda y: np.hypot(y[:, 0]-X, y[:, 2]-Z) < od/2
    r['받침 겉면'] = FS.hot(g, U[0]/FL, (0, 1, 0), lambda p: near(p) & (p[:, 1] < 46.5), si=40., sl=30.); ex = lambda p: (p[:, 0] < 240) | (p[:, 0] > 292) | (p[:, 2] < 34) | (p[:, 1] < 41); r['벽 겉면'] = FS.hot(w, U[1], (1, 0, 0), ex); r['벽 못 읽은 곳'] = FS.read_check(w, ex); r['와셔 눌림 MPa'] = round(F/(np.pi/4*(od**2-10.3**2)), 2); r['받침이 와셔 자리에서 간 거리 mm'] = round(float((rows(0, g.P[wm], np.tile(E3[1], (wm.sum(), 1)))@x).mean()), 3)
    if glue:      # 접착: 반지름 1 mm 평균, 당김만 (누르는 쪽은 뺌)
        T = np.stack([3e4*(R@x) for R in J], 1); ix = C.cKDTree(pa).query_ball_point(pa, 1.); t = np.array([(T[i]*wa[i, None]).sum(0)/wa[i].sum() for i in ix]); e = np.hypot(np.maximum(t[:, 1], 0), np.hypot(t[:, 0], t[:, 2])); i = int(e.argmax()); r['접착'] = dict(MPa=round(float(e[i]), 2), 안전율=round(5/float(e[i]), 2), 자리=pa[i].round(1).tolist(), 떼는힘=round(float(t[:, 1].max()), 2), 넓이=round(float(wa.sum())), 셋넘는넓이=round(float(wa[e > 2.5].sum()), 1))
    RES[F] = r; print(json.dumps({f'볼트 F{F:.0f} glue{int(glue)}': C.clean(r)}, ensure_ascii=False), flush=True)
(C.WORK/f"clamp_bolt_{opt.get('n', 'a')}.json").write_text(json.dumps(C.clean(RES), ensure_ascii=False, indent=1), encoding='utf8')
