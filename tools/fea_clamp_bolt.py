"""12-25 클램프를 볼트로 바꾸는 안: 날개 핀 (Ø10) 을 y 45.2 에서 자르고 끝에 M4 나사산, M4 볼트 + 강철 와셔 (바깥 Ø20) 가 받침 판 (PETG 3.9 mm, 턱 길·멈춤 턱 없음) 을 몸통 벽에 누름. 턱·레버·M3 축 없음.
python tools/fea_clamp_bolt.py prep / F=508,840 [glue=0] [od=20] [h=2]. 와셔 힘은 Ø10.3~od 고리에 고르게. 받침-벽 = 접착 또는 밀기만 하는 닿음. 합격선 출력물 1.5. 계산값, 실물 시험 전.
side=280 [dir=x,-x,z,-z] [tilt=0]: 날개 핀이 옆으로 미는 힘 N (핀 = 딱딱한 봉 Ø10, 구멍 틈 그대로, 밀기만 하는 닿음, 힘은 몸통 겉면 자리에서, tilt=1 이면 핀이 자유롭게 기욺 = 나쁜 쪽). hw = 벽 칸."""
import os, sys; ARG = sys.argv[1:]; opt = {a.split('=')[0]: a.split('=')[1] for a in ARG if '=' in a}; sys.argv = sys.argv[:1]
import fea_core as C, fea_grid as Q, fea_surf as FS, numpy as np, scipy.sparse as sp, pickle, json
if 'prep' in ARG:
    import make_v3 as M; from fea_geom import arr
    K = pickle.load(open(C.WORK/'clamp.pkl', 'rb')); CP = M.CP; X, Z = CP['x'], CP['z']; lo = float(opt.get('lo', 36)); pl = M.prism_y([(X-13, Z-lo), (X+13, Z-lo)]+[(X+u, z-.1) for u, z in CP['roof']], CP['g1'], 49.4)-M.cyl((X, 30, Z), (X, 60, Z), CP['d']+M.PIN_FIT); pl = __import__('clamp_bolt_parts').part() if 'nose' in ARG else pl; wl = K['벽']; T = float(opt.get('thick', 0))
    if T:      # 벽을 안쪽으로 T mm 두껍게: 핀 둘레 원뿔대 (안쪽 반지름 19, 벽 쪽 19+1.5T) + 받침 자리. 겉모양 밖으로 안 나가게 벽 자신의 단면으로 자름
        import clamp_bolt_parts as CB, manifold3d as m3, trimesh; W_ = m3.Manifold(m3.Mesh(np.asarray(wl[0], np.float32), np.asarray(wl[1], np.uint32))); y0 = 49.4-T; dsk = M.man(trimesh.creation.revolve([(0, y0), (19, y0), (19+1.5*T, 49.42), (0, 49.42)], sections=96)).rotate([-90, 0, 0]).mirror([0, 0, 1]).translate([X, 0, Z]); sec = W_ ^ M.box(200, 320, 49.5, 51.5, 0, 200)
        sl = M.add(*[sec.translate([0, -float(d_), 0]) for d_ in np.arange(0, T+.01, 1.)]) ^ (dsk+M.box(251.5, 280.5, y0, 49.42, 57, 90)); sl = sl-M.cyl((X, 30, Z), (X, 60, Z), CP['d']+M.PIN_FIT); n_ = W_+sl; print('더한 벽 g', round((n_.volume()-W_.volume())*1.24e-3, 2), '조각', len(n_.decompose())); wl = arr(n_); CB.D['판y'] = (min(45.5, y0-1.9), y0); pl = CB.part()
    pickle.dump(dict(받침=arr(pl), 벽=wl, CP=CP), open(C.WORK/f"bolt{opt.get('v', '')}.pkl", 'wb')); sys.exit()
K = pickle.load(open(C.WORK/f"bolt{opt.get('v', '')}.pkl", 'rb')); CP = K['CP']; X, Z = CP['x'], CP['z']; FL = .95; od = float(opt.get('od', 20)); h = float(opt.get('h', 2)); full = lambda p: np.ones(len(p), bool)
CR = float(opt.get('crop', 0))      # 핀 구멍 둘레 ±crop mm 만 잘라 잔 칸으로 (자른 면 붙잡음): 핀이 닿는 자리의 세기만 볼 때
if CR: import manifold3d as m3; K['벽'] = (lambda q: (np.asarray(q.vert_properties)[:, :3], np.asarray(q.tri_verts)))((m3.Manifold(m3.Mesh(np.asarray(K['벽'][0], np.float32), np.asarray(K['벽'][1], np.uint32))) ^ m3.Manifold.cube([2*CR, 40, 2*CR]).translate([X-CR, 30, Z-CR])).to_mesh())
g = Q.Grid(*K['받침'], h=h, n=int(h*2), E=2000*FL, solid=full, org=(X, 45.5, Z), name='받침'); w = Q.Grid(*K['벽'], h=(hw := float(opt.get('hw', 3))), n=int(opt.get('nw', hw*2)), walls=3, E=C.E_PLA, solid=full, org=(0, 0, 0), name='벽'); fw = np.load(C.WORK/f"{opt.get('fw', 'fill_wall')}.npz"); XF = None if 'fill' not in opt else [float(v) for v in opt['fill'].split(':')] if ':' in opt['fill'] else float(opt['fill'])      # 더 채울 자리 x0:x1:y0:y1:z0:z1 (벽 그대로 100 %)
inx = lambda p, m=0.: (np.hypot(p[:, 0]-X, p[:, 2]-Z) < XF) | ((p[:, 0] > 251.5) & (p[:, 0] < 280.5) & (p[:, 2] > 57) & (p[:, 1] < 49.6) & (p[:, 1] > 45)) if isinstance(XF, float) else np.all([(p[:, i] > XF[2*i]-m) & (p[:, i] < XF[2*i+1]+m) for i in range(3)], 0)
__import__('fea_refill12').refill(w, fw, 'wall', extra=inx if XF else None); g.tw = np.full(len(g.P), 99.); w.tw = __import__('shell_tw').shell(w.P, w.N, fw['wall_solid'], fw['wall_sparse'], fw['wall_lo']) if opt.get('tw') != 'old' else np.full(len(w.P), 1.5); w.tw = np.where(inx(w.P-.3*w.N), 99., w.tw) if XF else w.tw; print('벽 껍질 두께 (G-code) 10/50/90 %', np.quantile(w.tw, [.1, .5, .9]).round(2)); G = [g, w]; O = [0, 3*g.nn]; NP = 3*(g.nn+w.nn); ND = NP+4      # 끝 4 = 핀 (x, z 옮김, y 에 따른 기울기 둘); print('자유도', ND)
def rows(k, p, d): q = G[k]; i, s = q.locate(p); N = Q.shp(s)[0]; c = (q.con[i][:, :, None]*3+np.arange(3)+O[k]).reshape(len(p), 60); return sp.csr_matrix(((N[:, :, None]*d[:, None]).reshape(-1), (np.repeat(np.arange(len(p)), 60), c.ravel())), shape=(len(p), ND))
E3 = np.eye(3); up = lambda A: sp.triu(A, format='csr'); B = sp.block_diag([q.solve_setup(raw=True) for q in G]+[sp.diags([1e-2, 1e-2]+[1e-2 if opt.get('tilt') == '1' else 1e9]*2)], format='csr'); P = w.P; m = (P[:, 0] < 236.05) | (P[:, 0] > 295.95) | (P[:, 2] < 30.05) | (P[:, 1] < 38.05)
if CR: m = (np.abs(P[:, 0]-X) > CR-.02) | (np.abs(P[:, 2]-Z) > CR-.02)
def spring(k, m, kk, ax): R = rows(k, G[k].P[m], np.tile(E3[ax], (m.sum(), 1))); return up(R.T@sp.diags(kk*G[k].W[m])@R)
for a in range(3): B = B+spring(1, m, 3000., a)+spring(0, np.ones(len(g.P), bool), 1e-3, a)
yb = float(g.P[:, 1].max()); s = (g.N[:, 1] > .95) & (g.P[:, 1] > yb-.1); dd, j = C.cKDTree(w.P).query(g.P[s]); o = dd < .35; pa, pb, wa = g.P[s][o], w.P[j[o]], g.W[s][o]; J = [rows(0, pa, np.tile(e, (len(pa), 1)))-rows(1, pb, np.tile(e, (len(pa), 1))) for e in E3]; print('받침-벽 점', len(pa), '넓이', wa.sum().round()); glue = opt.get('glue') != '0'
if glue: B = B+up(sum(R.T@sp.diags(3e4*wa)@R for R in J))
r_ = np.hypot(g.P[:, 0]-X, g.P[:, 2]-Z); y_ = float(opt.get('seat', 45.5)); wm = (g.N[:, 1] < -.95) & (np.abs(g.P[:, 1]-y_) < .06) & (r_ < od/2); print('와셔 자리', round(float(g.W[wm].sum()), 1), 'mm2'); q = lambda x: B@x+B.T@x-B.diagonal()*x; RES = {}
YR = 52.5; bore = []      # 핀 구멍 면: 핀 겉면 (반지름 5) 까지 틈을 두고 밀기만
for k_, q_ in enumerate(G): e = np.stack([q_.P[:, 0]-X, q_.P[:, 2]-Z], 1); rr = np.linalg.norm(e, axis=1); c = (rr < 5.4) & (rr > 4.9) & (q_.P[:, 1] > float(opt.get('pe', 46.2))) & (np.einsum('ij,ij->i', q_.N[:, [0, 2]], e)/rr < -.9); bore.append((k_, q_.P[c], q_.N[c], q_.W[c], rr[c]-5.))
def brow(k, p, n): y = p[:, 1]-YR; a = len(p); return rows(k, p, n)-sp.csr_matrix((np.stack([n[:, 0], n[:, 2], n[:, 0]*y, n[:, 2]*y], 1).ravel(), (np.repeat(np.arange(a), 4), np.tile(NP+np.arange(4), a))), shape=(a, ND))
JB = sp.vstack([brow(k, p, n) for k, p, n, _, _ in bore], format='csr'); WB = np.concatenate([b[3] for b in bore]); GB = np.concatenate([b[4] for b in bore]); PB = np.concatenate([b[1] for b in bore]); NB = np.concatenate([b[2] for b in bore]); IB = np.concatenate([np.full(len(b[1]), b[0]) for b in bore]); print('핀 구멍 점', [len(b[1]) for b in bore], '반지름 틈', np.unique(GB.round(2))[:6]); KB = 2e4*WB
CS = {'뒤로 끌림': (122, -177, -214), '앞으로 끌림': (116, 92, 176), '옆 끌림 왼쪽': (91, -139, -1), '옆 끌림 오른쪽': (151, 20, -40), 'V 꼬리 + 3.8 g': (99, -50, 101), '참고 뒤로 5 km/h': (118, -191, -269), '참고 앞으로 5 km/h': (111, 129, 243), '참고 순간 앞으로 (추정)': (111, 173, 326)}      # 구조 담당 2026-12-25: 핀이 몸통 벽에 주는 힘 (당김 y, x 뒤로 +, z 위로 +)
DIR = {'x': (1, 0), '-x': (-1, 0), 'z': (0, 1), '-z': (0, -1)}
CL_ = [(float(CS[c][0]), float(np.hypot(*CS[c][1:])), c) for c in (list(CS) if opt['cases'] == 'all' else [list(CS)[int(i)] for i in opt['cases'].split(',')])] if 'cases' in opt else []; DIR.update({c: tuple(np.array(CS[c][1:])/np.hypot(*CS[c][1:])) for c in CS})
for F, SD, dn in CL_ or [(float(a), float(b), d) for a in opt.get('F', '508,840').split(',') for b in opt.get('side', '0').split(',') for d in (opt.get('dir', 'x').split(',') if float(b) else ['x'])]:
    f = np.zeros(ND); f[:3*g.nn] = g.fpoint(g.P[wm], np.outer(g.W[wm]/g.W[wm].sum(), [0, F, 0])).ravel(); f[NP], f[NP+1] = SD*np.array(DIR[dn]); x = np.zeros(ND); kw = 2e4*wa; a = np.zeros(len(pa), bool) if glue else np.ones(len(pa), bool); b = (NB[:, [0, 2]]@np.array(DIR[dn]) < -.9) if SD else np.zeros(len(PB), bool); seen = None
    for it in range(60):      # 닿은 점을 정하고 다시 풂, 바뀌는 점이 없으면 끝
        A_ = B; ff = f.copy()
        if a.any(): A_ = A_+up(J[1][a].T@sp.diags(kw[a])@J[1][a])
        if b.any(): A_ = A_+up(JB[b].T@sp.diags(KB[b])@JB[b]); ff += JB[b].T@(KB[b]*GB[b])
        S = C.Solver(A_.tocsr()); x = S(ff[:, None])[:, 0]; S.free(); n = a if glue else J[1]@x > 0; m_ = (JB@x-GB > 0) if SD else b; ch = int((n != a).sum()), int((m_ != b).sum()); print('  되풀이', it, *ch, flush=True)
        if sum(ch) == 0: break
        a, b = n, m_
    else: raise SystemExit('덜 풀림: 결과로 안 씀')
    U = [x[:3*g.nn].reshape(-1, 3), x[3*g.nn:NP].reshape(-1, 3)]; r = {}; near = lambda y: np.hypot(y[:, 0]-X, y[:, 2]-Z) < od/2
    r['받침 겉면'] = FS.hot(g, U[0]/FL, (0, 1, 0), lambda p: near(p) & (p[:, 1] < float(opt.get('pe', 46.2))+.3), si=40., sl=30.); ex = (lambda p: np.hypot(p[:, 0]-X, p[:, 2]-Z) > CR-4) if CR else lambda p: (p[:, 0] < 240) | (p[:, 0] > 292) | (p[:, 2] < 34) | (p[:, 1] < 41); RX = float(opt.get('rx', 0)); r['벽 겉면'] = FS.hot(w, U[1], (1, 0, 0), (lambda p: ex(p) | (np.hypot(p[:, 0]-X, p[:, 2]-Z) < RX)))      # rx = 핀 닿는 자리 (반지름) 는 빼고 읽음: 그 자리는 pin_bearing2d.py; r['벽 못 읽은 곳'] = FS.read_check(w, ex); r['와셔 눌림 MPa'] = round(F/(np.pi/4*(od**2-10.3**2)), 2); r['받침이 와셔 자리에서 간 거리 mm'] = round(float((rows(0, g.P[wm], np.tile(E3[1], (wm.sum(), 1)))@x).mean()), 3)
    if SD:
        pr = np.where(b, 2e4*(JB@x-GB), 0); r['핀 누름'] = {('받침', '벽')[k]: dict(힘N=round(float(np.linalg.norm(((pr*WB)[IB == k, None]*NB[IB == k][:, [0, 2]]).sum(0)))), 넓이mm2=round(float(WB[b & (IB == k)].sum()), 1), 최대MPa=round(float(max([(pr*WB)[i].sum()/WB[i].sum() for i in C.cKDTree(PB[IB == k]).query_ball_point(PB[IB == k], 1.) for i in [np.where(IB == k)[0][i]]], default=0.)), 1)) for k in (0, 1)}; r['핀 옮김 mm'] = x[NP:].round(3).tolist()
        ed = lambda p: ex(p) | (np.hypot(p[:, 0]-X, p[:, 2]-Z) > 5.6); r['벽 핀 구멍 면'] = FS.hot(w, U[1], (1, 0, 0), ed)
    if glue:      # 접착: 반지름 1 mm 평균, 당김만 (누르는 쪽은 뺌)
        T = np.stack([3e4*(R@x) for R in J], 1); ix = C.cKDTree(pa).query_ball_point(pa, 1.); t = np.array([(T[i]*wa[i, None]).sum(0)/wa[i].sum() for i in ix]); e = np.hypot(np.maximum(t[:, 1], 0), np.hypot(t[:, 0], t[:, 2])); i = int(e.argmax()); r['접착'] = dict(MPa=round(float(e[i]), 2), 안전율=round(5/float(e[i]), 2), 자리=pa[i].round(1).tolist(), 떼는힘=round(float(t[:, 1].max()), 2), 넓이=round(float(wa.sum())), 셋넘는넓이=round(float(wa[e > 2.5].sum()), 1))
    RES[f'F{F:.0f} 옆 {SD:.0f} {dn}'] = r; print(json.dumps({f'볼트 F{F:.0f} 옆 {SD:.0f} {dn} 기울기 {opt.get("tilt", 0)} glue{int(glue)}': C.clean(r)}, ensure_ascii=False), flush=True)
(C.WORK/f"clamp_bolt_{opt.get('n', 'a')}.json").write_text(json.dumps(C.clean(RES), ensure_ascii=False, indent=1), encoding='utf8')
