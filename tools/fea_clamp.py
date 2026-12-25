"""12-25 날개 클램프 (22 받침·턱·레버 PETG, 핀 Ø10 알루미늄, M3 축) 가 날개를 빼는 당김 (+y) 380 / 508 / 840 N 을 버티는지. 여러 부품을 닿음 (밀기만, 마찰은 원뿔에서만) 으로 이은 격자 유한요소.
python tools/fea_clamp.py prep  (make_v3 가 있는 컴퓨터) → FEA_WORK/clamp.pkl  /  python tools/fea_clamp.py [F=380,508,840] [mu=0,0.2] [n=이름]
출력물은 PETG E 2000, 놓인 양이 도형의 95 % (G-code: 유량 0.95) → 강성 x0.95, 응력 /0.95. 층은 y 로 쌓임. 몸통 벽 = G-code 에서 담은 칸 (fill_wall.npz). 재료는 끝까지 탄성 (찌그러짐·미끄러짐 없음).
세기 (저장소 값): PETG 층 안 40 / 층 사이 30, PLA 45 / 20, 에폭시 5 MPa. 합격선: 출력물 1.5, 접착 2.0. 계산값, 실물 시험 전."""
import os, sys; ARG = sys.argv[1:]; opt = {a.split('=')[0]: a.split('=')[1] for a in ARG if '=' in a}; sys.argv = sys.argv[:1]
import fea_core as C, fea_grid as Q, fea_surf as FS, numpy as np, scipy.sparse as sp, pickle, json, time, datetime
if 'prep' in ARG:
    import make_v3 as M, v3_params; from fea_geom import arr
    import inspect; pl = float(opt.get('plate', 2.2)); M.CP['pre'] = float(opt.get('pre', M.CP['pre'])); src = inspect.getsource(M.clamp); assert 's1 = top+2.2' in src; exec(src.replace('s1 = top+2.2', f's1 = top+{pl}'), M.__dict__); p = v3_params.read(); b, j, l = M.clamp(); CP = dict(M.CP, plate=pl); X, Z = CP['x'], CP['z']+CP['lift']; A = CP['z']-CP['drop']; cy = lambda x, z, y0, y1, d: M.cyl((x, y0, z), (x, y1, z), d)
    pin = M.add(cy(X, Z, CP['y0'], CP['g0'], CP['d']), cy(X, Z, CP['g0']-.01, CP['g1']+.01, CP['gd']), cy(X, Z, CP['g1'], 62, CP['d'])); bolt = M.add(cy(X, A, 29.8, 32.8, 5.5), cy(X, A, 32.7, 48.8, 2.9), cy(X, A, 46.6, 49., 5.6))
    pickle.dump(dict(받침=arr(b), 턱=arr(j), 레버=arr(l), 핀=arr(pin), 축=arr(bolt), 벽=arr(M.fuselage(p, M.SRC)[0][1] ^ M.box(236, 296, 38, 56, 30, 92)), CP=CP), open(C.WORK/f"clamp{opt.get('v', '')}.pkl", 'wb')); sys.exit()
K = pickle.load(open(C.WORK/f"clamp{opt.get('v', '')}.pkl", 'rb')); CP = K['CP']; X, Z, A = CP['x'], CP['z']+CP['lift'], CP['z']-CP['drop']; FL = .95; hh = float(opt.get('h', 1.5)); n_ = int(round(hh/.5)); hw = float(opt.get('hw', 3)); hj = float(opt.get('hj', .6)); full = lambda p: np.ones(len(p), bool)
s1 = CP['z']-CP['drop']+CP['e']+CP['rc']-CP['pre']+CP.get('plate', 2.2)      # 턱 틈 (용수철 판 위 0.6) 아래면
SP = dict(받침=(hh, n_, 2000*FL, (X, 45.5, A)), 턱=(hj, int(round(hj/.2)), 2000*FL, (X, 45.4, s1)), 레버=(hh, n_, 2000*FL, (X, 40.95, A)), 핀=(hh, n_, 70000., (X, 41.5, Z)), 축=(.7, 3, 200e3*(2.68/2.9)**4, (X, 45.5, A)), 벽=(hw, int(hw*2), C.E_PLA, (0, 0, 0)))
NM = list(SP); G = {k: Q.Grid(*K[k], h=h, n=n, E=E, solid=full, org=o, name=k) for k, (h, n, E, o) in SP.items()}; w = G['벽']; f = np.load(C.WORK/'fill_wall.npz'); Q.refill(w, f, 'wall')
off = np.r_[0, np.cumsum([3*G[k].nn for k in NM])]; ND = off[-1]; O = dict(zip(NM, off)); print('자유도', ND)
for k in ('받침', '턱', '레버'): G[k].tw = np.full(len(G[k].P), 99.)
w.tw = np.full(len(w.P), 1.5)
def rows(k, p, d):      # 점 p 에서 방향 d 로의 변위 = 줄 x 모든 마디
    g = G[k]; i, s = g.locate(p); N = Q.shp(s)[0]; c = (g.con[i][:, :, None]*3+np.arange(3)+O[k]).reshape(len(p), 60); v = (N[:, :, None]*d[:, None]).reshape(len(p), 60); return sp.csr_matrix((v.ravel(), (np.repeat(np.arange(len(p)), 60), c.ravel())), shape=(len(p), ND))
CT = []
def pair(nm, a, b, sel, lat=.45, rng=1.2, n_=None):      # a 겉면 점에서 b 겉면까지. 틈 음수 = 미리 눌림
    g, q = G[a], G[b]; m = np.where(sel(g.P, g.N))[0]; P, N = g.P[m], g.N[m]; t = C.cKDTree(q.P); L = t.query_ball_point(P, rng, workers=2); ok, gap, pb = [], [], []
    for i, l in enumerate(L):
        l = np.array(l, int); l = l[q.N[l]@N[i] < -.85] if len(l) else l
        if not len(l): continue
        r = q.P[l]-P[i]; s = r@N[i]; e = np.linalg.norm(r-s[:, None]*N[i], axis=1); j = e.argmin()
        if e[j] < lat: ok.append(i); gap.append(s[j]); pb.append(P[i]+N[i]*s[j])
    assert len(ok) > 10, nm; add(nm, a, b, P[ok], np.array(pb), N[ok], np.array(gap), g.W[m][ok])
def add(nm, a, b, pa, pb, n, gap, w_, k=2e4, tie=False): R = rows(a, pa, n)-rows(b, pb, n); CT.append(dict(nm=nm, R=R, gap=gap, kw=k*w_, w=w_, p=pa, n=n, tie=tie)); print(f'  닿음 {nm}: 점 {len(pa)}, 넓이 {w_.sum():.1f} mm2, 틈 {gap.min():.2f}~{gap.max():.2f}')
ry = lambda P, z: np.hypot(P[:, 0]-X, P[:, 2]-z)
# 원뿔: 턱의 원뿔 면 → 핀 끝 턱 (Ø10, y < 41.5). 핀 모서리는 각진 것으로 봄 → r 5 에서 먼저 닿고, 깊이 파고들수록 넓어짐
j = G['턱']; kc = CP['cone']; cs, sn = 1/np.hypot(1, kc), kc/np.hypot(1, kc); r = ry(j.P, Z); rad = np.stack([j.P[:, 0]-X, 0*r, j.P[:, 2]-Z], 1)/np.maximum(r, 1e-6)[:, None]; nc = -sn*rad+np.array([0, -cs, 0]); m = np.where(((j.N*nc).sum(1) > .97) & (r > 3.5) & (r < 5.02) & (j.P[:, 1] < 42.6))[0]; gp = np.maximum(0, (j.P[m, 1]-CP['g0'])/cs)
CONE = dict(pa=j.P[m], pb=j.P[m]+nc[m]*gp[:, None], rad=rad[m], gap=gp, w=j.W[m])
sy = lambda y, s: lambda P, N: (N[:, 1]*s > .95) & (np.abs(P[:, 1]-y) < .06); cyl_ = lambda z, r0, y0, y1: lambda P, N: (np.abs(ry(P, z)-r0) < .15) & (np.abs(N[:, 1]) < .3) & (P[:, 1] > y0) & (P[:, 1] < y1)
pair('턱 뒤 → 받침', '턱', '받침', sy(45.4, 1)); pair('턱 옆 → 받침 기둥', '턱', '받침', lambda P, N: np.abs(N[:, 0]) > .95); pair('캠 → 턱 고리', '레버', '턱', lambda P, N: (ry(P, A+CP['e']) > 5.7) & (P[:, 1] > 41.05) & (np.abs(N[:, 1]) < .3) & (np.abs(N[:, 2]) > .8)); pair('턱 틈 닫힘', '턱', '턱', lambda P, N: (np.abs(P[:, 2]-s1) < .02) & (N[:, 2] > .9), rng=.8)
pair('핀 → 받침 구멍', '핀', '받침', cyl_(Z, 5, 45.6, 49.4), lat=.7); pair('핀 → 벽 구멍', '핀', '벽', cyl_(Z, 5, 49.5, 53), lat=.7); pair('핀 홈 → 턱', '핀', '턱', cyl_(Z, 3.5, 41.6, 45.3), lat=.7)
pair('축 → 레버', '축', '레버', cyl_(A, 1.45, 32.9, 45.4), lat=.6); pair('축 → 받침', '축', '받침', cyl_(A, 1.45, 45.6, 46.5), lat=.6); pair('레버 끝 → 받침', '레버', '받침', sy(45.3, 1))
def tie(nm, a, b, sel, k, d3=True):
    g, q = G[a], G[b]; m = np.where(sel(g.P, g.N))[0]; P = g.P[m]; D, i = C.cKDTree(q.P).query(P); o = D < .35; P, i, W_, N = P[o], i[o], g.W[m][o], g.N[m][o]
    for ax in range(3): add(f'{nm} {"xyz"[ax]}', a, b, P, q.P[i], np.tile(np.eye(3)[ax], (len(P), 1)), np.zeros(len(P)), W_, k, True)
    return P, W_
gP, gW = tie('접착 받침-벽', '받침', '벽', lambda P, N: (N[:, 1] > .95) & (P[:, 1] > 49.3), 3000/.1)
if opt.get('glue') == '0': CT[:] = [c for c in CT if not c['nm'].startswith('접착')]; pair('받침 → 벽 (접착 없음)', '받침', '벽', lambda P, N: (N[:, 1] > .95) & (P[:, 1] > 49.3));      # 접착이 다 떨어졌다고 볼 때
tie('너트-받침', '축', '받침', lambda P, N: (np.abs(ry(P, A)-2.8) < .1) & (P[:, 1] > 46.6), 1e4)
# 바깥 잡음
B = sp.block_diag([G[k].solve_setup(raw=True) for k in NM], format='csr'); GR = []
def ground(k, m, kk, dirs): g = G[k]; [GR.append((rows(k, g.P[m], np.tile(np.eye(3)[a], (m.sum(), 1))), kk*g.W[m])) for a in dirs]
P = w.P; ground('벽', (P[:, 0] < 236.05) | (P[:, 0] > 295.95) | (P[:, 2] < 30.05) | (P[:, 1] < 38.05), 3000., (0, 1, 2)); q_ = G['핀'].P; ground('핀', (q_[:, 1] > 57) & (ry(q_, Z) > 4.8), 200., (0, 2)); pe = (q_[:, 1] > 61.9) & (G['핀'].N[:, 1] > .9)
for k, s in (('턱', .02), ('레버', .05), ('핀', .001)): ground(k, np.ones(len(G[k].P), bool), s/10, (0, 1, 2))      # 떠 있지 않게 아주 약하게
qa = G['레버']; ground('레버', (qa.P[:, 0] > X+36), 5., (2,))      # 레버 각도 잡음 (멈춤 턱 대신)
up = lambda M_: sp.triu(M_, format='csr')
B = B+up(sum((R.T@sp.diags(k)@R for R, k in GR), sp.csr_matrix((ND, ND))))+up(sum((c['R'].T@sp.diags(c['kw'])@c['R'] for c in CT if c['tie']), sp.csr_matrix((ND, ND))))
DG = B.diagonal()
def solve(F, mu, x0=None):
    ph = np.arctan(kc)-np.arctan(mu); n = -np.sin(ph)*CONE['rad']+np.array([0, -np.cos(ph), 0]); n0 = len(CT); add('원뿔 (핀 끝 → 턱)', '턱', '핀', CONE['pa'], CONE['pb'], n, CONE['gap'], CONE['w']); L = [c for c in CT if not c['tie']]
    f = np.zeros(ND); g = G['핀']; f[O['핀']:O['핀']+3*g.nn] = g.fpoint(g.P[pe], np.outer(g.W[pe]/g.W[pe].sum(), [0, F, 0])).ravel(); 
    R = sp.vstack([c['R'] for c in L]).tocsr(); gap = np.concatenate([c['gap'] for c in L]); kw = np.concatenate([c['kw'] for c in L]); 
    q = lambda x_: B@x_+B.T@x_-DG*x_; ck = C.WORK/f'clamp_x_{F:.0f}_{mu}_{ND}{opt.get('v', '')}{'_noglue' if opt.get('glue') == '0' else ''}.npy'; x = np.load(ck) if ck.exists() else np.zeros(ND) if x0 is None else x0      # 볼록한 에너지 → 뉴턴 방향 + 한 줄 찾기로 꼭 풀림
    for it in range(80):
        pen = R@x-gap; a = pen > 0; g_ = f-q(x)-R.T@(kw*np.where(a, pen, 0)); S = C.Solver((B+up(R[a].T@sp.diags(kw[a])@R[a])).tocsr()); dx = S(g_[:, None])[:, 0]; S.free(); Rd = R@dx; g1, g2 = float((f-q(x))@dx), float(dx@q(dx)); dE = lambda t: t*g2-g1+float((kw*np.clip(pen+t*Rd, 0, None))@Rd); lo_, hi = 0., 1.
        while dE(hi) < 0 and hi < 64: hi *= 2
        if abs(dE(1.)) < 1e-6*max(1e-9, abs(dE(0.))): t = 1.
        else:
            for _ in range(50): t = (lo_+hi)/2; lo_, hi = (t, hi) if dE(t) < 0 else (lo_, t)
        x = x+t*dx; np.save(ck, x); e = float(abs(g_@dx)); 
        if it % 5 == 0 or e < 1e-3: print(f'   F {F} mu {mu} 되풀이 {it}: 남은 일 {e:.2e} N mm, 걸음 {t:.3f}, 닿은 점 {int(a.sum())}, 남은 RAM {C.psutil.virtual_memory().available/2**30:.1f}', flush=True)
        if e < 1e-3: break
    else: raise SystemExit('덜 풀림: 결과로 안 씀')
    pen = R@x-gap
    CT.pop(n0); i = np.cumsum([0]+[len(c['gap']) for c in L]); pr = kw*np.clip(pen, 0, None); return x, {c['nm']: (pr[u:v], c) for c, u, v in zip(L, i[:-1], i[1:])}, x
def section(k, S, y0, dy, c):      # y 단면의 힘·휨
    g = G[k]; p = g.pts(); m = (np.abs(p[..., 1]-y0) < dy/2); e = (g.Ee/g.E)[m][:, None]*g.d**3/dy; s = S[m]; P_ = p[m]; T = np.stack([s[:, 5], s[:, 1], s[:, 3]], 1)*e; r = P_-np.array([c[0], y0, c[1]]); return T.sum(0), np.cross(r, T).sum(0)
RES = {}
for mu in [float(a) for a in opt.get('mu', '0.2,0').split(',')]:
    st = None
    for F in [float(a) for a in opt.get('F', '0,380,508,840').split(',')]:
        x, fc, st = solve(F, mu, st); U = {k: x[O[k]:O[k]+3*G[k].nn].reshape(-1, 3) for k in NM}; r = {}; r['닿음 힘 N'] = {n: dict(합=np.round((q[:, None]*c['n']).sum(0), 1).tolist(), 크기합=round(float(q.sum()), 1), 넓이mm2=round(float(c['w'][q > 0].sum()), 1)) for n, (q, c) in fc.items()}
        bal = float((-fc['원뿔 (핀 끝 → 턱)'][0][:, None]*fc['원뿔 (핀 끝 → 턱)'][1]['n']).sum(0)[1]) if F else 0; r['힘 맞음 (원뿔 y / 당김)'] = round(bal/F, 3) if F else None; assert not F or abs(bal/F-1) < .05, bal
        q, c = fc['캠 → 턱 고리']; r['레버를 여는(+)·닫는(-) 모멘트 Nmm, 축 둘레 (y 축)'] = round(float(-((c['p'][:, 2]-A)*q*c['n'][:, 0]-(c['p'][:, 0]-X)*q*c['n'][:, 2]).sum()), 1)
        q, c = fc['원뿔 (핀 끝 → 턱)']; r['핀 당겨진 mm'] = round(float(U['핀'][:, 1].max()), 3); r['턱 z mm'] = [round(float(U['턱'][:, 2].min()), 2), round(float(U['턱'][:, 2].max()), 2)]
        for k in ('턱', '받침', '레버', '벽'):
            S = G[k].stress(U[k])/(1 if k == '벽' else FL); si, sl = (C.S_IN, C.S_LAY) if k == '벽' else (40., 30.); ex = (lambda x_: (x_[:, 0] < 240) | (x_[:, 0] > 292) | (x_[:, 2] < 34) | (x_[:, 1] < 41)) if k == '벽' else None; nl = (1, 0, 0) if k == '벽' else (0, 1, 0); RR = 2. if k == '벽' else 1.
            on = np.concatenate([c['p'][q > 0] for n, (q, c) in fc.items() if k in n]+[np.array([[1e3, 0, 0]])]); tn = C.cKDTree(on); bad = lambda x_: (tn.query(x_)[0] < 1.) | (ex(x_) if ex else False); f1 = 1 if k == '벽' else FL; sf = lambda only=None: FS.hot(G[k], U[k]/f1, nl, bad, only, si=si, sl=sl)      # 새 읽기 (fea_surf): 닿아 눌리는 점 1 mm 밖
            r[k+' 겉면'] = sf()
            if k == '턱': r['턱 겉면 고리·용수철 판'] = sf(lambda x_: x_[:, 2] < s1+1.5); r['턱 겉면 포크'] = sf(lambda x_: x_[:, 2] > s1+2)
            r[k] = {'R2': Q.hot(G[k], S, nl, ex, si=si, sl=sl)}
            if k == '턱':
                t = C.cKDTree(CONE['pa']); far = lambda x_: t.query(x_)[0] < 1.; r[k]['R1 (원뿔 1 mm 밖)'] = Q.hot(G[k], S, nl, far, R=1., si=si, sl=sl); r[k]['포크'] = Q.hot(G[k], S, nl, None, only=lambda x_: x_[:, 2] > s1+2, si=si, sl=sl); r[k]['고리·용수철 판'] = Q.hot(G[k], S, nl, None, R=1., only=lambda x_: x_[:, 2] < s1+1.5, si=si, sl=sl)
        for k, ys, c0, dw in (('핀', np.arange(41.75, 45.5, .5), (X, Z), 7.), ('핀', (47., 49., 51., 53.), (X, Z), 10.), ('축', (41.2, 43.1, 44.8, 45.45, 46.2), (X, A), 2.39)):
            S = G[k].stress(U[k]); o = []
            for y in ys: V, M_ = section(k, S, y, .5, c0); d = dw; W_ = np.pi*d**3/32; A_ = np.pi*d*d/4; sb = np.hypot(M_[0], M_[2])/W_; o.append((round(float(np.sqrt((abs(V[1])/A_+sb)**2+3*(np.hypot(V[0], V[2])/A_*4/3)**2)), 1), round(float(y), 2), np.round(V, 1).tolist(), np.round(M_/1e3, 3).tolist()))
            r[f'{k} Ø{dw}'] = dict(뜻='(합친 응력 MPa, y, 힘 N, 휨 Nm)', 최대=max(o), 단면=o)
        if opt.get('glue') != '0': T = np.stack([3000/.1*(c['R']@x) for c in CT if c['nm'].startswith('접착')], 1); ix = C.cKDTree(gP).query_ball_point(gP, 2.); t = np.array([(T[i]*gW[i, None]).sum(0)/gW[i].sum() for i in ix]); q = np.hypot(np.maximum(t[:, 1], 0), np.hypot(t[:, 0], t[:, 2])); e = int(q.argmax()); r['받침 접착'] = dict(MPa=round(float(q[e]), 2), 안전율=round(C.S_BOND/float(q[e]), 2), 자리=gP[e].round(1).tolist(), 떼는힘최대MPa=round(float(t[:, 1].max()), 2), 고른값=round(float(q.mean()), 2))
        RES[f'F {F:.0f} N, 마찰 {mu}'] = r; print(json.dumps({f'F{F:.0f} mu{mu}': C.clean(r)}, ensure_ascii=False), flush=True)
(C.WORK/f"clamp_{opt.get('n', 'a')}.json").write_text(json.dumps(C.clean(dict(뜻=__doc__, made=datetime.datetime.now().isoformat(timespec='seconds'), 칸=hh, 결과=RES)), ensure_ascii=False, indent=1), encoding='utf8')
