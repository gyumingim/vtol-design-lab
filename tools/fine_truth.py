"""읽는 법의 기준값 (12-25 밤): 센 자리 하나를 0.5 mm 칸으로 따로 풀어, 3 mm / 1.5 mm 칸의 겉면 읽기와 같은 자리에서 견줌. 자른 면은 1.5 mm 확대 풀이의 변위, 상자 속 바깥 힘은 온 몸통과 같은 것.
python tools/fine_truth.py <VAR> <부모 상자 이름[,이름..]> <x0:x1:y0:y1:z0:z1[,상자..]> <칸 mm> "<경우>" [경우 ...]   (FEA_WORK 안의 u_<VAR>_*.npz 와 ck_<VAR>_*/ '무름' 을 씀) -> results_2m/fine_truth.json"""
import os, sys, json, glob, pickle, hashlib, datetime, numpy as np; VAR, NM, bx, hf, *CS = sys.argv[1:]; sys.argv = ['x', '3', '--var='+VAR]
import fea_body as B, root_contact as RC, fea_global as FG, fea_grid as Q, fea_surf as SF; from fea_body import C; hf = float(hf); BXS = [tuple((b[2*i], b[2*i+1]) for i in range(3)) for b in ([float(v) for v in q.split(':')] for q in bx.split(','))]; NMS = NM.split(','); assert len(NMS) == len(BXS); W = C.WORK
assert not (no_ := [n for n in NMS if n not in B.SUB]), f'확대 상자 이름이 FEA_BOX 에 없음 {no_} (있는 것 {list(B.SUB)})'
src_ = open(C.ROOT/'tools/fea_boxread.py', encoding='utf8').read(); K_ = dict(np=np, C=C, SF=SF); exec(src_[src_.index('LIM = {'):src_.index('R = {}; TB')], K_)      # 종류 가르기와 문턱은 fea_boxread 와 같은 것
fn = lambda nm, h: W/f'u_{VAR}_{nm}_{h}.npz'.replace(' ', '_').replace('·', '_'); B.D['names'] = FG.names(); g = B.grid(3.); B.RC = RC; PT = B.PT = RC.patches(g, B.G, B.P['CP']); z0 = np.load(fn('온몸통', 3.), allow_pickle=True); assert np.allclose(z0['X'], g.X)
AL = next((pickle.load(open(q, 'rb')) for q in glob.glob(str(W/f'ck_{VAR}_3.0_*'/(hashlib.sha256('무름'.encode()).hexdigest()[:20]+'.pkl')))), None); assert AL is not None; bm_a, bm_s = RC.beam(), RC.beam(True); REC = {}
if any('순간' in c for c in CS): import snap_land; snap_land.bodycases(B.D, FG.model()[0], B)      # 순간 하중 경우 ($FEA_WORK/snap.pkl)
def lidf(cs):      # 뚜껑 나사 힘: 온몸통 이어하기 저장에서 같은 변위를 찾음 {경우: (나사, 3)}
    TF = {}
    if B.PLT.saved(VAR): return {c: np.asarray(B.PLT.saved(VAR)[c]['tf']) for c in cs}
    for f in glob.glob(str(W/f'ck_{VAR}_3.0_*'/'*.pkl')):
        if os.path.getsize(f) < 1e6 or len(TF) == len(cs): continue
        d = pickle.load(open(f, 'rb'))
        if isinstance(d, tuple) and len(d) == 3 and d[1] is not None and np.shape(d[0]) == (g.nn, 3):
            for c in cs:
                if c not in TF and np.abs(np.asarray(d[0])-z0['U'][list(z0['names']).index(c)]).max() < 1e-5: TF[c] = np.asarray(d[1])
    assert set(TF) == set(cs), set(cs)-set(TF); return TF
def lidadd(gf, bx, t):      # 상자 속 나사 힘 (자른 면 3 mm 안은 뺌)
    f = 0
    for (sx, sy), t_ in zip(B.SCR, t):
        if bx[0][0]+3 < sx < bx[0][1]-3 and bx[1][0]+3 < sy < bx[1][1]-3 and bx[2][1] > 60: m = B.scr_patch(gf, sx, sy, False); assert m.sum() > 20; f = f+gf.fpoint(gf.P[m], t_[None]*gf.W[m][:, None]/gf.W[m].sum())
    return f
hasscr = lambda bx: any(bx[0][0]+3 < x < bx[0][1]-3 and bx[1][0]+3 < y < bx[1][1]-3 for x, y in B.SCR) and bx[2][1] > 60; TF = lidf(CS) if any(hasscr(b) for b in BXS) else None
for c in CS:
    k = c.split(' [')[0]; V = {}; bm = bm_s if '[미끄러짐]' in c else bm_a; gt = [t for t in c.replace(']', '').split(' [')[1:] if t.endswith(' g')]
    if gt:      # ' [9.3 g]': fea_body 의 --곱 과 같은 식
        w_ = float(gt[0][:-2])/B.LAND[k][0]; d_ = B.D['cases'][k]; B.D['cases'][c] = dict(d_, a=d_['a']*w_, al=d_['al']*w_, L=[(n_, r_, np.asarray(f_)*w_, np.asarray(m_)*w_) for n_, r_, f_, m_ in d_['L']], link={a_: tuple(np.asarray(v_)*w_ for v_ in b_) for a_, b_ in d_['link'].items()}); B.LAND[c] = (float(gt[0][:-2]), *B.LAND[k][1:])
    elif '[미끄러짐]' in c: B.D['cases'][c] = dict(B.D['cases'][k])
    if c not in B.D['cases']: B.D['cases'][c] = dict(B.D['cases'][k])
    if '[비움 ' in c: q = c.split('[비움 ')[1].rstrip(']').split(); V = dict(xr=float(q[0]), rel=float(q[1])); B.D['cases'][c] = dict(B.D['cases'][k])
    if c not in B.LAND and k in B.LAND: B.LAND[c] = B.LAND[k]
    if k in B.SNAP: B.SNAP[c] = B.SNAP[k]
    lk, N, _ = RC.solve(bm, PT, AL, RC.forces(B.D, c, B.SNAP.get(c)), **V); D_ = B.D['cases'][c]; D_['link'] = {**D_['link'], **lk}; D_['side'] = N; B.o.clear(); g.rec = []; B.loads(g, c); rc_ = list(g.rec); zp = (B.PLT.saved(VAR) or {}).get(c); assert zp is not None or not B.PLT.ON, c; zp is not None and rc_.append((zp['pts'], zp['f'])); REC[c] = (*Q.pack(rc_), g.acc); g.rec = None
mk = lambda V, F, h, n: Q.Grid(V, F, h=h, walls=B.walls_v, rho=B.rho, solid=B.solid, tubes=B.TUBES, true=B.TRUE, n=n, name=f'칸 {h}', lay=B.LAY)
for NM, bx in zip(NMS, BXS):
    gf = gp = z1 = u1 = FF = UU = uf = kd = tr = FS = T = U0 = a = u = None; __import__('gc').collect()      # 앞 상자를 먼저 놓아줌 (12-25: 네 번째 상자에서 메모리 5 GB 넘음)
    gp = mk(*B.cutgeo(B.SUB[NM]), 1.5, 12); z1 = np.load(fn(NM, 1.5), allow_pickle=True); assert np.allclose(z1['X'], gp.X); gf = mk(*B.cutgeo(bx), hf, 6); on = np.zeros(len(gf.P), bool)
    for ax in range(3):
        for v in bx[ax]: on |= (np.abs(gf.P[:, ax]-v) < 1e-2) & (np.abs(gf.N[:, ax]) > .99)
    pt, kw = gf.P[on], 3e4*gf.W[on]; i, s = gp.locate(pt); Nq = Q.shp(s)[0]; gf.spring(pt, kw); FF = []
    rs = np.hypot(gf.P[:, 0]-B.X, gf.P[:, 2]-B.Z); ds = np.stack([gf.P[:, 0]-B.X, 0*rs, gf.P[:, 2]-B.Z], 1)/np.maximum(rs, 1e-6)[:, None]; ks = ~on & (np.abs(rs-10.2) < .3) & ((ds*gf.N).sum(1) < -.7) & (np.abs(gf.P[:, 1]) < 52.6)
    if ks.any(): gf.spring(gf.P[ks], 300*gf.W[ks], ds[ks]); gf.spring(gf.P[ks], .5*gf.W[ks])
    u1 = {c: z1['U'][list(z1['names']).index(c)].astype(float) for c in CS}
    for c in CS: ub = np.einsum('ma,max->mx', Nq, u1[c][gp.con[i]]); pr, fr, ac = REC[c]; ins = np.all([(pr[:, a] > bx[a][0]+1e-3) & (pr[:, a] < bx[a][1]-1e-3) for a in range(3)], 0); f = gf.fpoint(pt, ub*kw[:, None])+B.selfw(gf, ac); f += gf.fpoint(pr[ins], fr[ins]) if ins.any() else 0; f = f+lidadd(gf, bx, TF[c]) if TF else f; FF.append(f)
    br = gf.bridge(); print('틈을 이은 칸', len(br), '/', len(gf.ck), gf.cx[br][:12].round(1).tolist(), flush=True); gf.solve_setup(); UU = gf.solve(np.array(FF)); inn = __import__('read_range').inside(gf.P, gf.N, bx, 3)[0]; __import__('read_range').note(gf.P, gf.N, gf.W, bx, inn, B.excl, f'{NM} {hf}'); fj = C.ROOT/'results_2m/fine_truth.json'; J = json.loads(fj.read_text(encoding='utf8')) if fj.exists() else {}      # 읽는 여백: 살을 안 자르는 쪽은 끝까지
    kd = K_['kinds'](gf); tr = C.cKDTree(gf.P)
    for c, uf in zip(CS, UU):
        r = {}; U0 = z0['U'][list(z0['names']).index(c)].astype(float); T = {'3 mm (휨 되돌림)': (g, U0, True), '3 mm (그대로)': (g, U0, False), '1.5 mm (휨 되돌림)': (gp, u1[c], True), '1.5 mm (그대로)': (gp, u1[c], False), f'{hf} mm (기준)': (gf, uf, False)}
        if os.environ.get('FT_ONLY'): T = {n: v for n, v in T.items() if n.startswith('1.5 mm (휨') or '기준' in n}      # 빨리: 확대 풀이와 기준만
        for n, (a, u, fx) in T.items(): FS = SF.field(a, u, None, fx); r[n] = {f'반지름 {R}': {q: (v['안전율'], v['자리']) for q, v in SF.hot(a, u, (1, 0, 0), B.excl, inn, R=R, FS=FS).items()} for R in (1., 2.)}; print(c, n, r[n], flush=True)
        FS = SF.field(gf, uf, None, False)
        for k, n in enumerate(('평벽', '모서리', '구멍')): r[n] = q = SF.hot(gf, uf, (1, 0, 0), B.excl, lambda x, k=k: inn(x) & (kd[tr.query(x, workers=2)[1]] == k), FS=FS); q and print('잔표 |', NM, '|', c, '|', n, '|', hf, '|', ' | '.join(f"{v['안전율']} {v['자리']}" for v in q.values()), '|', K_['LIM'][n], '|', '의심' if any(v.get('의심') for v in q.values()) else '', flush=True)
        for q_ in filter(None, os.environ.get('FT_ALL', '').split(',')):      # 힘 넣은 자리를 빼지 않고 이 자리만 (x0:x1:y0:y1:z0:z1, y 는 양쪽 다): 스파 통 가장자리처럼 평소 빼는 곳
            v_ = [float(t) for t in q_.split(':')]; q = SF.hot(gf, uf, (1, 0, 0), None, lambda x: inn(x) & (x[:, 0] > v_[0]) & (x[:, 0] < v_[1]) & (np.abs(x[:, 1]) > v_[2]) & (np.abs(x[:, 1]) < v_[3]) & (x[:, 2] > v_[4]) & (x[:, 2] < v_[5]), FS=FS); q and print('안 뺀 자리 |', NM, '|', c, '|', q_, '|', hf, '|', ' | '.join(f"{v['안전율']} {v['자리']} {'의심' if v['의심'] else ''}" for v in q.values()), flush=True)
        J.setdefault(f'{VAR} | {NM} | {bx}', {})[c] = r
    gf.S.free()
J['만든때'] = datetime.datetime.now().isoformat(timespec='seconds'); fj.write_text(json.dumps(J, ensure_ascii=False, indent=1), encoding='utf8')
