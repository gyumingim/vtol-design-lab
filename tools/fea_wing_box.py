"""12-26 fea_pocket 의 사본: 날개 껍질을 1 mm 칸으로. 새 인자 xb=x0:x1 (앞뒤로도 자름, 자른 면은 sub 변위를 따름), skin=.45 (바깥 껍질·관 구멍 벽을 실제 한 줄 두께 띠로. nf=4 와 같이),
lw=1 (경우 = 비행 4 + land_wing.py 의 새 착지 순간), dump=1 (겉면 응력을 fld_<n>.pkl 로), dry=1 (풀기 직전에 멈춤). 겉면 읽기 = 면 안만 (skin_read). 출력의 두 숫자에는 이름을 붙임."""
"""12-25 날개 2·3 조각의 허브 주머니 둘레 (격자 유한요소). python tools/fea_pocket.py h=3 [y0=193.5] [y1=500] [n=자유 이름] [prep]
prep = 도형만 만들어 FEA_WORK/pocket.pkl 로 (make_v3 가 있는 컴퓨터에서 한 번). 재료 = gcode_fill.py 가 G-code 에서 담은 칸 (벽·껍질 선 = 놓인 몫 x E, 자이로이드 = 0.3 rho^1.5 E).
허브 = PLA 100 %, 허브 ↔ 주머니 0.3 틈 = 에폭시 (E 3000). 스파 = 어디에도 안 붙음: 구멍 벽을 반지름 방향으로만 받치고, 자리는 뼈대 모델 (fea_global) 의 처짐을 따라감 → 스파 둘레 비틀림은 모두 접착 → 날개 껍질 → 뿌리 핀.
닿음 A = 허브 구멍이 스파에 닿음, B = 허브 구멍은 스파에 안 닿음 (지름 틈 0.4 때문에 있을 수 있는 나쁜 쪽: 허브 힘이 전부 날개 PLA 를 거쳐 옆 날개 구멍에서 스파로)."""
import os, sys; ARG = sys.argv[1:]; sys.argv = sys.argv[:1]; opt = {a.split('=')[0]: a.split('=')[1] for a in ARG if '=' in a}
import fea_core as C, fea_grid as Q, numpy as np, pickle, json, time, datetime
if 'prep' in ARG:
    import make_v3 as M, v3_params, pathlib, trimesh; from fea_geom import arr
    p = v3_params.read(); D = M.design(p); src = pathlib.Path(str(np.load(C.WORK/'fill_wing.npz')['src'])).parent.parent; w = M.man(trimesh.load(next(src.glob('02_날개_오른쪽*참고용*')))); raw = M.man(trimesh.load(next(M.SRC.glob('02_*+Y*'))))
    rods = M.add(*[M.cyl((M.ROD[0], c-M.ROD[2], M._midz(raw, c)), (M.ROD[0], c+M.ROD[2], M._midz(raw, c)), M.ROD[1]) for c in (M.CUTS[0], D['pocketY'][1], M.CUTS[2])]); wing = (w-rods) ^ M.box(0, 600, 41, 560, -50, 200)
    fill = (D['pocket'] ^ raw)-D['block']-M.cyl((p['sparX'], 0, p['sparZ']), (p['sparX'], 900, p['sparZ']), 20.4)
    pickle.dump(dict(wing=arr(wing), hub=arr(D['block']), glue=arr(fill), pocketY=D['pocketY'], src=str(src)), open(C.WORK/'pocket.pkl', 'wb')); print('주머니', D['pocketY'], '날개', wing.volume(), '접착 mm3', fill.volume()); sys.exit()
import fea_local as L, manifold3d as m3; print = L.print
h = float(opt.get('h', 3)); ya, yb = float(opt.get('y0', 193.5)), float(opt.get('y1', 500)); p, D = L.p, L.D; X, Z, Y, BZ = p['sparX'], p['sparZ'], p['boomY'], p['boomZ']; B = L.P['hub']
K = pickle.load(open(C.WORK/f"{opt.get('pk', 'pocket')}.pkl", 'rb')); print('모양 파일', opt.get('pk', 'pocket'), {k_: len(K[k_][1]) for k_ in ('wing', 'hub', 'glue')}); FL = np.load(C.WORK/f"{opt.get('fill', 'fill_wing')}.npz"); FSRC = str(FL['src']); mn = lambda k: m3.Manifold(m3.Mesh(K[k][0].astype(np.float32), K[k][1].astype(np.uint32))); xa_, xb_ = (float(v) for v in opt.get('xb', '0:600').split(':')); box = m3.Manifold.cube([xb_-xa_, yb-ya, 300]).translate([xa_, ya, -50])
ORG_ = np.asarray(FL['lo'], float)+[0, (float(opt['yg'])-FL['lo'][1]) % h if 'yg' in opt else 0, 0]      # yg=: 이 y 에 칸 경계를 둠. 얇은 빈틈 (허브 앞 0.8 mm) 이 칸 하나에 이어지지 않게 (12-26)
assert 'yg' not in opt or int(opt.get('nf', round(h/.5))) != round(h/.5) or h <= .5, 'yg 는 nf 를 따로 줄 때만'
SUBX = 'sub' in opt      # 좁은 상자가 살을 여러 덩어리로 자르면 자른 면에 닿은 것은 모두 둠 (12-26: 허브 귀가 통째로 버려졌음)
def out(m): q = m.to_mesh(); return np.asarray(q.vert_properties)[:, :3].astype(float), np.asarray(q.tri_verts)
wing, hub, glue = mn('wing') ^ box, mn('hub'), mn('glue'); hub_v, glue_v = (Q.surf_samples(*K[a], 1.)[0] for a in ('hub', 'glue')); NH = 'nohub' in opt; tot = wing if NH else m3.Manifold.batch_boolean([wing, hub, glue], m3.OpType.Add); tot = tot ^ box if 'noload' in opt else tot; dc_ = tot.decompose(); cutf_ = lambda b: b[1] < ya+.01 or b[4] > yb-.01 or b[0] < xa_+.01 or b[3] > xb_-.01; big_ = max(dc_, key=lambda t: t.volume()); kp_ = [t for t in dc_ if t is not big_ and t.volume() > 20 and 'noload' in opt and SUBX and cutf_(t.bounding_box())]; lost_ = [round(t.volume(), 1) for t in dc_ if t is not big_ and t.volume() > 20 and not any(t is k for k in kp_)]; lost_ and print('경고, 버린 덩어리 mm3', lost_); tot = m3.Manifold.compose([big_]+kp_+[t for t in dc_ if t.volume() < -1]); len(dc_) > 1 and print('덩어리 부피 (음수 = 속에 갇힌 빈 곳, 12-26 전에는 살로 메워졌음)', [round(t.volume(), 1) for t in dc_]); n = int(opt.get('nf', round(h/.5))); FINE = n != round(h/.5); g = Q.Grid(*out(tot), h=h, n=n, walls=1, rho=.05, org=ORG_, name='허브 주머니')
ax = [g.lo[i]+(np.arange(g.D[i]*n)+.5)*g.d for i in range(3)]; lab = Q.inside(*out(hub), *ax).astype(np.int8); lab[(lab == 0) & Q.inside(*out(glue), *ax)] = 2; lab *= not NH
sc = np.stack(np.unravel_index(np.arange(n**3), (n,)*3), 1); I = g.cell[:, None]*n+sc[None]; T = lab[tuple(I.reshape(-1, 3).T)].reshape(I.shape[:2]); off = np.round((g.lo-FL['lo'])/.5).astype(int); J = I+off if not FINE else np.floor((g.pts()-FL['lo'])/.5+1e-6).astype(int); sh = FL['solid'].shape; ok = np.all((J >= 0) & (J < sh), 2) & (T == 0)
from scipy.ndimage import uniform_filter; S0, G0 = FL['solid'], FL['sparse']; s0 = np.minimum(S0, 1); void = 1-s0; rho = uniform_filter(G0, 13)/np.maximum(uniform_filter(np.where(G0+uniform_filter(G0, 7) > 0, void, 0), 13), .05); rho = np.minimum(rho, 1)      # 자이로이드 몫을 6.5 mm 상자로 고름
br_ = g.bridge(); m_ = [(T[br_] == k_)&(g.cov[br_].reshape(-1, n**3) > .5) for k_ in (0, 1)]; hw_ = br_[m_[0].any(1) & m_[1].any(1)]; print('틈을 이은 칸 (한 칸에 안 닿는 두 덩이)', len(br_), '그중 날개+허브', len(hw_), [(int(y_), int(c_)) for y_, c_ in zip(*np.unique(np.floor(g.cx[hw_][:, 1]), return_counts=True))][:30])
at = lambda A: np.where(ok, A[tuple(np.clip(J, 0, np.array(sh)-1).reshape(-1, 3).T)].reshape(ok.shape), 0)
fs, fr = at(s0), at(rho); cv = g.cov
if FINE:      # 잔 칸이 0.5 보다 작음: 0.5 칸에 놓인 양을 그 칸에서 날개 살인 잔 칸에 고르게 (놓인 양을 넘지 않음)
    k_ = np.where(ok, np.ravel_multi_index(np.clip(J, 0, np.array(sh)-1).reshape(-1, 3).T, sh).reshape(ok.shape), -1); V_ = np.zeros(int(np.prod(sh)), np.float32); np.add.at(V_, k_[ok], (cv*(T == 0))[ok]*(g.d/.5)**3); fs = np.where(ok, np.minimum(fs/np.maximum(V_[k_], .02), 1), 0)*cv; del k_, V_
y_ = g.pts()[..., 1]; core = np.where((T == 0) & (cv > 0) & (y_ < yb) & (y_ > ya), C.core_E(fr)*np.clip(1-fs, 0, 1)*cv, 0); core = core*float(opt.get('weak', 1)); CAP = float(opt.get('cap', 0)); XB = [float(a) for a in opt.get('capb', '-1e9:1e9:-1e9:1e9').split(':')]; XQ = g.pts(); XC = (XQ[..., 0] > XB[0]) & (XQ[..., 0] < XB[1]) & (XQ[..., 2] > XB[2]) & (XQ[..., 2] < XB[3]); fs = np.where(CAP and (T == 0) & XC & (cv > 0) & (np.minimum(np.abs(y_-193.5), np.abs(y_-K['pocketY'][1])) < CAP), np.maximum(fs, .95*cv), fs) if CAP else fs      # weak = 속채움 강성 배수 (받침을 안 준다고 볼 때 .02), capb = x0:x1:z0:z1 안만, cap = 맞댄 면 양쪽을 이 두께 mm 만큼 꽉 채워 뽑을 때
TP = [float(a) for a in opt.get('taper', '0,0').split(',')]; GT = [float(a) for a in opt.get('tape', '0,0,0').split(',')]; DS = None      # taper = 길이, 두께: 이음 양쪽 길이 안에서 바깥 벽을 안쪽으로 0.5 → 두께 mm 로 점점 두껍게 / tape = 폭, 두께, E: 바깥에 유리섬유 띠
if TP[0] or GT[0]:
    ds_ = np.full(cv.shape, 99.); yj = np.minimum(np.abs(y_-193.5), np.abs(y_-K['pocketY'][1])); m_ = (T == 0) & (cv > 0) & (yj < max(TP[0], GT[0]/2)); wm = (np.abs(g.N[:, 1]) < .3) & (np.hypot(g.P[:, 0]-X, g.P[:, 2]-Z) > 11.5); ds_[m_] = C.cKDTree(g.P[wm]).query(g.pts()[m_], workers=2)[0]
    if TP[0]: fs = np.where(ds_ < .5+(TP[1]-.5)*np.clip(1-yj/TP[0], 0, 1), np.maximum(fs, .95*cv), fs) if TP[0] else fs; CAP = CAP or 1e-9
    if GT[0]: DS = ds_
SK = float(opt.get('skin', 0))
if SK:      # 바깥 껍질·관 구멍 벽 = 실제 한 줄 두께의 띠로 (0.5 칸에 번진 양 대신). 0.9 보다 깊은 살은 G-code 그대로
    wm = (np.abs(g.N[:, 1]) < .5) & (g.P[:, 0] > xa_+.05) & (g.P[:, 0] < xb_-.05); m_ = (T == 0) & (cv > 0); q_ = C.cKDTree(g.P[wm]).query(g.pts()[m_], workers=2)[0]; f0_ = fs[m_]; fs = fs.copy(); fs[m_] = np.where(q_ < SK, cv[m_], np.where(q_ < .9, 0, f0_)); core = np.where((T == 0) & (y_ < yb) & (y_ > ya), np.maximum(core, C.core_E(fr)*(1-fs)*cv), core); print('껍질 띠', SK, '부피 비 (띠/G-code)', round(float((fs*(T == 0)).sum()/(f0_.sum()+1e-9)), 3))
solid = fs*(y_ < yb)*(y_ > ya); print('더한 재료 g (구역 안, 두 면 합)', round(float(((solid-at(s0)*(y_ < yb)*(y_ > ya))*(T == 0)).sum())*g.d**3*1.24e-3, 2)); E0 = np.where(T == 0, C.E_PLA*solid+core, C.E_PLA*cv)
used = float((solid*(T == 0)).sum())*g.d**3; jy = slice(int((ya-FL['lo'][1])*2), int((yb-FL['lo'][1])*2)); real = float(S0[:, jy].sum())*.125; print(f'꽉 찬 선 재료: 해석 {used:.0f} mm3, G-code {real:.0f} mm3, 비 {used/real:.3f}'); assert SK or xb_ < 600 or CAP or used <= real*1.005
def band(a, b): m = (T == 0) & (y_ > a) & (y_ < b); r = slice(int((a-FL['lo'][1])*2), int((b-FL['lo'][1])*2)); return round(float((solid*m).sum()*g.d**3/(S0[:, r].sum()*.125)), 3)
yy = [a for a in (120, 160, 188, 193.5, 200, 240, 280, 320, 336, 352, 366, 372, 385, 420) if ya < a < yb-10]; mat = {f'y {a}~{b}': band(a, b) for a, b in zip(yy[:-1], yy[1:])}; print('자리마다 해석/G-code 꽉 찬 재료', mat)
EPLA = E0.astype(np.float32)      # 띠를 뺀 PLA 몫 (풀 면 힘은 이것으로 읽음)
if GT[0]: out_ = (ds_ < .5) & (yj < GT[0]/2) & (cv > .5); E0 = E0+out_*GT[1]*GT[2]/.5
g.Ee = E0.astype(np.float32); g.skin = (T == 0) & (solid > .3); g.cov = np.where(g.skin, 1, cv).astype(np.float32); skin0, cov0 = g.skin, g.cov
[globals().pop(k_n, None) for k_n in 'XQ XC k_ q_ f0_ m_ I J lab core E0 fs fr S0 G0 s0 rho void ok y_ solid ds_ FL'.split()]; __import__('gc').collect()      # 큰 칸 배열은 여기서 놓아줌 (12-26: 칸 28만에서 메모리 6 GB)
P, N, W = g.P, g.N, g.W; r1 = np.hypot(P[:, 0]-X, P[:, 2]-Z); d = np.stack([P[:, 0]-X, 0*r1, P[:, 2]-Z], 1)/np.maximum(r1, 1e-6)[:, None]; inw = (d*N).sum(1) < -.7; pY = K['pocketY']; bore = inw & ((np.abs(r1-10.2) < .3) & (P[:, 1] < 404) | (np.abs(r1-7.2) < .3) & (P[:, 1] > 408)) & (P[:, 1] > ya+.5) & (P[:, 1] < yb-.5); hb = bore & (P[:, 1] > pY[0]+.1) & (P[:, 1] < pY[1]-.1)
e0 = (N[:, 1] < -.99) & (P[:, 1] < ya+.05) | (N[:, 0] < -.99) & (P[:, 0] < xa_+.05) & (xa_ > 0) | (N[:, 0] > .99) & (P[:, 0] > xb_-.05); e1 = (N[:, 1] > .99) & (np.abs(P[:, 1]-yb) < .05); print('점: 허브 구멍', hb.sum(), '날개 구멍', (bore & ~hb).sum(), '끝', e0.sum(), e1.sum()); KB, KE = 300., 3000.
if 'bolts' in opt:      # 허브 조임 나사 4 (M3 강, 길이 13): 아래 = 머리 자리 z 42.0 고리, 위 = 인서트 구멍 벽 z 55~59. 축 69000 / 옆 100 N/mm (a95 값, 옆은 어림). 조임 힘 0
    g.bolts = []
    for x_ in (139., 195., 251., 307.):
        if xa_ > x_-4 and xa_ > 0 or xb_ < x_+4: continue
        r_ = np.hypot(P[:, 0]-x_, P[:, 1]-373.); a_ = (np.abs(P[:, 2]-42.) < .1) & (N[:, 2] < -.9) & (r_ < 3.5) & (r_ > 1.7); b_ = (np.abs(r_-2.) < .15) & (np.abs(N[:, 2]) < .5) & (P[:, 2] > 55) & (P[:, 2] < 59); assert a_.sum() > 30 and b_.sum() > 30, (x_, a_.sum(), b_.sum()); g.bolts.append((P[a_], W[a_], P[b_], W[b_], (100., 100., 69000.))); print('조임 나사', x_, '점', a_.sum(), b_.sum())
from scipy.interpolate import CubicHermiteSpline as CH
def sparu(case, s):      # 스파 처짐 (오른쪽 꼴로 뒤집음): u(y) (3), 기울기 du/dy
    kk = sorted((abs(k[1]), i) for k, i in D['key'].items() if k[0] == 'w' and k[1]*s >= 0 and abs(k[1]) <= 560); y = np.array([a for a, _ in kk]); u = D['u'][case].reshape(-1, 6)[[i for _, i in kk]].copy()
    if s < 0: u[:, 1] *= -1; u[:, 3] *= -1; u[:, 5] *= -1
    return CH(y, u[:, 0], -u[:, 5]), CH(y, u[:, 2], u[:, 3])
PICK = [('당김 3.8 g', 1), ('호버 100', 1), ('호버 한 모터', 1), ('하드 랜딩', 1), ('V 꼬리 피치', 1), ('네 발 15.6 g + 뒤로 끌림 0.4 + 짐', -1), ('네 발 15.6 g + 앞으로 끌림 0.4 + 짐', 1), ('네 발 15.6 g + 앞으로 끌림 0.4 + 짐', -1), ('네 발 15.6 g + 옆 끌림 0.4 + 짐', 1), ('참고 5 km/h 마찰 0.7 뒤로', -1), ('참고 5 km/h 마찰 0.7 앞으로', -1), ('참고 5 km/h 마찰 0.7 옆으로', 1)]      # 거친 칸으로 21 경우 x 좌우 + 순간 9 를 다 푼 뒤 가장 나쁜 것만 (all=1 이면 전부)
mirF, mirM = np.array([1, -1, 1.]), np.array([-1, 1, -1.]); JB = {}
def cutm(case, s, pred, o):
    F, M = L.cut(case, pred, np.array(o)*[1, s, 1]); return (F, M) if s > 0 else (F*mirF, M*mirM)
for c in L.CASES:
    for s in (1, -1):
        if not opt.get('all') and not any(c.startswith(a) and s == b for a, b in PICK): continue
        Fa, Ma = cutm(c, s, lambda k, r: k[0] in ('b', 'hub') and k[1] == s, (X, Y, Z))      # 허브와 그 속의 붐·선·ESC 까지 모두
        H = [cutm(c, s, lambda k, r: k[0] == 'b' and k[1] == s and (r[0]-xm)*sg > 0, (cx, Y, BZ)) for cx, xm, sg in (((B['x0']+B['xa'])/2, B['x0'], -1), ((B['xb']+B['x1'])/2, B['x1'], 1))]; JB[f"{c} [{'오른쪽' if s > 0 else '왼쪽'}]"] = (H, cutm(c, s, lambda k, r: k[0] == 'w' and r[1]*s > yb, (X, yb, Z))[1][1], sparu(c, s), Fa, Ma)
if 'lw' in opt:      # 비행 경우 + 새 착지 순간 (land_wing.py)
    JB = {c: v for c, v in JB.items() if '15.6' not in c and '참고' not in c}; LW = pickle.load(open(C.WORK/'land_w.pkl', 'rb'))
    def sp2(u, s):
        kk = sorted((abs(k[1]), i) for k, i in LW['key'].items() if k[0] == 'w' and k[1]*s >= 0 and abs(k[1]) <= 560); y = np.array([a for a, _ in kk]); u = u[[i for _, i in kk]].copy()
        if s < 0: u[:, [1, 3, 5]] *= -1
        return CH(y, u[:, 0], -u[:, 5]), CH(y, u[:, 2], u[:, 3])
    for lab, n_ in (('비틀림 -', 3), ('비틀림 +', 3), ('허브 옆휨', 2), ('뿌리 휨', 2), ('당김+전단 y160', 6), ('당김+전단 y300', 6)):      # 당김+전단 = 가장 큰 값의 70 % 넘는 것 모두 (y225 는 이 둘과 같은 순간)
        for c in sorted((c for c in LW['O'] if lab in c), key=lambda c: -LW['O'][c]['v'])[:n_]: o = LW['O'][c]; JB[c] = (o['H'], o['out'][int(5*round(yb/5))], sp2(o['u'], o['s']), o['Fa'], o['Ma'])
if 'cf' in opt: JB = {c: v for c, v in JB.items() if any(q in c for q in opt['cf'].replace('_', ' ').split(','))}; print('고른 경우', list(JB))
if 'part' in opt: i_, n_ = map(int, opt['part'].split('/')); JB = dict(list(JB.items())[i_::n_])      # 경우를 나눠 풀기 (메모리)
print('경우', list(JB))
import types; SN_ = opt.get('sub') or opt.get('subin'); SUB = pickle.load(open(C.WORK/f"pocket_{SN_}.pkl", 'rb')) if SN_ else None      # sub = 두 끝 모두, subin = 안쪽 끝만 더 넓은 풀이의 변위를 따라감
var0 = opt.get('ab', 'A')[0]; SV = {}
if SUB: SUB['g'] = types.SimpleNamespace(**SUB['g'])
NL = NH or 'noload' in opt      # noload = 붐 구멍이 들어 있지 않은 좁은 구역 (두 끝 변위만 따라감, 허브 재료는 그대로)
FH, LD, TG = [], {}, []; RECO = {} if 'recout' in opt else None; RECI = pickle.load(open(C.WORK/f"rec_{opt['rec']}.pkl", 'rb')) if 'rec' in opt else None      # recout: 붐·허브 힘을 점마다 적어 둠, rec = 그 힘 가운데 이 상자 안의 것을 넣음 (허브 속 0.5 mm 상자, noload 와 같이)
for c, (H, Ty, (ux, uz), Fa, Ma) in JB.items():
    f = 0; o = np.array([X, Y, Z]); Fs, Ms = 0, 0; g.rec = [] if RECO is not None else None
    if NL: H = []
    for (F, M), x0, x1 in zip(H, (B['x0'], B['xb']), (B['xa'], B['x1'])): cm = np.array([(x0+x1)/2, Y, BZ]); a, _ = g.bore(0, (Y, BZ), 12.65, x0, x1, F, M, tol=.5); f = f+a+g.fpoint(P[hb], np.tile([F[0]/hb.sum(), 0, 0], (hb.sum(), 1))*0); Fs = Fs+F; Ms = Ms+M+np.cross(cm-o, F)
    hx = (np.abs(np.hypot(P[:, 1]-Y, P[:, 2]-BZ)-12.65) < .5) & (P[:, 0] > B['x0']) & (P[:, 0] < B['x1']) & ((P[:, 1]-Y)*N[:, 1]+(P[:, 2]-BZ)*N[:, 2] < 0); Fx = Fs[0] if H else 0; Mx = sum(M[0] for _, M in H); f = f if NL else f+g.patch(hx, (Fx, 0, 0), (Mx, 0, 0), (0, Y, BZ))
    if NL: Fs, Ms = (Fa, Ma) if Fa is not None else (sum(F for F, _ in JB[c][0]), sum(M+np.cross(np.array([(x0+x1)/2, Y, BZ])-o, F) for (F, M), x0, x1 in zip(JB[c][0], (B['x0'], B['xb']), (B['xa'], B['x1'])))); Ty = Ty+Ms[1]
    elif Fa is not None: f = f+g.patch(hx, Fa-Fs, Ma-Ms, o); Fs, Ms = Fa, Ma      # 허브 속 무게 몫
    # 붐 축 방향 힘과 비틀림: 조임 마찰 → 구멍 벽에 고르게
    t = np.zeros((len(P), 3)); y = P[:, 1]; t[bore, 0], t[bore, 2] = ux(y[bore]), uz(y[bore])
    for m, a in ((e0, ya), (e1, yb)): t[m, 1] = -uz.derivative()(a)*(P[m, 2]-Z)-ux.derivative()(a)*(P[m, 0]-X)
    t[e0, 0], t[e0, 2] = ux(ya), uz(ya)
    if SUB:
        i_ = SUB['names'].index(c)
        for m in ((e0, e1) if 'sub' in opt else (e0,)): j_, q_ = g.locate.__func__(SUB['g'], P[m]); t[m] = np.einsum('ma,max->mx', Q.shp(q_)[0], SUB['U'][var0][i_][SUB['g'].con[j_]])
    if RECO is not None: RECO[c] = Q.pack(g.rec); g.rec = None
    if RECI: pr_, fr_ = RECI[c]; in_ = (pr_[:, 0] > xa_) & (pr_[:, 0] < xb_) & (pr_[:, 1] > ya) & (pr_[:, 1] < yb); f = f+g.fpoint(pr_[in_], fr_[in_]); print('  넣은 붐·허브 힘 N', c[-24:], fr_[in_].sum(0).round(1), '온 합', fr_.sum(0).round(1), int(in_.sum()))
    f = f+g.patch(e1, (0, 0, 0), (0, 0 if 'sub' in opt else Ty, 0), (X, yb, Z)); FH.append(f); TG.append(t); LD[c] = dict(허브힘N=np.round(Fs, 1).tolist(), 스파둘레모멘트Nm=np.round(Ms/1e3, 2).tolist())
if RECO is not None: pickle.dump(RECO, open(C.WORK/f"rec_{opt['n']}.pkl", 'wb')); print('적은 힘', len(RECO)); opt['recout'] == '1' and sys.exit()      # recout=2 면 적고 이어서 풂
MG = float(opt.get('mg', 15 if yb-ya > 60 else 4))      # mg = 자른 면에서 이만큼 안쪽부터 읽음
ex = lambda x: (x[:, 1] < ya+MG) | (x[:, 1] > yb-MG) | (np.hypot(x[:, 0]-X, x[:, 2]-Z) < 11.2) & ((x[:, 1] < pY[0]) | (x[:, 1] > pY[1])); al = lambda x: (x[:, 1] < ya+MG) | (x[:, 1] > yb-MG)
gl = (T == 2) & (cv > .6); pg = g.pts()[gl]; hp, hn, _ = Q.surf_samples(*K['hub'], .6); jn = C.cKDTree(hp).query(pg)[1] if gl.any() else []; ng = hn[jn] if gl.any() else hp[:0]; tg = C.cKDTree(pg) if gl.any() else None; near = [] if NH or tg is None else tg.query_ball_point(pg, 2.)
def glue_s(S):
    if NH or tg is None: return dict(MPa=0, 안전율=99., 자리=[], 고른값MPa=0)
    # 접착면 당김·전단 (반지름 2 mm 평균)
    s = S[gl]; Tn = np.empty((len(s), 3, 3), np.float32)
    for k, (i, j) in enumerate(C.VOI): Tn[..., i, j] = Tn[..., j, i] = s[..., k]
    t = np.einsum('nij,nj->ni', Tn, ng); t = np.array([t[i].mean(0) for i in near]); a = (t*ng).sum(1); q = np.hypot(np.maximum(a, 0), np.linalg.norm(t-a[:, None]*ng, axis=1)); j = int(q.argmax()); return dict(MPa=round(float(q[j]), 2), 안전율=round(C.S_BOND/float(q[j]), 2), 자리=pg[j].round(1).tolist(), 고른값MPa=round(float(q.mean()), 2))
JT = {}      # 날개 조각끼리 맞댄 면 (위·아래 껍질 0.4 mm 끼리 에폭시): 면 위 당김·전단, 반지름 2 mm 평균. 끝면 전체에 풀이 묻었다고 봄
for y0 in (193.5, pY[1]) if 'fs' not in opt else ():      # 겉면만 읽을 때 (fs) 는 안 씀. 칸 1 mm 전체 폭이면 이웃 목록이 6 GB
    if ya+6 < y0 < yb-10: q_ = np.where((T == 0) & (np.abs(g.pts()[..., 1]-y0) < .5) & (cv > .6)); pj = g.pts()[q_]; k_ = np.hypot(pj[:, 0]-X, pj[:, 2]-Z) > 10.3; q_ = tuple(a[k_] for a in q_); pj = pj[k_]; t_ = C.cKDTree(pj); JT[round(y0, 1)] = (q_, pj, {R_: t_.query_ball_point(pj, R_) for R_ in (2., 1., .45)}); print('맞댄 면', y0, '넓이 mm2', round(len(pj)*g.d**3/1.))
import joint_tcd as TCD; TE = {}; EL = {}
for y0, (q_, pj, NR) in JT.items(): e_, n_ = TCD.edge(g.P, g.N, y0, rin=lambda P: np.hypot(P[:, 0]-X, P[:, 2]-Z) > 11.5); TE[y0] = (e_, TCD.prep(pj, e_, n_)); print('  이음 둘레 점', y0, len(e_), {a: round(b, 2) for a, b in TCD.CRIT.items()})
def joint_s(u):      # 판정 = joint_tcd (임계 거리). 반지름 2, 1, 0.45 mm 값은 참고로만
    o = {}
    for y0, (q_, pj, NR) in JT.items():
        ce = np.unique(q_[0]); s = np.zeros(g.cov.shape+(6,), np.float32); s[ce] = g.stress(u, ce); s = s[q_]*(EPLA[q_]/g.E)[:, None]; o[y0] = {}
        for R_, nr in NR.items(): m = np.array([s[i].mean(0) for i in nr]); q = np.hypot(np.maximum(m[:, 1], 0), np.hypot(m[:, 5], m[:, 3])); j = int(q.argmax()); o[y0][f'R{R_}'] = dict(MPa=round(float(q[j]), 2), 안전율=round(C.S_BOND/float(q[j]), 2), 자리=pj[j].round(1).tolist(), 고른값=round(float(q.mean()), 2))
        t = TCD.read(s[:, [5, 1, 3]], np.ones(len(s)), TE[y0][1]); EL.setdefault(y0, []).append(TCD.line(s[:, [5, 1, 3]], np.ones(len(s)), TE[y0][1][10.], TCD.CRIT[10.])); a = min(t, key=lambda k: t[k][0]); o[y0].update({f'TCD s0 {k:.0f}': dict(안전율=round(v[0], 2), MPa=round(v[2], 2), 자리=TE[y0][0][v[1]].round(1).tolist()) for k, v in t.items()}); o[y0]['판정'] = o[y0][f'TCD s0 {a:.0f}']; o[y0].update(o[y0]['판정'])
    return o
R = {}; cS = np.where((g.skin | gl).any(1))[0]
[globals().pop(k_n, None) for k_n in 'S0 G0 s0 rho void I J lab core E0 fs fr y_ ok FL'.split()]; import gc; gc.collect(); 'big' in opt and [print('  큰 것', k_n, v_n.shape, round(v_n.nbytes/2**20), 'MB') for k_n, v_n in sorted(((a_, b_) for a_, b_ in list(globals().items())+[('g.'+c_, d_) for c_, d_ in vars(g).items()] if isinstance(b_, np.ndarray)), key=lambda t: -t[1].nbytes)[:25]]; print('풀이 전 여유 GB', round(C.psutil.virtual_memory().available/2**30, 1), '이 풀이가 쓰는 GB', round(C._P.memory_info().rss/2**30, 1))
for var in opt.get('ab', 'AB'):
    if SUB and var != var0:      # 닿음 B 는 넓은 풀이의 B 변위를 따라감
        for c, t in zip(JB, TG):
            for m in ((e0, e1) if 'sub' in opt else (e0,)): j_, q_ = g.locate.__func__(SUB['g'], P[m]); t[m] = np.einsum('ma,max->mx', Q.shp(q_)[0], SUB['U'][var][SUB['names'].index(c)][SUB['g'].con[j_]])
    g.extra = []; bb = bore if var == 'A' else bore & ~hb; g.spring(P[bb], KB*W[bb], d[bb]); g.spring(P[e0], KE*W[e0]); g.spring(P[e1], KE*W[e1], None if 'sub' in opt else np.tile([0, 1., 0], (e1.sum(), 1)))
    if var == 'B': g.spring(P[hb], 1e-3*W[hb])
    RE = opt.get('re')      # re = 저장해 둔 변위로 응력만 다시 읽음
    if RE:
        o_ = pickle.load(open(C.WORK/f'pocket_{RE}.pkl', 'rb')); U = o_['U'][var].astype(float); FF = []
        if U.shape[1] != g.nn: og = types.SimpleNamespace(**o_['g']); j_, q_ = Q.Grid.locate(og, g.X); U = np.einsum('ma,cmax->cmx', Q.shp(q_)[0], U[:, og.con[j_]]); print('  격자가 조금 달라 옛 변위를 옮겨 읽음', len(q_))
    elif 'dry' in opt: print('마른 시험 끝: 마디', g.nn, '경우', len(FH)); sys.exit()
    else: g.solve_setup(); FF = np.empty((len(FH), g.nn, 3)); i_ = 0
    if not RE:      # 경우마다 하중을 하나씩만 만듦 (메모리)
        for f, t in zip(FH, TG): FF[i_] = np.asarray(f+g.fpoint(P[bb], (KB*W[bb]*(t[bb]*d[bb]).sum(1))[:, None]*d[bb])+g.fpoint(P[e0], KE*W[e0][:, None]*t[e0])+g.fpoint(P[e1], KE*W[e1][:, None]*t[e1])).reshape(g.nn, 3); i_ += 1
        FH = None if len(opt.get('ab', 'AB')) == 1 else FH; U = g.solve(FF); FF = None; g.S.free()
    if getattr(g, 'bolts', None):
        for c_, u_ in zip(JB, U):
            for x_, (pa_, wa_, pb_, wb_, k_) in zip((139., 195., 251., 307.) if len(g.bolts) == 4 else [q_[0][:, 0].mean() for q_ in g.bolts], g.bolts): at_ = lambda p_, w_: (np.einsum('ma,max->mx', Q.shp((l_ := g.locate(p_))[1])[0], u_[g.con[l_[0]]])*w_[:, None]).sum(0)/w_.sum(); d_ = at_(pb_, wb_)-at_(pa_, wa_); print('나사 힘', c_[-20:], round(float(x_)), '당김 N', round(float(d_[2]*k_[2]), 1), '옆 N', np.round(d_[:2]*k_[0], 1).tolist(), '늘어남 mm', round(float(d_[2]), 5))
    SV[var] = U.astype(np.float32); pickle.dump(dict(names=list(JB), U=SV, g=dict(lo=g.lo, h=g.h, D=g.D, ck=g.ck, con=g.con, cx=g.cx)), open(C.WORK/f"pocket_{opt['save']}.pkl", 'wb')) if 'save' in opt else None      # 읽기 전에 저장
    if 'uonly' in opt: continue      # 변위만 (다른 풀이의 sub 로 쓸 때)
    ih, sh_ = g.locate(P[hb]); Nh = Q.shp(sh_)[0]; i0, s_0 = g.locate(P[e0]); N0 = Q.shp(s_0)[0]
    if 'fs' in opt:      # 새 겉면 읽기 (fea_surf bebac88) 로 자리마다: 살 = 날개 PLA 만 (허브·접착 겉면 빼고)
        import fea_surf as FS; __import__('fast_read').on() if os.environ.get('FEA_GPU') == '1' and not os.environ.get('NOFAST') else None; S0_ = opt.get('fs'); r_ = lambda x: np.hypot(x[:, 0]-X, x[:, 2]-Z); RZ = {f'{q} y {a:.0f}~{a+10:.0f}': (lambda x, a=a, w=w: (x[:, 1] >= a) & (x[:, 1] < a+10) & ((r_(x) <= 11.2) if w is None else (near_(x, IDX) == w) & (r_(x) > 11.2))) for a in np.arange(ya, yb-1, 10) for q, w in (('껍질', True), ('그밖', False), ('스파벽', None))} if S0_ == 'map' else {'겉껍질·속벽': lambda x: r_(x) > 11.5, '스파 구멍 벽': lambda x: r_(x) <= 11.5}
        RB_ = [float(v) for v in opt['rb'].split(':')] if 'rb' in opt else None; g.tw = np.full(len(P), 6.); og_ = {}; FLD = []; SKZ = set(); e0_ = lambda x: (x[:, 1] < ya+MG) | (x[:, 1] > yb-MG) | (x[:, 0] < xa_+MG) | (x[:, 0] > xb_-MG); q_m = ~e0_(P); print('읽은 범위', *(f'{q} {P[q_m, a].min():.1f}~{P[q_m, a].max():.1f}' for a, q in enumerate('xyz')), '| 자른 면 가까이라 안 읽은 겉면', int((~q_m).sum()), '점 (옆 상자가 읽어야 함)', '| rb', opt.get('rb'))
        for (c, _), u in zip(JB.items(), U):
            f3 = FS.field(g, u); o_ = {}
            if 'SKM' not in globals():      # 새 읽기를 쓸 점: 살이 얇고 (한 줄), 바로 뒤가 속채움이고, 바깥 껍질이고, 이음 면·자른 면·스파 구멍·허브 주머니에서 떨어진 점만. 나머지는 옛 읽기 그대로 (따로 찍음)
                k_ = f3[0]; Pk, Nk = P[k_], N[k_]; t_ = np.minimum(FS.thick(g)[k_], FS.solidto(g)[k_]); B_ = Pk-Nk*(t_+.6)[:, None]; i_b, s_b = g.locate(B_); q_b = np.clip(((s_b+1)/2*g.n).astype(int), 0, g.n-1); eb = g.Ee[i_b, np.ravel_multi_index(q_b.T, (g.n,)*3)]; jy = np.min([np.abs(Pk[:, 1]-a) for a in (193.5, *K['pocketY'])], 0); SKM = (t_ < .8) & (eb > 0) & (eb < .1*g.E) & (np.abs(Nk[:, 1]) < .2) & (np.hypot(Pk[:, 0]-X, Pk[:, 2]-Z) > 12.5) & (jy > 2.)
                if not NH: SKM &= C.cKDTree(np.concatenate([hub_v, glue_v])).query(Pk)[0] > 2.
                IDX = np.zeros(len(P), bool); IDX[k_[SKM]] = True; print('새 읽기를 쓴 점 몫 (넓이)', round(float(W[k_][SKM].sum()/W[k_].sum()), 3), flush=True)
            S_ = f3[1].copy(); S_[SKM] = __import__('skin_read').proj(f3[1][SKM], N[f3[0]][SKM]); f3 = (f3[0], S_); NM_ = globals().get('NM_') or {}; near_ = lambda x, m: m[NM_[(len(x), float(x.sum()))] if (len(x), float(x.sum())) in NM_ else NM_.setdefault((len(x), float(x.sum())), TP_.query(x)[1])]; TP_ = globals().get('TP_') or C.cKDTree(P); FLD.append((f3[0].astype(np.int32), f3[1].astype(np.float16))) if 'dump' in opt else None
            for nm_, sel in (RZ.items() if S0_ == 'map' else ()):
                e_ = lambda x: (x[:, 1] < ya+MG) | (x[:, 1] > yb-MG) | (x[:, 0] < xa_+MG) | (x[:, 0] > xb_-MG) | (np.any([(x[:, a_] < RB_[2*a_]) | (x[:, a_] > RB_[2*a_+1]) for a_ in range(3)], 0) if RB_ else False)      # rb = x0:x1:y0:y1:z0:z1 이 안만 읽음
                if (q_n := int((sel(P) & ~e_(P)).sum())) < 50: q_n and nm_ not in SKZ and print('경고, 점이 50 개 밑이라 안 읽은 구역', nm_, q_n, '점'); SKZ.add(nm_); continue
                o_[nm_] = {a: dict(안전율=b['안전율'], MPa=b['MPa'], 막MPa=b['막MPa'], 자리=b['자리'], 성분=b.get('성분'), 무리넓이=b.get('무리넓이'), 뺀조각=b.get('뺀조각'), 낮은자리=b.get('낮은자리')) for a, b in FS.hot(g, u, (0, 1., 0), e_, sel, R=1., FS=f3).items() if '안전율' in b}
            og_[c] = o_; print('읽기', var, c, json.dumps(C.clean(o_), ensure_ascii=False), flush=True)
        (C.WORK/f"pocket_fs_{opt.get('n', 'a')}_{var}.json").write_text(json.dumps(C.clean(og_), ensure_ascii=False), encoding='utf8'); pickle.dump(dict(P=P, N=N, W=W, F=FLD, names=list(JB)), open(C.WORK/f"fld_{opt['n']}{'_'+var if len(opt.get('ab', 'AB')) > 1 else ''}.pkl", 'wb')) if 'dump' in opt else None; continue
    for (c, _), u, t in zip(JB.items(), U, TG):
        uh = np.einsum('ma,max->mx', Nh, u[g.con[ih]]); fs_ = (KB*W[hb]*((t[hb]-uh)*d[hb]).sum(1))[:, None]*d[hb] if var == 'A' else np.zeros((1, 3)); Fsp = fs_.sum(0); u0 = np.einsum('ma,max->mx', N0, u[g.con[i0]]); f0 = (KE*W[e0])[:, None]*(t[e0]-u0); T0 = float(((P[e0, 2]-Z)*f0[:, 0]-(P[e0, 0]-X)*f0[:, 2]).sum())
        S = np.zeros(g.cov.shape+(6,), np.float32); S[cS] = g.stress(u, cS); g.skin, g.cov = skin0, cov0; r = Q.hot(g, S, (0, 1, 0), ex); nb = lambda x: (np.abs(x[:, 1]-(pY[0]+pY[1])/2) < 28); r2 = dict(r) if NH else Q.hot(g, S, (0, 1, 0), al, only=nb)
        r['띠마다 층 사이'] = {f'{a:.0f}': Q.hot(g, S, (0, 1, 0), lambda x: (np.hypot(x[:, 0]-X, x[:, 2]-Z) < 11.2) & ((x[:, 1] < pY[0]) | (x[:, 1] > pY[1])), only=lambda x: (x[:, 1] >= a) & (x[:, 1] < a+10)) for a in np.arange(ya, yb-9, 10)}; print('  띠마다 층 사이', {k: b['층 사이']['안전율'] for k, b in r['띠마다 층 사이'].items()})
        r['조각 맞댄 면 접착'] = joint_s(u); print('  맞댄 면', r['조각 맞댄 면 접착'])
        Fh = np.array(LD[c]['허브힘N']); r.update(주머니둘레=r2, 접착=glue_s(S), 하중=LD[c], 스파로바로N=np.round(-Fsp, 1).tolist(), 접착에서날개PLA로N=np.round(Fh+Fsp, 1).tolist(), 날개PLA로비틀림Nm=LD[c]['스파둘레모멘트Nm'][1], 안쪽끝반력비틀림Nm=round(T0/1e3, 2), 변위mm=round(float(np.abs(u).max()), 2)); R[f'{var}: {c}'] = r; print(var, c, {a: (r[a]['안전율'], r[a]['자리']) for a in ('층 안', '층 사이')}, '주머니', {a: (b['안전율'], b['자리']) for a, b in r2.items()}, '접착', r['접착']['안전율'], '힘', LD[c]['허브힘N'], '→스파', r['스파로바로N'], '→PLA', r['접착에서날개PLA로N'], 'Nm', r['날개PLA로비틀림Nm'], T0/1e3)
if 'save' in opt: pickle.dump(dict(names=list(JB), U=SV, g=dict(lo=g.lo, h=g.h, D=g.D, ck=g.ck, con=g.con, cx=g.cx)), open(C.WORK/f"pocket_{opt['save']}.pkl", 'wb'))
if 'fs' in opt or 'uonly' in opt: sys.exit()
mi = {v: {a: min((r[a]['안전율'], c) for c, r in R.items() if c[0] == v) for a in ('층 안', '층 사이', '접착')} | {'주머니둘레 '+a: min((r['주머니둘레'][a]['안전율'], c) for c, r in R.items() if c[0] == v) for a in ('층 안', '층 사이')} for v in sorted({c[0] for c in R})}
print('맞댄 면 가장 낮은 셋', {(y0, R_): sorted((r['조각 맞댄 면 접착'][y0][R_]['안전율'], c[:40], r['조각 맞댄 면 접착'][y0][R_]['자리']) for c, r in R.items())[:3] for y0 in JT for R_ in ('판정', 'TCD s0 5', 'TCD s0 10', 'TCD s0 15', 'R2.0')}); print(json.dumps(mi, ensure_ascii=False, indent=1)); f = C.WORK/f"pocket_{opt.get('n', 'a')}_{h}.json"; f.write_text(json.dumps(C.clean(dict(뜻=__doc__, made=datetime.datetime.now().isoformat(timespec='seconds'), 입력=dict(채움=FSRC, 형상git=L.P['git'], 칸=h, y=[ya, yb]), 재료비_해석나누기Gcode=dict(전체=round(used/real, 3), **mat), 최저=mi, 경우=R)), ensure_ascii=False, indent=1), encoding='utf8')

if EL: np.savez_compressed(C.WORK/f"edge_{opt.get('n', 'a')}.npz", names=np.array(list(R)), **{f'e_{y0}': TE[y0][0] for y0 in EL}, **{f'n_{y0}': np.array(v) for y0, v in EL.items()})
