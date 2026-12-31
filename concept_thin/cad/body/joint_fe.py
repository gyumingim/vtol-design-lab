"""몸통 B1+B2, 윗덮개 CF·CR, 빠른 뚜껑 HB·HA 를 한꺼번에 푼 얇은 판 풀이 (요소와 두께 재기는 skin_fe.py) -> out/joint_H.json
  GB=2.8 python ../runjob.py 13 joint_fe.py 칸mm [이름] ['{"add": [[x0,x1,|y|0,|y|1,두께]...], "use": {"HA":"HA_v10"}}']
이음: 덮개 나사 17 + 뚜껑 나사 2 는 옮김과 돌림을 함께 이음. 겹친 턱과 혀는 한쪽으로만 미는 접촉 (틈 0, 마찰 없음). 잡음: 옆판 밑변 (x -34~25, 166~334), 알루미늄 L 발 밑면 (볼트 x ±12), 뿌리 리브 (x 196~274) 는 위 턱과 밑 껍질을 위아래로만, 꼬리 끝은 B3 가 위아래·좌우.
두께: CAD 보다 0.10 얇게 (슬라이서가 낸 플라스틱을 재면 1.01 -> 0.91, 1.52 -> 1.41). 하중: out/pressure.json 의 압력 (x1.0), 안쪽 압력은 구멍 자리 압력의 가장 높은 값과 덮개 둘레 평균 가운데 나쁜 쪽. Cp 1 고른 값은 참고.
세기는 가정: 당김 20, 층 사이 11.4 MPa. 응력 = 겉면 4 mm2 (2.0 mm 네모 넓이) 평균, 나사 둘레 6.5 뺌"""
import sys, skin_fe as K; from skin_fe import *; from pypardiso import PyPardisoSolver
h = float(sys.argv[1]); name = sys.argv[2] if len(sys.argv) > 2 else ''; OPT = json.loads(sys.argv[3]) if len(sys.argv) > 3 else {}; PART = ['B12', 'CF', 'CR', 'HB', 'HA']; t0 = time.time(); CUT = OPT.get('cut', .10)
say = lambda *a: print(*a, f'{time.time()-t0:.0f}s', flush=True)
def mesh(n):
    use = OPT.get('use', {}).get(n); K.part = lambda q: load('B1')+load('B2') if q == 'B12' else load(use or q); hh = OPT.get('hh', {}).get(n, h); f = OUT/f'_skin15_{n}{use or ""}_{hh:g}_{K.part(n).volume():.2f}.npz'
    if n in ('HA', 'HB') and use and OPT.get('lids'): K.RIB[n] = tuple(sorted({(float(q[0]), 1) for q in OPT['lids'][n]['ribs']} | ({(-12., 1), (12., 1)} if n == 'HB' else set())))
    if not f.exists(): np.savez(f, **dict(zip('VTtgns', grid(n, hh))))
    z = np.load(f); return [z[k] for k in 'VTtgn']+[int(z['s'])]
M = [mesh(n) for n in PART]; say('그물', [(n, len(m[0]), len(m[1])) for n, m in zip(PART, M)]); o = np.cumsum([0]+[len(m[0]) for m in M]); V = np.concatenate([m[0] for m in M]); T = np.concatenate([m[1]+a for m, a in zip(M, o)]); th = np.concatenate([m[2] for m in M]); g = np.concatenate([m[3] for m in M]); Tn = np.concatenate([m[4] for m in M]); pn = np.repeat(np.arange(5), [len(m[0]) for m in M]); pe = np.repeat(np.arange(5), [len(m[1]) for m in M]); skin = np.concatenate([np.arange(len(m[1])) < m[5] for m in M]); nn = len(V); c = V[T].mean(1); top = c[:, 2] > 66
for x0, x1, y0, y1, t in OPT.get('add', []): k = (pe == 0) & skin & top & (c[:, 0] > x0) & (c[:, 0] < x1) & (np.abs(c[:, 1]) > y0) & (np.abs(c[:, 1]) < y1) & (th < t); print('  두껍게', (x0, x1, y0, y1, t)); th[k] = t; OPT.setdefault('add_g', []).append(round(float((sum(np.linalg.norm(np.cross(V[q[1]]-V[q[0]], V[q[2]]-V[q[0]]))/2*(t-1.01) for q in T[k]))*RHO), 2))
SL = np.zeros(len(T), bool)      # slit: 얇은 목이 이미 끊어졌다고 봄 [[부품, x0, x1, y0, y1, z0, z1], ...]. 가운데가 그 안에 든 세모는 힘을 안 받음
for n_, *b_ in OPT.get('slit', []): k = (pe == PART.index(n_)) & (np.abs(c-np.array([b_[0]+b_[1], b_[2]+b_[3], b_[4]+b_[5]])/2) < np.array([b_[1]-b_[0], b_[3]-b_[2], b_[5]-b_[4]])/2).all(1); print('  끊은 자리', n_, b_, int(k.sum()), '칸, x', c[k, 0].min().round(1), c[k, 0].max().round(1), 'y', c[k, 1].min().round(1), c[k, 1].max().round(1), '두께', th[k].min().round(2)); SL |= k
NL = bool(OPT.get('nolids')); S = Shell(V, T, np.where((NL & (pe >= 3)) | SL, .02, np.maximum(th-CUT, .25))); q0 = .5*1.225*(100/3.6)**2*1e-6; up = V[:, 2] > 66
# 나사
sc = [(s.x, s.y, s.z, 1 if s.x < BO.S2 else 2, (0,)) for s in BO.bodyscrews()]; a = BO.hb_screw(); b = BO.ha_screw(); sc += [] if NL else [(a.x, a.y, a.z, 3, (1,)), (b.x, b.y, b.z, 4, (2,))]; I, J, W_ = [], [], []; info = []; SCF = []
def row(ix, w, k): I.append(np.repeat(ix, len(ix))); J.append(np.tile(ix, len(ix))); W_.append(k*np.outer(w, w).ravel())
eps = np.zeros((3, 3, 3)); eps[0, 1, 2] = eps[1, 2, 0] = eps[2, 0, 1] = 1; eps[0, 2, 1] = eps[2, 1, 0] = eps[1, 0, 2] = -1
KL = lambda x: float(OPT.get('kl', {}).get(f'{x:g}', KS(x)))      # 옆 (x, y) 만 따로. 0 = 구멍 틈 0.2 안에서 미끄러지는 나사
KS = lambda x: float(OPT.get('ks', {}).get(f'{x:g}', 2e3))      # 나사 하나의 무르기 N/mm. 기본 2000, x 마다 바꿀 수 있음 (감사 2026-12-31: 꼬리 나사 334 의 인쇄된 컵은 약 160)
for x, y, z, pc, pr_ in sc:
    d = np.hypot(V[:, 0]-x, V[:, 1]-y); A = np.flatnonzero((pn == pc) & up & (d < max(5., 1.6*h)) & (Tn > 0)); B = np.flatnonzero(np.isin(pn, pr_) & up & (Tn > 0) & (d < 14)); B = B[np.argsort(d[B])[:max(6, len(A))]]; r = V[A]-V[B].mean(0); SCF.append((x, y, A, B, r)); info.append((len(A), len(B), round(float(d[B].max()), 1)))
    for i, ri in zip(A, r):
        for t in range(3): row(np.r_[6*i+t, 6*B+t, *(6*B+3+m for m in range(3))], np.r_[1., -np.ones(len(B))/len(B), *(-np.ones(len(B))/len(B)*float(eps[t, m]@ri) for m in range(3))], (KS(x) if t == 2 else KL(x))/len(A))
print('  나사 (덮개 점, 몸통 점, 먼 거리)', info)
# 잡음
b0 = pn == 0; lo_ = b0 & (V[:, 2] < 66); ay = np.abs(V[:, 1]); keel = lo_ & (((np.abs(ay-YP) < max(1.6, h*.55)) & (V[:, 0] < 291) & ((V[:, 0] > 166) | ((V[:, 0] > -34) & (V[:, 0] < 27) & ('keel_seat' in BO.B)))) | ((ay > 26.5) & (ay < 38.) & np.any([(V[:, 0] > float(k)-BO.P['legs']['bolt']['foot']['front'].get(k, 12.)) & (V[:, 0] < float(k)+12) for k in BO.P['legs']['bolt']['feet']], 0)))      # 옆판은 앞턱 (x -34~25, keel_seat) 과 x 166~291 에서만 껍질에 붙음 (291 뒤는 1~3.4 mm 떠 있음, 검사 담당도 잼. 전에는 334 까지로 잘못 둠) (그 사이는 3 mm 떠 있음). 볼트 넷 자리는 알루미늄 L 발 (24 × 9 mm) 이 풀로 붙음 (2026-12-31, 전에는 블록 B8)
rib = b0 & (V[:, 0] > 196) & (V[:, 0] < 274.5) & ~keel & ((up & (Tn == 0) & (np.abs(ay-103.4) < 2)) | (~up & (np.abs(ay-103.4) < max(1.6, h*.55))));      # 카본 리브 (x 196 부터) 는 위에서는 14 mm 턱의 옆면에, 밑에서는 그 자리 껍질에 풀로 붙음
print('  잡은 점: 옆판·발', int(keel.sum()), '리브 위', int((rib & up).sum()), '밑', int((rib & ~up).sum())); tail = b0 & (V[:, 0] > 373) & (np.abs(V[:, 1]) < 40) & ~keel; kd = np.zeros(6*nn); kd[(6*np.flatnonzero(keel)[:, None]+np.arange(3)).ravel()] = 1e5
if NL: kd[6*np.flatnonzero(pn >= 3)[:, None]+np.arange(6)] = 1.      # nolids: 뚜껑 두 개를 뗀 것 (뚜껑은 힘을 안 받는 껍데기로 남김)
PV = []      # pivot: 리브가 스파 (x 207) 둘레로 자유롭게 돈다고 봄 (스파 구멍에 풀이 없을 때). 기본은 안 도는 것
if OPT.get('pivot'):
    for s_ in (1, -1): i_ = np.flatnonzero(rib & (V[:, 1]*s_ > 0)); r_v = V[i_, 0]-207.; PV.append((6*i_+2, 1e5*(np.eye(len(i_))-np.outer(r_v, r_v)/(r_v@r_v))))
else:
    for a in OPT.get('ribdof', [2]): kd[6*np.flatnonzero(rib)+a] = 1e5
kd[(6*np.flatnonzero(tail)[:, None]+[1, 2]).ravel()] = 1e5
# 접촉: 덮개 점 i 와 바로 밑/위 받는 쪽 판
CP = []; near = {}; from scipy.spatial import cKDTree
def pair(n, rs):
    for r in rs:
        rn = 0 if r in ('B1', 'B2') else PART.index(r); ry = Slab(load(OPT.get('use', {}).get(r) or r)); idx = np.flatnonzero((pn == rn) & (Tn > 0) & up); tr = cKDTree(V[idx])
        for i in np.flatnonzero((pn == PART.index(n)) & (Tn > 0) & up & (g[:, 2] > .3)):
            if any(np.hypot(V[i, 0]-q[0], V[i, 1]-q[1]) < 5.5 for q in sc): continue
            s = 0
            for a, b in ry.walls(tuple(V[i]+3*g[i]), tuple(-g[i])):
                if 0 < a-(3+Tn[i]-HALF(Tn[i])) < .7: s = 1       # 받는 쪽이 밑: 덮개가 더 못 내려감
                elif 0 < (3-HALF(Tn[i]))-b < .7: s = -1
            if s: d, k = tr.query(V[i], 4); k = k[d < 2.2*h+1]; d = d[d < 2.2*h+1]; (len(k) >= 2) and CP.append((i, idx[k], (1/(d+.1))/(1/(d+.1)).sum(), s))
for n, rs in (('CF', ['B1']), ('CR', ['B2', 'CF']), ('HB', ['CF', 'CR']), ('HA', ['CR', 'CF', 'B2']))[:2 if NL else 4]: a = len(CP); pair(n, rs); print('  접촉 후보', n, len(CP)-a)
# 덮개 받침살과 옆판 윗변: 틈 (rest.gap 과 그 자리 실제 높이) 만큼 내려오면 닿음. 옆판은 안 휜다고 봄
GAP = np.zeros(len(CP)); r_ = BO.B.get('rest'); nk = 0
if r_:
    m = np.flatnonzero(np.isin(pn, (1, 2)) & (np.abs(np.abs(V[:, 1])-r_['y']) < .4) & (Tn == 0)); m = np.intersect1d(m, np.unique(T)); zt = np.interp(V[m, 0], *BO._kt.T); k = (V[m, 2]-zt < 1.6) & (V[m, 0] > 0) & (V[m, 0] < 264); CP += [(i, np.zeros(0, int), np.zeros(0), 1) for i in m[k]]; GAP = np.r_[GAP, np.maximum(V[m, 2]-zt, .3)[k]]; nk = int(k.sum()); print('  옆판에 닿을 점', nk, '틈', np.percentile(GAP[-nk:], [0, 50, 100]).round(2) if nk else '')
G_ = sp.csr_matrix((np.concatenate([[s, *(-s*w)] for _, _, w, s in CP]), (np.repeat(np.arange(len(CP)), [1+len(k) for _, k, _, _ in CP]), np.concatenate([[6*i+2, *(6*k+2)] for i, k, _, _ in CP]))), (len(CP), 6*nn)); nc = len(CP)
CN = sp.csc_matrix((np.concatenate(W_), (np.concatenate(I), np.concatenate(J))), S.K.shape); A = S.K+CN+sp.diags(kd+1e-6)
for d_, k_ in PV: A = A+sp.csc_matrix((k_.ravel(), (np.repeat(d_, len(d_)), np.tile(d_, len(d_)))), A.shape)
A = sp.triu((A+A.T)*.5, format='csr'); A.sort_indices(); del I, J, W_; S.K = None; lu = PyPardisoSolver(mtype=2); lu.factorize(A); say('분해', A.shape[0]); X_ = lambda b: lu.solve(A, np.asfortranarray(b))
C = np.zeros((nc, nc)); Gd = G_.T.tocsc()
for a in range(0, nc, 64): C[:, a:a+64] = G_@X_(Gd[:, a:a+64].toarray())
from scipy.optimize import nnls; from scipy.linalg import cholesky, solve_triangular; C = (C+C.T)/2; L = cholesky(C+1e-4*np.eye(nc), lower=True); say('접촉 무름', nc)
def solve(f): U = X_(f.ravel()[:, None])[:, 0]; q = nnls(L.T, solve_triangular(L, -(G_@U+GAP), lower=True), maxiter=30*nc)[0]; U = X_((f.ravel()+G_.T@q)[:, None])[:, 0]; solve.q = q; return U, int((q > 0).sum()), int((G_@U+GAP < -2e-4*np.maximum(q, 1)-1e-5).sum())
# 응력
D = S.D; S.M = np.zeros((len(T), 2, 3, 18))
for e, (ed, Q, B, Bb) in enumerate(S.d): S.M[e, 0] = D@B@Q[S.im]; S.M[e, 1] = D@Bb@Q[S.ib]*S.th[e]/2
ed = np.array([d[0] for d in S.d]); S.d = None; p = cKDTree(c).query_ball_point(c, 1.13); a, b = np.repeat(np.arange(len(p)), [len(q) for q in p]), np.concatenate(p).astype(int); m = ((S.n[a]*S.n[b]).sum(1) > .8) & (pe[a] == pe[b]); w = sp.csr_matrix((S.A[b][m], (a[m], b[m])), (len(p),)*2); w = sp.diags(1/np.asarray(w.sum(1)).ravel())@w
far = ~((np.hypot(c[:, None, 0]-np.array([q[0] for q in sc]), c[:, None, 1]-np.array([q[1] for q in sc])) < 6.5).any(1) & top); far &= ~((pe == 0) & (np.hypot(c[:, 0]-0, c[:, 1]-0) < 0)); pr = lambda z: np.stack([((z[..., 0]+z[..., 1])/2+np.hypot((z[..., 0]-z[..., 1])/2, z[..., 2])).max(1), z[..., 0].max(1)], 1)
far &= ~SL
screwN = lambda U: [[round(float(x)), round(float(y)), *(-np.array([KL(x), KL(x), KS(x)])/len(A)*(U[A, :3]-U[B, :3].mean(0)-np.cross(U[B, 3:].mean(0), r)).sum(0)).round(1).tolist()] for x, y, A, B, r in SCF]      # 나사마다 덮개를 미는 힘 x, y, z (N)
GR = [('B1', (pe == 0) & (c[:, 0] < BO.S2)), ('B2', (pe == 0) & (c[:, 0] >= BO.S2)), *((n, pe == i) for i, n in enumerate(PART) if i)]; RES = {}; KP = {}; big = S.A > .05*h*h      # 칸 하나는 넓이가 0.05 h2 보다 작은 찌그러진 세모 (옆 모서리의 칼날 자리, 두께도 30 mm 로 잘못 잼) 는 뺌. 2 mm 평균에는 넣음
def put(nm, f):
    U, it, bad = solve(f); q = np.einsum('ekij,ej->eki', S.M, U[ed]); sf = np.stack([q[:, 0]+q[:, 1], q[:, 0]-q[:, 1]], 1); ce = pr(sf); av = pr((w@sf.reshape(len(sf), 6)).reshape(-1, 2, 3)); o = {}
    for n, b in GR:
        k = b & far; r = (av/[20., 11.4])*k[:, None]; i, j = np.unravel_index(r.argmax(), r.shape); r2 = r.max(1)*(np.linalg.norm(c-c[i], axis=1) > 20); i2 = int(r2.argmax()); u = np.linalg.norm(U.reshape(-1, 6)[np.unique(T[b]), :3], axis=1).max(); o[n] = dict(SF=round(float(1/r[i, j]), 2), how=('당김', '층 사이')[j], at=c[i].round(0).tolist(), t=round(float(th[i]), 2), 칸하나=round(float(1/((ce/[20., 11.4])*(k & big)[:, None]).max()), 2), 칸자리=c[int(((ce/[20., 11.4])*(k & big)[:, None]).max(1).argmax())].round(0).tolist(), 둘째=[round(float(1/r2[i2]), 2), c[i2].round(0).tolist()], move=round(float(u), 2))
    if OPT.get('save') and nm.startswith('실제') and '위 돌풍' in nm and '안 높음' in nm: np.savez(OUT/f'_glob_{name}.npz', U=U, V=V, T=T, th=th, Tn=Tn, pn=pn, pe=pe, skin=skin, fc=G_.T@solve.q-CN@U, rib=rib, sf=sf, av=av, f=f.ravel(), kr=np.r_[0., kd[6*np.arange(nn)+2]*U[2::6]], piv=[bool(PV)])      # 잘라 낸 자리 풀이 (sub_fe.py) 의 끝 변위
    if any(k in nm for k in OPT.get('keep', [])): j = pn == 2; KP[nm] = np.stack([a_.reshape(-1, 6)[j] for a_ in (U, G_.T@solve.q-CN@U, f.ravel())]).astype(np.float32)      # 뒤덮개 (CR) 점의 옮김, 닿는 힘과 나사 힘, 건 힘: strip_fe.py 가 씀
    RES[nm] = dict(o, 나사힘=screwN(U.reshape(-1, 6)), 닿은_점=it, 안_맞음=bad); say(nm, '|', ' | '.join(f"{n} {v['SF']} {v['how']} {[int(a) for a in v['at']]} t{v['t']} (칸 {v['칸하나']} {[int(a) for a in v['칸자리']]}, 둘째 {v['둘째']}, {v['move']} mm)" for n, v in o.items()), '|', it, bad); return o
out = np.sign((S.n*g[T].mean(1)).sum(1))[:, None]*S.n; dep = -F(c)-th/2; ex = skin & (dep < .7)      # ex = 바람에 닿는 겉 (덮개 밑의 턱과 혀는 뺌)
def pload(p): f = np.zeros((nn, 6)); [np.add.at(f[:, :3], T[:, a], out*(S.A*p*ex)[:, None]*q0/3) for a in range(3)]; return f
PR = json.load(open(OUT/'pressure.json', encoding='utf8')); from scipy.interpolate import RegularGridInterpolator as RG
if __name__ == '__main__':
    print('  덮개 넓이 mm2', [round(float((S.A*out[:, 2]*ex*(pe == i)).sum())) for i in range(1, 5)]); from scipy.optimize import brentq; xe = np.arange(-30, 330, 10.)
    RING = OPT.get('ring', 530.); EX = [tuple(q) for q in OPT.get('ex', [])]      # EX = 더 뚫는 곳 [넓이, 바깥 Cp]
    def inside(vent, seam):      # 안쪽 Cp. 바람은 앞 고리 295 mm2 로 들어와 등줄기 끝의 관 둘레 고리 (RING mm2) 로 나감 (배 구멍은 막음). 높음 = 앞 1.0, 끝 +0.1, 새는 곳 없음. 낮음 = 앞 0.2, 끝 0, 덮개 틈 220 mm2 로도 샘 (끝의 압력과 틈은 가정). 옛 모양 (oldvent) 은 배 구멍 347 mm2
        L = ([(295, 1.), (347, vent)], [(295, .2), (347, vent), (220, seam)]) if OPT.get('oldvent') else ([(295, 1.), (RING, .1), *EX], [(295, .2), (RING, 0.), (220, seam), *EX])
        fl = lambda ci, L: sum(a*np.sign(p-ci)*abs(p-ci)**.5 for a, p in L); return [brentq(fl, -8, 2, args=(l,)) for l in L]
    nm0 = ''
    for mode, cs in ([] if NL else PR['cases'].items()):
        for k, q in cs.items():
            if OPT.get('fast') and not k.startswith('위'): continue
            ft, fb = (RG((PR['y'], PR['x']), np.array(q[a]), bounds_error=False, fill_value=None) for a in ('top', 'bot')); at = lambda f, x, y: f(np.c_[np.clip(np.abs(y), 40, 100), np.clip(x, -40, 390)]); hi, lo = inside(float(at(fb, -22.5, 17)[0]), float(np.mean(at(ft, xe, np.full(len(xe), 88.))))); edge = np.clip((c[:, 2]-56)/20, 0, 1); cp = (at(ft, c[:, 0], c[:, 1])*edge+at(fb, c[:, 0], c[:, 1])*(1-edge))*(1.1 if mode[0] == '실' else 1.)
            if nm0 != k+mode: nm0 = k+mode; b = c[:, 0] < 390; print(f'  {mode[:4]} {k}: 겉 압력이 몸통 (y 110 안쪽) 을 드는 힘 {-(S.A*cp*ex*out[:, 2])[b].sum()*q0:.1f} N')
            for nm, ci in (('안 높음', hi), ('안 낮음', lo), *([('안 -0.4', -.4)] if OPT.get('slot') else [])): f = pload(ci-cp); t = f'{mode[:4].strip(", ")} | {k}, 받음각 {q["alpha"]}, {nm} Cp {ci:.2f}'; put(t, f); RES[t]['덮개를 드는 힘 N'] = [round(float(f[pn == i, 2].sum()), 1) for i in range(1, 5)]
    put('참고: 고른 Cp 1 빨림', pload(np.ones(len(T)))); put('참고: 고른 Cp 1 눌림', pload(-np.ones(len(T))))
    gz = np.zeros((nn, 6)); [np.add.at(gz[:, 2], T[:, a], -S.A*th*1.24e-6*9.81*7.5/3) for a in range(3)]
    for x, y, w_, m_ in ((142.8, 58, 30, .100), (246, -56.5, 16, .035), (246, 57, 10, .020)): k = np.flatnonzero(b0 & (np.abs(V[:, 0]-x) < w_) & (np.abs(V[:, 1]-y) < 18) & ~up); gz[k, 2] -= m_*9.81*7.5/len(k)
    put('착지 7.5 g', gz)
    if not OPT.get('fast'):      # 얼린 뒤 안장이 x 328 앞 받침으로 배를 미는 힘 (Z1_p100: 바닥 0.4 에서 가장 센 463 N, 다른 쪽 27 N). 볼트가 당기는 힘은 발로 바로 가서 껍질을 안 지남
        for s_ in (1, -1):
            f = gz.copy()
            for sg, P_ in ((s_, 463.), (-s_, 27.)): k = np.flatnonzero(b0 & ~up & (Tn > 0) & (V[:, 0] > 305.5) & (V[:, 0] < 332) & (V[:, 1]*sg > 27.) & (V[:, 1]*sg < 36.)); assert len(k); f[k, :3] -= P_*g[k].mean(0)/np.linalg.norm(g[k].mean(0))/len(k)
            put(f"착지 7.5 g + 뒤 안장이 463 N 으로 밈 ({'오른' if s_ > 0 else '왼'}쪽)", f)
    for pi, pts in () if NL else ((3, ((148, 13), (148, -13), (72, 13), (135, 0), (0, 14))), (4, ((184, -78), (152, -78), (152, -46), (192, -70), (184, -54), (168, -46)))):
        for x, y in pts:
            k = np.flatnonzero((pn == pi) & (Tn > 0) & (np.hypot(V[:, 0]-x, V[:, 1]-y) < 7) & ((V[:, 0] < BO.S2) == (pi == 3))); f = np.zeros((nn, 6)); f[k, :3] = -10*g[k].mean(0)/len(k); put(f'손가락 1 kg {PART[pi]} ({x}, {y})', f)
    if OPT.get('press'):      # 덮개를 바로 누름 (뚜껑은 닫힘): 18 x 16 mm 바둑판, 겉에 드러난 자리만. 그리고 뚜껑 나사를 육각 렌치로 10 N (가정) 누름
        e_ = ex & (dep < .7) & top; wa = np.zeros(nn); [np.add.at(wa, T[e_][:, a], S.A[e_]/3) for a in range(3)]      # 손가락은 그 자리에 드러난 모든 부품을 넓이만큼 나눠 누름 (이음 위에서는 두 부품을 함께)
        if NL: wa[pn >= 3] = 0
        PT = [(x, y) for x in np.arange(-32, 341, 18.) for y in np.arange(-96, 97, 16.)]+([(x, y) for x, y in ((147, 31), (147, -31), (129, 31), (129, -31), (147, -47), (129, -47), (21, 31), (21, -31), (189, 31), (189, -31), (189, -49), (189, 47), (153, -31), (153, 31), (171, -31), (207, -49), (147, -64), (147, -80), (75, 31), (75, -31))] if NL else [])
        if NL: PT = [q for q in PT if (q[0] < 162 and abs(q[1]) < 60) or (140 < q[0] < 240 and -96 < q[1] < 60)]
        for x, y in PT:
            if 1:
                k = np.flatnonzero((wa > 0) & (np.hypot(V[:, 0]-x, V[:, 1]-y) < 7)); on = [i for i in range(1, 5) if wa[k][pn[k] == i].sum() > 12]
                if not on or wa[k].sum() < 60: continue
                m_ = (g[k]*wa[k][:, None]).sum(0); f = np.zeros((nn, 6)); f[k, :3] = -10*m_/np.linalg.norm(m_)*(wa[k]/wa[k].sum())[:, None]; put(f'누름 1 kg {"+".join(PART[i] for i in on)} ({x:g}, {y:g})', f)
        for pi, s_ in () if NL else ((3, BO.hb_screw()), (4, BO.ha_screw())): k = np.flatnonzero((pn == pi) & (Tn > 0) & up & (np.hypot(V[:, 0]-s_.x, V[:, 1]-s_.y) < 5)); f = np.zeros((nn, 6)); f[k, :3] = -10*g[k].mean(0)/len(k); put(f'나사 조일 때 10 N {PART[pi]}', f)
    if KP: j = pn == 2; np.savez(OUT/f'_glob_{name}_CR.npz', V=V[j], Tn=Tn[j], g=g[j], names=np.array(list(KP)), D=np.stack(list(KP.values())))
    json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), h=h, opt=OPT, cad_g={n: round(K.part(n).volume()*RHO, 2) for n in PART if n not in OPT.get('use', {})}, res=RES), open(OUT/f'joint_{name or format(h, "g")}.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
