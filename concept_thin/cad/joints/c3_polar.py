"""C3 스파 구멍을 원통 격자로 푼 것: 격자 면이 구멍 벽, 풀 (진짜 두께), y 411 면에 정확히 놓임. 살의 굳기와 응력은 G-code 의 채워진 비율로 셈 (감사 담당 seatc.py 와 같은 규칙).
python c3_polar.py seat|glued|inner h 이름 I파일 O파일 [bore=입구 반지름 늘림,길이,꼴]   -> out/c3p_<이름>.json
seat  = 바깥 스파 (y 411). 관은 보, 구멍을 누르기만 함 (마찰·구멍 풀·y 411 면 풀 없음), 틈 0~0.2
glue=398 이면 y 398 밖은 풀 없음 (glued: 풀 칸을 뺌, seat: 안쪽 틈 0, 밖은 틈 0.05/0.15 + 나팔). y0= 안쪽 끝, own= 살을 보는 시작, yf= 고운 칸 시작, tubefix=1 관 안쪽 끝을 잡음
glued = 바깥 스파가 구멍 전체에 붙어 있음 (풀 0.15 와 나팔 몫, 관 16/14 를 고른 굳기 55 GPa 로). y 411 면 풀 없음, 관 안쪽 끝 (y 368) 은 놓아 줌 (나쁜 쪽)
inner = 안쪽 스파 고리 (x 207, y 382~411). 268 N 을 cos 꼴로 위 또는 아래, 길이에 고르게 / 한쪽 끝으로 몰리게 (세모)
bush=y0,E[,벽]: y0~411 의 구멍을 넓혀 (반지름 R0+벽+0.15) 관 조각 (벽 0.85) 을 풀 0.15 로 붙임. 벽은 G-code 를 벽 두께만큼 밖으로 옮겨 읽음 (아직 안 자른 모양이라 가정). free=1|-1: 부시 풀이 다 떨어져 그쪽 반만 눌림을 전함
coax=1: 부시 풀이 다 떨어져 부시가 관과 함께 도는 나쁜 경우: 부시를 빼고 넓힌 구멍을 바로 누름, 관 휨 굳기에 부시 몫을 더함 (둘은 미끄러짐)
thin=y0,y1,벽: 그 사이 부시 둘레는 벽만 꽉, 바깥 3.6 까지는 속 채움 15 %
ring=두께[,y0,y1]: 부시 둘레 (안쪽 끝에서는 y0 부터) 살을 꽉 채움. cr=깊이,길이: 부시 안쪽 끝 둘레 구멍을 제곱 꼴로 벌림 (틈으로만 셈)
real=1: 부시 구멍이 이미 그려진 판이라 벽을 옮기지 않음
lip=길이,끝두께,뿌리두께: 구멍 둘레 살을 바깥에서 깎아 얇은 입술. step=y,깊이: y 밖은 구멍이 깊이만큼 넓음 (말랑한 채움, 힘 0)
c2=C2_R: y 355 안쪽에 C2 의 진짜 층 파일을 잇댐 (안 쓰면 y0 면이 못 박힌 벽이라 턱의 층 당김이 부풀거나 줄어듦). cone=1: 관이 닿지 않는 좁아지는 자리 (y0-1 ~ y0) 에는 누름을 주지 않음
fine=a,b: 그 사이 y 칸을 h 로 곱게 (턱 둘레. 예전 풀이는 여기가 2.5 mm 칸이었음). end=410: 부시 바깥 끝이 y 410 이라 그 밖은 안 눌림
c2h: C2 안쪽 끝 (y 293~331) 의 살. 아랫면 Ø2.5 구멍 두 개를 뚫은 것 (hole=1) 과 안 뚫은 것 (hole=0) 에 관이 F N 으로 위·아래로 누름, y 301~321 고르게 / 안쪽 끝 / 바깥 끝으로 몰리게. shp=tri 는 안쪽 끝이 가장 센 세모 (진짜 힘 꼴: 첫 5 mm 에 44 %). I파일 = C2, O파일 = C3I
평균: 공 = 부피 8 mm3 인 공 (감사와 같음, 가장자리에서 잘림), 상자 = 살 안에 다 들어간 2 x 2 x 2"""
import sys; sys.path.insert(0, 'C:/Users/a3162/vtol_cad/joints_pylib')      # 노트북에만 있는 pyamg
import time, json, itertools, datetime, numpy as np, scipy.sparse as sp, pyamg
from scipy.ndimage import label; from scipy.spatial import cKDTree; from scipy.optimize import nnls; from scipy.linalg import cholesky, solve_triangular
A = [a for a in sys.argv[1:] if '=' not in a]; kv = dict(a.split('=', 1) for a in sys.argv[1:] if '=' in a); WH, h, NM, FI, FO = A[0], float(A[1]), A[2], A[3], A[4]; t0 = time.time()
OUTER = WH != 'inner'; TUBE = WH == 'glued'; OX = (lambda y: 230+52*(y-301)/603) if OUTER else (lambda y: 207+0*y); OZ = (lambda y: 74-1.7*(y-301)/603) if OUTER else (lambda y: 73.5+0*y); R0 = 8.15 if OUTER else 10.2; C2H = WH == 'c2h'; Y1 = 331. if C2H else 411.; Y0 = float(kv.get('y0', 368. if OUTER else 362.)); GY = float(kv.get('glue', 411.)); OY = float(kv.get('own', 394. if OUTER else 380.)); RM = 28.; BU = [float(v) for v in kv['bush'].split(',')] if 'bush' in kv else None; YB, EB = (BU[0], BU[1]) if BU else (999., 0.); BT = BU[2] if BU and len(BU) > 2 else .85; RB = R0+BT+.15 if BU else R0; FR = int(kv.get('free', 0)); LIP = [float(v) for v in kv['lip'].split(',')] if 'lip' in kv else None; STP = [float(v) for v in kv['step'].split(',')] if 'step' in kv else None; EG = 3000.; ET = 55e3
BF, BL, BP = [float(v) for v in kv.get('bore', '0,1,1').split(',')]; prof = lambda y: BF*np.clip((y-Y1+BL)/BL, 0, 1)**BP
def seg(a, b, s): return np.linspace(a, b, max(1, int(round((b-a)/s)))+1)
def grow(a, b, s, q=1.25):      # a 에서 b 까지 s 부터 점점 커지는 칸
    o = [0.]
    while o[-1] < abs(b-a): o.append(o[-1]+s); s = min(s*q, 2.5)
    return a+np.array(o)*(b-a)/o[-1]
re_ = np.unique(np.r_[[7., 7.5, 8.] if TUBE else [], *([np.linspace(R0, R0+BT, 3 if BT < 1.2 else 4)] if BU else []), seg(RB, RB+4.2, h), grow(RB+4.2, RM, h)].round(5)); nt = int(round(2*np.pi*(R0+1)/h/4))*4; th = 2*np.pi*np.arange(nt)/nt; yf = float(kv.get('yf', Y1-12)) if OUTER else 382.; ye = np.unique(np.r_[grow(yf, Y0, h), seg(yf, GY, h) if yf < GY < Y1 else [], seg(GY, Y1, h) if yf < GY < Y1 else seg(yf, Y1, h)].round(5)); ye = np.unique(np.r_[ye[(abs(ye-YB) > .45*h) & (abs(ye-YB-.3) > .45*h)], YB, YB+.3].round(5)) if BU else ye
EN = float(kv.get('end', 999.)); HO = [(230.2, 303.), (231.6, 319.)] if int(kv.get('hole', 0)) else []
if C2H: ye = seg(293., 331., h)
if 'fine' in kv: q = [float(v) for v in kv['fine'].split(',')]; ye = np.unique(np.r_[ye[(ye < q[0]-.4*h) | (ye > q[1]+.4*h)], *[seg(*k_, h) for k_ in ((q[0], YB-1), (YB-1, YB), (YB, YB+.3), (YB+.3, q[1]))]].round(5))
if EN < Y1: ye = np.unique(np.r_[ye[abs(ye-EN) > .45*h], EN].round(5))
nr, ny = len(re_)-1, len(ye)-1; rc, yc = (re_[1:]+re_[:-1])/2, (ye[1:]+ye[:-1])/2
def geo(r, t, y): g = prof(y)*np.clip((RM-r)/(RM-R0), 0, 1)*(r > R0-.01); return OX(y)+(r+g)*np.cos(t), y, OZ(y)+(r+g)*np.sin(t)      # 나팔: 구멍 둘레 마디를 진짜 모양으로 밀어냄
a, b = [np.load(f'out/{q}.npz') for q in (FI, FO)]; lo, HH = a['lo'], a['H']; D = np.concatenate([a['D'], b['D']], 1)
if 'c2' in kv: q = np.load(f"out/{kv['c2']}.npz"); assert np.allclose(q['H'], HH) and np.allclose(q['lo'][[0, 2]], lo[[0, 2]]) and abs(q['lo'][1]+q['D'].shape[1]*HH[1]-lo[1]) < 1e-6; lo = q['lo']; D = np.concatenate([q['D'], D], 1)
CO = BU and 'cone' in kv; ns = 4; sb = (np.arange(ns)+.5)/ns; rho = np.zeros((nr, nt, ny), np.float32)
for si, sj, sk in itertools.product(sb, sb, sb):      # G-code 격자를 칸 안 64 점에서 읽어 평균
    R_, T_, Y_ = np.meshgrid(re_[:-1]+si*np.diff(re_), th+sj*2*np.pi/nt, ye[:-1]+sk*np.diff(ye), indexing='ij'); q = [np.floor((v-l_)/s_).astype(int) for v, l_, s_ in zip(geo(R_-np.where((Y_ > YB) & (Y_ < 403) & (R_ > RB) & (R_ < RB+3.2) & ('real' not in kv), RB-R0, 0.), T_, Y_), lo, HH)]; ok = np.all([(v >= 0) & (v < n) for v, n in zip(q, D.shape)], 0); v = np.zeros(R_.shape, np.float32); v[ok] = D[tuple(k[ok] for k in q)]/200.
    for xh, yh in HO:      # hole=1 아래만 Ø2.5 두 개, hole=2 는 y 319 에 가로 나사 (아래 Ø3.0, 위로 Ø2.5 깊이 4)
        d_ = np.hypot(OX(Y_)+R_*np.cos(T_)-xh, Y_-yh); X3 = yh > 310 and kv['hole'] == '2'; v[(d_ < (1.5 if X3 else 1.25)) & (np.sin(T_) < 0)] = 0.
        if X3: v[(d_ < 1.25) & (np.sin(T_) > 0) & (R_*np.sin(T_) < 12.15)] = 0.
    rho += v/ns**3
del D; rho = np.minimum(rho, 1.)
if 'ring' in kv: q_ = [float(v) for v in kv['ring'].split(',')]; rho[np.ix_((rc > R0) & (rc < RB+q_[0]), np.ones(nt, bool), (yc > (q_[1] if len(q_) > 1 else YB)) & (yc < (q_[2] if len(q_) > 2 else 999)))] = 1.
if 'thin' in kv: q_ = [float(v) for v in kv['thin'].split(',')]; m_ = (yc > q_[0]) & (yc < q_[1]); rho[np.ix_((rc > RB) & (rc < RB+q_[2]), np.ones(nt, bool), m_)] = 1.; k_ = np.ix_((rc > RB+q_[2]) & (rc < RB+3.6), np.ones(nt, bool), m_); rho[k_] = np.minimum(rho[k_], .15)
CR = [float(v) for v in kv.get('cr', '0,1').split(',')];  MAT = np.zeros(rho.shape, np.int8)      # 0 살, 1 풀, 2 관
if TUBE: MAT[rc < 8] = 2; MAT[(rc > 8) & (rc < R0)] = 1

if BU:
    yb_ = yc > YB+.3; MAT[np.ix_((rc > R0) & (rc < R0+BT), np.ones(nt, bool), yb_)] = 3; MAT[np.ix_((rc > R0+BT) & (rc < RB), np.ones(nt, bool), yb_)] = 1
rh = np.where(MAT > 0, 1., rho); rh[(MAT == 1) & (yc > GY)] = 0.; 
if BU:
    rh[np.ix_((rc > R0) & (rc < RB), np.ones(nt, bool), (yc > YB) & ~yb_)] = 0.
    if FR: rh[np.ix_((rc > R0+BT) & (rc < RB), np.sin(th+np.pi/nt)*FR < .4, yb_)] = 0.
    if 'coax' in kv: rh[np.ix_((rc > R0) & (rc < RB), np.ones(nt, bool), yc > YB)] = 0.
if LIP: q_ = np.clip((Y1-yc)/LIP[0], 0, 1); rh[(rc[:, None] > R0+LIP[1]+(LIP[2]-LIP[1])*q_[None]).nonzero()[0], :, (rc[:, None] > R0+LIP[1]+(LIP[2]-LIP[1])*q_[None]).nonzero()[1]] *= np.where(np.broadcast_to(yc > Y1-LIP[0], (nr, ny))[(rc[:, None] > R0+LIP[1]+(LIP[2]-LIP[1])*q_[None])], 0., 1.)[:, None]
if STP: rh[np.ix_((rc > R0) & (rc < R0+STP[1]), np.ones(nt, bool), yc > STP[0])] = 0.
E_ = np.where(MAT == 3, EB, 0.)+np.where(MAT == 2, ET, np.where(MAT == 1, EG, 2700.*rho*(MAT == 0))); M = rh > .06; lb0, _ = label(M); par = list(range(lb0.max()+1))      # 둘레로 이어진 덩어리
def fnd(q):
    while par[q] != q: q = par[q]
    return q
for p, q in np.unique(np.c_[lb0[:, 0].ravel(), lb0[:, -1].ravel()], axis=0):
    if p and q: par[fnd(p)] = fnd(q)
lb0 = np.array([fnd(q) for q in range(len(par))])[lb0]; M = lb0 == np.bincount(lb0[M]).argmax(); el = np.argwhere(M); ix = tuple(el.T); rho_, E, mat = rh[ix], E_[ix].astype(float), MAT[ix]
cn = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]]); cn = cn[[0, 3, 2, 1, 4, 7, 6, 5]]      # 부피가 + 가 되는 차례
P = el[:, None]+cn[None]; P[:, :, 1] %= nt; un, con = np.unique((P*np.array([nt*(ny+1), ny+1, 1])).sum(2), return_inverse=True); con = con.reshape(-1, 8); nn = len(un); nr_, nt_, ny_ = un//(nt*(ny+1)), un//(ny+1) % nt, un % (ny+1); xyz = np.stack(geo(re_[nr_], th[nt_], ye[ny_]), 1)
nu = .35; mu = 1/(2*(1+nu)); C = np.zeros((6, 6)); C[:3, :3] = nu/((1+nu)*(1-2*nu)); C[range(3), range(3)] += 2*mu; C[range(3, 6), range(3, 6)] = mu; sg = np.array([[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1], [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1]])
def dN(x): q = 1+sg*x; return sg*np.stack([q[:, 1]*q[:, 2], q[:, 0]*q[:, 2], q[:, 0]*q[:, 1]], 1)/8
def Bm(g):      # xx yy zz xy yz zx
    n, k = g.shape[:2]; o = np.zeros((n, 6, 3*k)); o[:, 0, 0::3] = o[:, 3, 1::3] = o[:, 5, 2::3] = g[:, :, 0]; o[:, 1, 1::3] = o[:, 3, 0::3] = o[:, 4, 2::3] = g[:, :, 1]; o[:, 2, 2::3] = o[:, 4, 1::3] = o[:, 5, 0::3] = g[:, :, 2]; return o
def Kel(X, E):      # 8 마디 + 휨 모드 9 (얇은 풀 칸이 뻣뻣해지지 않게)
    n = len(X); J0 = np.einsum('ka,nkb->nab', dN(np.zeros(3)), X); d0 = np.linalg.det(J0); i0 = np.linalg.inv(J0); K, Ku, Kk, vol = np.zeros((n, 24, 24)), np.zeros((n, 24, 9)), np.zeros((n, 9, 9)), np.zeros(n)
    for x in itertools.product((-3**-.5, 3**-.5), repeat=3):
        x = np.array(x); d = dN(x); J = np.einsum('ka,nkb->nab', d, X); dt = np.linalg.det(J); b = Bm(np.einsum('nab,kb->nka', np.linalg.inv(J), d)); G = Bm(np.einsum('nab,kb->nka', i0, np.diag(-2*x))*(d0/dt)[:, None, None]); cb = (C@b)*dt[:, None, None]; cg = (C@G)*dt[:, None, None]; bt = b.transpose(0, 2, 1); K += bt@cb; Ku += bt@cg; Kk += G.transpose(0, 2, 1)@cg; vol += dt
    assert (vol > 0).all(), 'inverted'; return (K-Ku@np.linalg.solve(Kk, Ku.transpose(0, 2, 1)))*E[:, None, None], vol
ed = (3*con[:, :, None]+np.arange(3)).reshape(-1, 24); vol = np.zeros(len(el)); K = None
for i in range(0, len(ed), 4000):
    k, vol[i:i+4000] = Kel(xyz[con[i:i+4000]], E[i:i+4000]); q = ed[i:i+4000]; m_ = sp.csr_matrix((k.ravel(), (np.repeat(q, 24, 1).ravel(), np.tile(q, (1, 24)).ravel())), (3*nn, 3*nn)); K = m_ if K is None else K+m_
ce = xyz[con].mean(1); fix = np.repeat((nr_ == nr) | (C2H & (ny_ == ny)) | ((ny_ == 0) & ((re_[nr_] > R0-.01) | ('tubefix' in kv))), 3); act = np.flatnonzero(~fix); g = xyz-xyz.mean(0); Bn = np.zeros((3*nn, 6)); Bn[0::3, 0] = Bn[1::3, 1] = Bn[2::3, 2] = 1; Bn[0::3, 3], Bn[1::3, 3] = -g[:, 1], g[:, 0]; Bn[1::3, 4], Bn[2::3, 4] = -g[:, 2], g[:, 1]; Bn[0::3, 5], Bn[2::3, 5] = g[:, 2], -g[:, 0]; Ka = K[act][:, act].tocsr(); del K; ml = pyamg.smoothed_aggregation_solver(Ka, Bn[act], strength=('symmetric', dict(theta=.02)), max_coarse=500, coarse_solver='splu')
print(WH, NM, 'h', h, 'cells', len(el), 'nodes', nn, 'r', nr, 'th', nt, 'y', ny, 'PLA g', round(float((rho_*vol)[mat == 0].sum()*1.24e-3), 1), 'time', round(time.time()-t0), flush=True)
def solve(f):
    u = np.zeros(3*nn); u[act] = ml.solve(f[act], tol=1e-6, maxiter=1000, accel='cg'); r = np.linalg.norm(Ka@u[act]-f[act])/np.linalg.norm(f[act]); assert r < 1e-5, ('안 모임', r); return u
# 구멍 벽의 면마다 누름 (바깥 반지름 방향)
i0_ = int(np.searchsorted(rc, R0)); face = []; seen = np.zeros((nt, ny), bool)
for e, (i, j, k) in enumerate(el):
    if i >= i0_ and (rc[i] < R0+(.7 if not STP else .7+STP[1]) or ('coax' in kv and yc[k] > YB+.3 and rc[i] < RB+.7)) and not (CO and YB-1 < yc[k] < YB+.3) and yc[k] < EN and not seen[j, k] and rho_[e] > .3: seen[j, k] = 1; face.append(e)
face = np.array(face); TH = th[el[face, 1]]+np.pi/nt; yb = yc[el[face, 2]]; in4 = [q for q in range(8) if cn[q, 0] == 0]; AR = np.where(('coax' in kv) & (yb > YB), RB, R0)*2*np.pi/nt*np.diff(ye)[el[face, 2]]; RAD = np.stack([np.cos(TH), 0*TH, np.sin(TH)], 1)
def load(w): f = np.zeros((nn, 3)); q = con[face][:, in4]; [np.add.at(f, q[:, a], RAD*(w*AR)[:, None]/4) for a in range(4)]; return f.ravel()
def stress(u):
    T = np.zeros((len(el), 6), np.float32); d = dN(np.zeros(3))
    for i in range(0, len(el), 8000): J = np.einsum('ka,nkb->nab', d, xyz[con[i:i+8000]]); T[i:i+8000] = np.einsum('nab,nb->na', Bm(np.einsum('nab,kb->nka', np.linalg.inv(J), d)), u[ed[i:i+8000]])@C.T*E[i:i+8000, None]
    return T
tr = cKDTree(ce); NN = np.stack([np.prod(1+sg*np.array(x), 1)/8 for x in itertools.product((-2/3, 0, 2/3), repeat=3)])
def ev(T, own):
    S = np.array([[T[:, 0], T[:, 3], T[:, 5]], [T[:, 3], T[:, 1], T[:, 4]], [T[:, 5], T[:, 4], T[:, 2]]]).transpose(2, 0, 1)/rho_[:, None, None]; w3 = np.linalg.eigvalsh(S); o = {}
    for lab, a, lim in (('당김', w3[:, 2], 20.), ('눌림', -w3[:, 0], 20.), ('층 당김', S[:, 1, 1], 11.4), ('층 전단', np.hypot(S[:, 0, 1], S[:, 1, 2]), 11.4)):
        pl = np.flatnonzero(own); j = pl[np.argmax(a[pl])]; bb = bx = (1e-9, j); top = pl[np.argsort(-a[pl])[:400]]
        for i in top:
            w = np.array(tr.query_ball_point(ce[i], 1.24)); w = w[mat[w] == 0]; wt = rho_[w]*vol[w]
            if wt.sum() > 3.: bb = max(bb, (float((a[w]*wt).sum()/wt.sum()), i))
        for i in top[:40]:      # 살 안에 다 들어가는 2 mm 상자 (y 끝에서는 안으로 밀어 넣음)
            for dx, dz in itertools.product((-.9, -.45, 0, .45, .9), repeat=2):
                c1 = ce[i]+[dx, 0, dz]; c1[1] = min(c1[1], Y1-1); w = np.array(tr.query_ball_point(c1, 2.6)); w = w[mat[w] == 0]; f = (np.abs(np.einsum('pk,nkd->npd', NN, xyz[con[w]])-c1) <= 1.).all(2).mean(1); wt = f*vol[w]
                if wt.sum() > 7.2: bx = max(bx, (float((a[w]*wt*rho_[w]).sum()/(wt*rho_[w]).sum()), i))
        o[lab] = dict(ball=round(lim/bb[0], 2), box=round(lim/bx[0], 2) if bx[0] > 1e-8 else None, cell=round(float(lim/a[j]), 2), at=ce[bb[1]].round(1).tolist(), cat=[*ce[j].round(1).tolist(), round(float(rho_[j]), 2)])
    if BU and (mat == 3).any(): k = np.flatnonzero(mat == 3); s = S[k]; d_ = s-np.trace(s, axis1=1, axis2=2)[:, None, None]*np.eye(3)/3; v = np.sqrt(1.5*(d_*d_).sum((1, 2))); i = int(v.argmax()); o['부시 MPa'] = dict(ball=round(float(v[i]), 1), box=None, cell=round(float(-w3[k, 0].min()), 1), at=ce[k][i].round(1).tolist())
    if TUBE or (mat == 1).any():      # 풀: 벽에 수직인 당김과 전단을 합친 크기 (5 MPa 에 대고)
        k = np.flatnonzero(mat == 1); q = th[el[k, 1]]+np.pi/nt; n = np.stack([np.cos(q), 0*q, np.sin(q)], 1); s = S[k]; t = np.einsum('nab,nb->na', s, n); sn = (t*n).sum(1); ts = np.linalg.norm(t-sn[:, None]*n, axis=1); v = np.hypot(np.maximum(sn, 0), ts); c = ce[k]; i = int(np.argmax(v)); w = np.linalg.norm(c-c[i], axis=1) < 1.5; o['풀'] = dict(ball=round(5/float((v[w]*vol[k][w]).sum()/vol[k][w].sum()), 2), box=None, cell=round(5/float(v[i]), 2), at=c[i].round(1).tolist())
    return o
OUT = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), args=sys.argv[1:], h=h, cells=len(el), rows=[])
def put(**k):
    OUT['rows'].append(k); print({a: b for a, b in k.items() if a not in ('res', 'res2', 'bands')}, '|', ' | '.join(f"{a} {v['ball']}/{v['box']} ({v['cell']}) @{v['at']}" for a, v in k['res'].items()), flush=True); json.dump(OUT, open(f'out/c3p_{NM}.json', 'w', encoding='utf8'), ensure_ascii=False, indent=0)
near = np.hypot(ce[:, 0]-OX(ce[:, 1]), ce[:, 2]-OZ(ce[:, 1])) < RB+5; own = (ce[:, 1] > OY) & (mat == 0) & near & (rho_ > .3)
own2 = (ce[:, 1] < (0 if C2H else 355)) & (mat == 0) & near & (rho_ > .3); both = lambda T: dict(res=ev(T, own), **({'res2': ev(T, own2)} if own2.any() else {}))      # res2 = C2 쪽 살 (y 355 안쪽)
if WH == 'seat':
    grp = []      # 띠 = 끝 12 mm 는 y 칸 두 개까지 (1.3 mm 이하), 안쪽은 4 mm 까지 묶음
    for k in range(ny-1, -1, -1):
        if yc[k] < (min(372, YB-8) if BU else 372): break
        if CO and YB-1 < yc[k] < YB+.3 or yc[k] > EN: continue
        lim_ = 4.2 if ye[k] < yf else 3.1 if BU and ye[k] > YB+.2 and ye[k] < 407 else 1.35
        if grp and grp[-1][-1] == k+1 and ye[grp[-1][0]+1]-ye[k] <= lim_ and (ye[grp[-1][0]+1] <= YB+.31) == (ye[k+1] <= YB+.31) and (ye[grp[-1][0]+1] <= yf+1e-6) == (ye[k+1] <= yf+1e-6): grp[-1].append(k)
        else: grp.append([k])
    grp = grp[::-1]; mid = np.array([(ye[min(g)]+ye[max(g)+1])/2 for g in grp]); nb = len(grp); UU, FF, TT = [], [], []
    UF = f"C:/Users/a3162/vtol_cad/joints/unit_{kv.get('unit', '')}.npz"; HAVE = 'unit' in kv and __import__('os').path.exists(UF)      # 단위 하중 답을 남겨 틈만 바꿔 다시 셈
    for s_ in (() if HAVE else (1, -1)):
        for g in grp: f = load(np.where(np.isin(el[face, 2], g), np.maximum(s_*np.sin(TH), 0), 0.)); f /= f[2::3].sum()*s_; u = solve(f); FF.append(f); UU.append(u); TT.append(stress(u))
    if HAVE: z_ = np.load(UF); Ch, TT = z_['Ch'], z_['TT']; assert TT.shape[0] == 2*nb and TT.shape[1] == len(el) and list(z_['key']) == [q for q in sys.argv[1:] if q[:3] not in ('cs=', 'rel')][3:], '다른 모양의 답'
    else: Ch = np.array([[p@q for q in UU] for p in FF]); TT = np.array(TT)
    if 'unit' in kv and not HAVE: np.savez(UF, Ch=Ch, TT=TT, key=[q for q in sys.argv[1:] if q[:3] not in ('cs=', 'rel')][3:])
    print('unit', round(time.time()-t0), 'bands', mid.round(1).tolist(), flush=True); del UU, FF
    n = 111; EI = ET*np.pi/64*(16**4-14**4); GA = 5e3*.5*np.pi/4*(16**2-14**2); p = 12*EI/GA; a_ = EI/(1+p); kb = a_*np.array([[12, 6, -12, 6], [6, 4+p, -6, 2-p], [-12, -6, 12, -6], [6, 2-p, -6, 4+p]]); Kb = np.zeros((2*n, 2*n))
    IB = EB/ET*(((R0+BT)*2)**4-16.**4)/(16**4-14**4) if 'coax' in kv else 0.
    for i in range(n-1): Kb[2*i:2*i+4, 2*i:2*i+4] += kb*(1+IB*(301+i >= YB))
    Ki = np.linalg.inv(Kb+np.diag(np.tile([1e-3, 1.], n))); far = list(range(302, int(min(372, YB-8)) if BU else 372, 3)); farg = (lambda pf, gap: gap+(np.array([pf(y) for y in far]) if BU else 0.))
    def case(M_, V, dr, gap, pf):
        f = np.zeros(2*n); f[-2] = V*dr; f[-1] = M_*1e3*dr; m = 2*nb+2*len(far); W = np.zeros((m, 2*n)); CC = np.zeros((m, m)); CC[:2*nb, :2*nb] = Ch; g_ = np.full(m, gap+0.)
        for a, s_ in enumerate((1, -1)):
            for j, y in enumerate(mid): q = min(y-301, n-1.001); i = int(q); W[a*nb+j, 2*i] = s_*(i+1-q); W[a*nb+j, 2*i+2] = s_*(q-i); g_[a*nb+j] = gap+pf(y)
            for j, y in enumerate(far): k = 2*nb+a*len(far)+j; W[k, 2*(y-301)] = s_; g_[k] = farg(pf, gap)[j] if BU else gap; CC[k, k] = 1/160/3
        A_ = CC+W@Ki@W.T; A_ = (A_+A_.T)/2+1e-9*np.eye(m); L = cholesky(A_, lower=True); return nnls(L.T, solve_triangular(L, W@(Ki@f)-g_, lower=True), maxiter=50000)[0]
    # 나팔이 덜 나오거나 더 나온 때 (0.5 배, 1.5 배) 와 풀로 다 찬 채 떨어진 때 (0) 도 같이
    PF = [('그대로', prof)]+([('0.5배', lambda y: .5*prof(y)), ('1.5배', lambda y: 1.5*prof(y)), ('풀로 참', lambda y: 0*y)] if BF else [])
    GP = (0., .05, .1, .2)
    if BU: PF = [(f'부시 틈 {a:g}, 구멍 틈 {b:g}', lambda y, a=a, b=b: np.where(y > YB, a, b)) for a, b in ((0., 0.), (0., .2), (.05, .05), (.1, 0.), (.1, .1), (.2, 0.), (.2, .2))]; GP = (0.,)
    if 'coax' in kv or 'rel' in kv:      # 틈: 부시 a, 안쪽 구멍 b, 안쪽 끝 벌림 d (길이 l, 곧은 꼴)
        rl = [tuple(float(v) for v in q.split(':')) for q in kv.get('rel', '0:1').split(',')]; pf_ = lambda a, b, d, l: (lambda y: np.where(y > YB, a+d*np.clip((YB+l-y)/l, 0, 1), b))
        PF = [(f'부시 {a:g} 구멍 {b:g} 벌림 {rl[0][0]:g}x{rl[0][1]:g}', pf_(a, b, *rl[0])) for a, b in ((0., 0.), (.1, .1), (.2, .2), (.2, 0.), (.35, .15), (.15, .35))]+[(f'부시 0 구멍 {b:g} 벌림 {d:g}x{l:g}', pf_(0., b, d, l)) for d, l in rl for b in (.1, .2)]
    if STP: PF = [(f'틈 {a:g}', lambda y, a=a: np.where(y > STP[0], 9., a)) for a in (0., .1, .2)]; GP = (0.,)
    if 'cs' in kv:      # 부시틈:구멍틈:벌림:길이:풀끝  (풀끝 바깥은 틈 0 = 떨어졌지만 남은 풀)
        PF = [(f'부시 {q}', (lambda y, v=[float(x) for x in q.split(':')]: np.where(y > YB, np.where(y > v[4], 0., v[0])+v[2]*np.clip((YB+v[3]-y)/v[3], 0, 1), v[1]))) for q in kv['cs'].split(',')]
    if GY < Y1: PF = [(f'y {GY:g} 안쪽은 떨어진 풀, 밖은 빔 (틈 {c:g})', lambda y, c=c: np.where(y > GY, c+prof(y), 0.)) for c in (.05, .15)]
    for pn, pf in PF:
        for M_, V in ((16., 64.), (19.1, 67.)):
            for gap in ((0.,) if pn == '풀로 참' or GY < Y1 else GP):
                for dr in ((FR,) if FR else (1, -1)): q = case(M_, V, dr, gap, pf)[:2*nb]; put(prof=pn, M=M_, dir=dr, gap=gap, sumN=round(float(q.sum())), **both(np.tensordot(q, TT, 1)), bands=[round(float(v), 1) for v in q])
elif WH == 'glued':
    k = np.flatnonzero((mat == 2) & (el[:, 2] == ny-1)); out4 = [q for q in range(8) if cn[q, 2] == 1]; z = ce[k, 2]-OZ(Y1); ar = np.pi*(re_[el[k, 0]+1]**2-re_[el[k, 0]]**2)/nt; I = (z*z*ar).sum()
    for M_, V in ((16., 64.), (19.1, 67.)):
        for dr in (1, -1):
            f = np.zeros((nn, 3)); [np.add.at(f, con[k][:, a], np.stack([0*z, M_*1e3*dr*z/I*ar*-1, V*dr*ar/ar.sum()], 1)/4) for a in out4]; u = solve(f.ravel()); e_ = (nr_ == np.searchsorted(re_, 8.-1e-6)) & (ny_ == ny); w_ = (nr_ == np.searchsorted(re_, R0-1e-6)) & (ny_ == ny); print('y 411 위아래 움직임: 관', round(float(u[2::3][e_].mean()), 3), '구멍 벽', round(float(u[2::3][w_].mean()), 3)); put(M=M_, dir=dr, res=ev(stress(u), own))
elif C2H:
    F0 = float(kv.get('F', 400.)); in_ = (yb > 301) & (yb < 321)
    for shp in kv.get('shp', '고르게,안쪽 끝,바깥 끝').split(','):
        for s_ in (1, -1): f = load(np.where(in_, np.maximum(s_*np.sin(TH), 0)*{'고르게': 1+0*yb, '안쪽 끝': np.maximum(306-yb, 0), '바깥 끝': np.maximum(yb-316, 0), 'tri': np.maximum(321-yb, 0)}[shp], 0.)); f *= F0/(f[2::3].sum()*s_); put(F=F0, shape=shp, dir=s_, res=ev(stress(solve(f)), own))
else:
    F0 = float(kv.get('F', 267.6))
    for shp in ('고르게', '안쪽 끝', '바깥 끝'):
        for s_ in (1, -1): f = load(np.where(yb > 382, np.maximum(s_*np.sin(TH), 0)*{'고르게': 1+0*yb, '안쪽 끝': (411-yb)/29, '바깥 끝': (yb-382)/29}[shp], 0.)); f *= F0/(f[2::3].sum()*s_); put(F=F0, shape=shp, dir=s_, res=ev(stress(solve(f)), own))
print('done', round(time.time()-t0))
