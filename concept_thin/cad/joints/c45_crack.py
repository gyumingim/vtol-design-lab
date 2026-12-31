"""C45 와 꼬리관을 따로 된 격자로 풀고 그 사이에 풀 줄 (두께 있는 용수철) 을 둠. 풀이 떨어지면 누르는 힘만 넘어감 -> out/c45k_<이름>.json
python c45_crack.py h 이름 [state=glue|crack|prog] [case=twist,up,down] [T=69] [t=.15] [mu=0] [part=C45] [gy=.03] [cheek=glue|crack|prog] [sc=10] [scr=20000]
  state=soft: 풀이 sig MPa 까지 버티다 gc J/m2 를 쓰며 물러짐 (두 줄 꼴, 되돌아오지 않음).  핀과 관 구멍은 늘 누름만
  case 는 twist69, twist44 처럼 힘을 붙여 쓸 수 있음. tie=두께: 관 위아래로 좌우를 잇는 PLA 살 (x 222~284)
  state: 꼬리관 풀. glue 붙어 있음, crack 다 떨어짐 (누름만, 마찰 mu), prog 풀 점이 sc MPa 를 넘으면 떨어지고 다시 풂.  cheek: 볼 (옆판) 풀도 같음
옆판 두 장은 단단한 판. 왼쪽은 고정, 오른쪽은 6 방향 다 자유이고 짝힘 T 만 받음 (비틀림). 착지 (up, down), 옆 (side, 같은 크기) 은 두 장 다 고정, 꼬리관 끝에 힘과 휨.
관은 결 방향 굳기: 길이 E 70, 둘레 E 15, 전단 5 GPa (가정). 나사는 하나에 scr N/mm 로 옆판에 이어짐 (가정). 접착 넓이는 원기둥 면 넓이로 맞춤."""
import os, sys, json, time; [os.environ.update(MKL_NUM_THREADS=a[5:], OMP_NUM_THREADS=a[5:], MKL_DYNAMIC='FALSE') for a in sys.argv if a[:5] == 'pard=']; [os.environ.setdefault(a, '1') for a in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS')]
ARG = sys.argv[1:]; kv = dict(a.split('=') for a in ARG if '=' in a); sys.argv = sys.argv[:1]+[f"gy={kv.get('gy', '.03')}"]; os.environ['YMAX'] = '32.6' if 'thru' in kv else '31'
import numpy as np, scipy.sparse as sp, c45_fe as F; from c45_fe import G, Q, HERE, M0, ke; from scipy.spatial import cKDTree; from scipy.ndimage import label
if 'alt' in kv: Q.update(json.loads((HERE/f"alt_{kv['alt']}.json").read_text()))      # 견줄 안의 치수
try: import pyamg
except ImportError: pyamg = None
if 'jac' in kv: pyamg = None      # 메모리 아낌
RT = F.RT; h = float(ARG[0]); nm = ARG[1]; T0 = float(kv.get('T', 69)); tg = float(kv.get('t', .15)); mu = float(kv.get('mu', 0)); SC = float(kv.get('sc', 10)); KS = float(kv.get('scr', 20000)); ST = kv.get('state', 'crack'); CK = kv.get('cheek', 'glue'); SIG = float(kv.get('sig', 5)); GC = float(kv.get('gc', 100)); EG, GG = 2000., 740.
def tubeC():      # 관 재료 (x 길이, 둘레, 반지름) -> 각도마다 돌림
    Ex, Et, Er, Gs, nu = 70e3, 15e3, 8e3, 5e3, .3; S = np.zeros((6, 6)); S[0, 0], S[1, 1], S[2, 2] = 1/Ex, 1/Et, 1/Er; S[0, 1] = S[1, 0] = -nu/Ex; S[0, 2] = S[2, 0] = -nu/Ex; S[1, 2] = S[2, 1] = -nu/Et; S[3, 3] = 1/Gs; S[4, 4] = 1/3e3; S[5, 5] = 1/3e3; return np.linalg.inv(S)      # 순서 xx tt rr xt tr xr
def rot(C, a):      # t = (0, -sin a, cos a), r = (0, cos a, sin a); a = 관 가운데에서 본 각 (y 축에서). 변형 벡터 (xx yy zz xy yz xz)
    c, s = np.cos(a), np.sin(a); R = np.zeros((len(a), 6, 6)); R[:, 0, 0] = 1; R[:, 1, 1] = s*s; R[:, 1, 2] = c*c; R[:, 1, 4] = -s*c; R[:, 2, 1] = c*c; R[:, 2, 2] = s*s; R[:, 2, 4] = s*c; R[:, 3, 3] = -s; R[:, 3, 5] = c; R[:, 4, 1] = -2*s*c; R[:, 4, 2] = 2*s*c; R[:, 4, 4] = c*c-s*s; R[:, 5, 3] = c; R[:, 5, 5] = s; return np.einsum('kji,jl,klm->kim', R, C, R)
def Bm(p):
    N = np.array([[a, b, c] for a in (-1, 1) for b in (-1, 1) for c in (-1, 1)], float); d = N/4*np.stack([(1+p[1]*N[:, 1])*(1+p[2]*N[:, 2]), (1+p[0]*N[:, 0])*(1+p[2]*N[:, 2]), (1+p[0]*N[:, 0])*(1+p[1]*N[:, 1])], 1)/h; M = np.zeros((6, 24)); i = np.arange(8)*3
    M[0, i], M[1, i+1], M[2, i+2] = d.T; M[3, i], M[3, i+1] = d[:, 1], d[:, 0]; M[4, i+1], M[4, i+2] = d[:, 2], d[:, 1]; M[5, i], M[5, i+2] = d[:, 2], d[:, 0]; return M
if 'part' in kv:      # 다른 안: rows() 가 읽는 pkl 만 바꿈
    _o = open; F.open = lambda f, *a, **k: _o(str(f).replace('C45.pkl', kv['part']+'.pkl'), *a, **k)
if 'drop' in kv: ix_ = [i for i, t in enumerate(Q['screws']) if t[0] != float(kv['drop'])]; [Q.__setitem__(n_, [Q[n_][i] for i in ix_]) for n_ in ('screws', 'tip', 'boss')]      # 그 x 의 나사를 뺌
if 'blend' in kv: Q['blend'] = json.loads(kv['blend'])
e, ax, E_, tub, at = F.rows(h); tub &= (np.hypot(ax[1][None, :, None], ax[2][None, None, :]-at(ax[0])[:, None, None]) > np.where(ax[0] < 230, 13, 12)[:, None, None]); E_[(np.hypot(ax[1][None, :, None], ax[2][None, None, :]-at(ax[0])[:, None, None]) < RT) & ~tub] = 0
for q in json.loads(kv.get('holes', '[]')):      # 관에 더 뚫은 구멍 [x, z, d, 방향 y|z]
    k = np.hypot(ax[0][:, None, None]-q[0], (ax[2][None, None, :]-q[1]) if q[3] == 'y' else (ax[1][None, :, None]-q[1])) < q[2]/2; tub &= ~np.broadcast_to(k, tub.shape); E_[np.broadcast_to(k, tub.shape) & (np.hypot(ax[1][None, :, None], ax[2][None, None, :]-at(ax[0])[:, None, None]) < RT)] = 0
if 'tie' in kv: tt = float(kv['tie']); rt_ = np.hypot(ax[1][None, :, None], ax[2][None, None, :]-at(ax[0])[:, None, None]); k = (ax[0][:, None, None] < 284) & (abs(ax[1])[None, :, None] < 24) & (rt_ > RT) & (abs(ax[2][None, None, :]-at(ax[0])[:, None, None]) < RT+tt) & (abs(ax[2][None, None, :]-at(ax[0])[:, None, None]) > 10); E_[k] = 1
PINS = json.loads(kv.get('pins', '[]')); PM = np.zeros(E_.shape, bool); PEND = float(kv.get('pend', 26)); GAP = float(kv.get('gap', 0)); INS = float(kv.get('ins', 5.7)); PB = float(kv.get('boss', 3)); RL = float(kv.get('relief', 0)); CN = float(kv.get('cone', 0))      # 가로 핀 [x, z (0 = 관 가운데), 지름, E MPa]: 관에 꽉 끼워 붙은 것으로 보고, 살과는 풀이 떨어지면 누름만
for q in PINS:
    if len(q) < 5: q.append(q[2])      # 다섯째 = 볼 속 알루미늄 부시 바깥 지름 (없으면 핀 지름). 핀과 한 몸, 두 틈 (부시-살, 핀-부시) 은 gaps 에 더해서 넣음 (나쁜 쪽)
    q[1] = q[1] or float(np.ravel(at(np.array([q[0]])))[0]); k = np.broadcast_to((np.hypot(ax[0][:, None, None]-q[0], ax[2][None, None, :]-q[1]) < q[2]/2) & (abs(ax[1])[None, :, None] < (float(kv.get('pend2', PEND)) if q[0] > 274 else PEND)), E_.shape); rq = np.hypot(ax[0][:, None, None]-q[0], ax[2][None, None, :]-q[1]); yq = abs(ax[1])[None, :, None]; rt = np.hypot(ax[1][None, :, None], ax[2][None, None, :]-at(ax[0])[:, None, None]); k = k | ((np.broadcast_to(rq < q[4]/2, E_.shape)) & ((rt > RT+.05+.9*h) if q[0] < 274 and 'cope' in kv else np.broadcast_to(yq > RT+.05, E_.shape)) & (yq < 28.1))      # cope: 앞 부시 안쪽 끝을 관 모양으로 파서 관에 바짝 (한 칸은 비움)
    PM |= k; E_[(rq < q[4]/2+PB) & (E_ > 0)] = 1; E_[np.broadcast_to(rq < q[4]/2, E_.shape) | np.broadcast_to((rq < q[4]/2+RL) & (abs(ax[1])[None, :, None] > 26), E_.shape)] = 0; E_[k] = 0; tub |= k
    if 'clr' in kv: E_[np.broadcast_to((rq < q[2]/2+float(kv['clr'])) & (abs(ax[1])[None, :, None] < float(kv.get('clry', 99))), E_.shape)] = 0      # 핀 둘레 살을 비움 (|y| < clry)
    if CN: ya = abs(ax[1])[None, :, None]; E_[np.broadcast_to((ya < 13+1.6*CN) & (rq < q[2]/2+CN*(1-(ya-13)/(1.6*CN))), E_.shape)] = 0      # 관 옆에서 핀 구멍을 나팔꼴로 넓힘: 핀이 살 모서리를 누르지 않게
TR = float(kv.get('tr', 8))
if 'top' in kv: k = (abs(ax[1])[None, :, None] < TR) & ((ax[0][:, None, None] < float(kv['top'])) | (np.hypot(ax[0][:, None, None]-float(kv['top']), ax[1][None, :, None]) < TR)) & (ax[2][None, None, :]-at(ax[0])[:, None, None] > 11) & ~PM; E_[np.broadcast_to(k, E_.shape)] = 0      # 관 위 얇은 지붕도 이 x 까지 터 줌
if 'slit' in kv: k = (abs(ax[1])[None, :, None] < float(kv['slit'])) & (ax[0][:, None, None] < 284) & (at(ax[0])[:, None, None]-ax[2][None, None, :] > 11) & ~PM; E_[np.broadcast_to(k, E_.shape)] = 0      # 관 바로 밑 얇은 살을 터 줌
REAL = 'sgap' in kv; SGAP = float(kv.get('sgap', 0))      # sgap=틈 (한쪽 mm): 인서트를 황동 (E 100 GPa, Ø4.6, 길이 ins) 으로 넣고, 나사는 옆판 구멍에서 그만큼 움직인 뒤에야 밂. 옆판 겹의 가운데 (YB) 에서 밀어 인서트가 기우는 것까지 셈. 마찰과 조임은 안 셈
if REAL:
    for (sx_, sz_) in Q['screws']: k = (np.hypot(ax[0][:, None, None]-sx_, ax[2][None, None, :]-sz_) < 2.3) & (abs(ax[1])[None, :, None] > 28-INS) & (abs(ax[1])[None, :, None] < 28); E_[np.broadcast_to(k, E_.shape) & ~tub & ~PM] = 100e3/2700
P_ = (E_ > 0) & ~tub; lb = label(P_)[0]; bc_ = np.bincount(lb[P_]); P_ = np.isin(lb, np.nonzero(bc_ > .2*bc_.max())[0]) & P_; lb = label(tub)[0]; tub = lb == np.bincount(lb[tub]).argmax(); S = [len(a) for a in e]
GR = round(float((np.where(P_ & ~PM, E_, 0) > .5).sum())*h**3*1.24e-3, 1)      # 꽉 찬 살 g (어림, 자이로이드 뺌)
def mesh(M): I, J, K = np.nonzero(M); return I, J, K, np.stack([((I+a)*S[1]+J+b)*S[2]+K+c for a in (0, 1) for b in (0, 1) for c in (0, 1)], 1)
Ip, Jp, Kp, np_ = mesh(P_); It, Jt, Kt, nt_ = mesh(tub); up, np_ = np.unique(np_, return_inverse=True); ut, nt_ = np.unique(nt_, return_inverse=True); np_ = np_.reshape(-1, 8); nt_ = nt_.reshape(-1, 8); N1, N2 = len(up), len(ut); co = lambda u: np.c_[e[0][u//(S[1]*S[2])], e[1][u//S[2] % S[1]], e[2][u % S[2]]]; X = np.r_[co(up), co(ut)]; N = N1+N2; nd = 3*N+6; NDP = 0; em = E_[Ip, Jp, Kp].astype(float); xe = float(e[0][-1])
Kq, DB = ke(h, h, h); D8 = lambda n: (n[:, :, None]*3+np.arange(3)).reshape(-1, 24); dp, dt = D8(np_), D8(nt_)+3*N1; ang = np.arctan2(ax[2][Kt]-at(ax[0][It]), ax[1][Jt]); CT = rot(tubeC(), ang); pj = PM[It, Jt, Kt]; EP_ = np.zeros(len(It))
for q in PINS: EP_[pj & (abs(ax[0][It]-q[0]) < q[2])] = q[3]
if PINS: CT[pj] = EP_[pj][:, None, None]*np.linalg.inv(np.diag([1, 1, 1, 2.6, 2.6, 2.6])-.3*np.pad(np.ones((3, 3))-np.eye(3), (0, 3)))      # 핀은 고른 재료로 (E 는 속 빈 관을 속 찬 봉으로 고친 값)
gp = 1/np.sqrt(3); KT = sum(np.einsum('ai,kab,bj->kij', B, CT, B) for B in (Bm((a, b, c)) for a in (-gp, gp) for b in (-gp, gp) for c in (-gp, gp)))*h**3/8
FX = 'flex' in kv      # flex=1: 옆판을 진짜 판으로 (카본 2 mm + 덧판, 판 안에서만 늘고 휨; 옆으로 휨은 단단하다고 봄). 비틀림은 뿌리 핀 (286) 과 스파 (207) 의 짝힘으로, 꼬리 힘은 x 207 (위아래) 과 x 150 에서 받침
if FX:
    PZ_ = float(kv.get('pz', Q['pin_z'])); KL = json.load(open(HERE.parent/'iface.json', encoding='utf8'))['keel']; import shapely, shapely.geometry as sg_; EPL, GPL = float(kv.get('Ep', 55e3)), float(kv.get('Gp', 5e3)); x0p = 222-h*np.ceil(72/h-1e-9); xp = np.arange(x0p, 334+h/2, h); zp = e[2][0]+h*np.arange(-int(8/h), int(50/h)); XC, ZC = np.meshgrid(xp[:-1]+h/2, zp[:-1]+h/2, indexing='ij'); ins_ = lambda b: (XC > b['x'][0]) & (XC < b['x'][1]) & (ZC > b['z'][0]) & (ZC < b['z'][1])
    TP = 2.*shapely.contains_xy(sg_.Polygon(KL['outline']), XC, ZC); on_ = TP > 0
    for b in KL['doubler']: TP += KL['doubler_t']*ins_(b)
    for b in ((dict(zip(('t', 'x', 'z'), (_d[0], _d[1:3], _d[3:5]))) if (_d := json.loads(kv.get('idbl', '0'))) else KL['tail_doubler']), KL['pin_doubler']): TP += b['t']*ins_(b)
    for b in KL['windows']: on_ &= ~ins_(b)
    for x_, z_, d_ in ((207., 73.5, 20.4), (286., PZ_, 14.4), *([(q[0], q[1], q[2]+.2) for q in PINS] if 'thru' in kv and 'solidplate' not in kv else [])): on_ &= np.hypot(XC-x_, ZC-z_) > d_/2
    lb = label(on_)[0]; on_ = lb == np.bincount(lb[on_]).argmax(); Ii, Jj = np.nonzero(on_); nq = np.stack([(Ii+a)*len(zp)+Jj+b for a, b in ((0, 0), (1, 0), (1, 1), (0, 1))], 1); upn, nq = np.unique(nq, return_inverse=True); nq = nq.reshape(-1, 4); XPl = np.c_[xp[upn//len(zp)], zp[upn % len(zp)]]; NPL = len(upn); C2 = np.array([[EPL/(1-.0025), .05*EPL/(1-.0025), 0], [.05*EPL/(1-.0025), EPL/(1-.0025), 0], [0, 0, GPL]]); Ke2 = np.zeros((8, 8)); s4 = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]], float); Ka2 = np.zeros((8, 4)); Kb2 = np.zeros((4, 4))
    for a in (-3**-.5, 3**-.5):
        for b in (-3**-.5, 3**-.5):
            dn = np.stack([s4[:, 0]*(1+b*s4[:, 1]), s4[:, 1]*(1+a*s4[:, 0])], 1)/4*2/h; B2 = np.zeros((3, 8)); B2[0, 0::2] = dn[:, 0]; B2[1, 1::2] = dn[:, 1]; B2[2, 0::2], B2[2, 1::2] = dn[:, 1], dn[:, 0]; g1, g2 = -2*a*2/h, -2*b*2/h; A2_ = np.array([[g1, 0, 0, 0], [0, 0, 0, g2], [0, g1, g2, 0]]); Ke2 += B2.T@C2@B2*h*h/4; Ka2 += B2.T@C2@A2_*h*h/4; Kb2 += A2_.T@C2@A2_*h*h/4      # 휨에 부드러운 네모 요소
    Ke2 -= Ka2@np.linalg.inv(Kb2)@Ka2.T; pB = {1: 3*N+6, -1: 3*N+6+2*NPL}; NDP = 4*NPL; nd += NDP; TPL = cKDTree(XPl); near = lambda x_, z_, r_: np.nonzero(np.hypot(XPl[:, 0]-x_, XPl[:, 1]-z_) < r_+.9*h)[0]; n207, n286, n150 = near(207., 73.5, 10.2), near(286., PZ_, 7.2), np.nonzero(XPl[:, 0] < xp[0]+1e-6)[0]; print('옆판 점', NPL, '높이 mm x 286', round(float((on_[np.argmin(abs(xp-280))]).sum()*h), 1), flush=True)
K = None
for d_, blk in ((dp, lambda a, b: (Kq*2700)[None]*em[a:b, None, None]), (dt, lambda a, b: KT[a:b])):
    for a in range(0, len(d_), 15000): q = d_[a:a+15000]; k_ = sp.coo_matrix((blk(a, a+15000).ravel(), (np.repeat(q, 24, 1).ravel(), np.tile(q, (1, 24)).ravel())), (nd, nd)).tocsr(); K = k_ if K is None else K+k_
# 풀 줄: 관 칸과 살 칸이 면으로 닿는 곳. 점마다 넓이 = 칸 면 x |면 방향 . 반지름 방향|
Ar = np.zeros(S[0]*S[1]*S[2]); Pp, Tp = np.pad(P_, 1), np.pad(tub, 1)
for axx in range(3):
    for sg in (1, -1):
        sl = [slice(1, -1)]*3; sl[axx] = slice(2, None) if sg > 0 else slice(0, -2); I, J, K_ = np.nonzero(tub & ~PM & Pp[tuple(sl)])
        if axx == 0 or not len(I): continue
        yc, zc = ax[1][J]+(axx == 1)*sg*h/2, ax[2][K_]+(axx == 2)*sg*h/2-at(ax[0][I]); w = np.abs(yc if axx == 1 else zc)/np.hypot(yc, zc)*h*h/4
        for a in (0, 1):
            for b in (0, 1): o = [I+a, J+(b if axx == 2 else (sg > 0)), K_+(b if axx == 1 else (sg > 0))]; np.add.at(Ar, (o[0]*S[1]+o[1])*S[2]+o[2], w)
gi = np.nonzero(Ar)[0]; a1, a2 = np.searchsorted(up, gi), np.searchsorted(ut, gi)+N1; AT = Ar[gi]; Xg = co(gi); nrm = np.c_[0*AT, Xg[:, 1], Xg[:, 2]-at(Xg[:, 0])]; nrm /= np.linalg.norm(nrm, axis=1)[:, None]
nT0 = len(gi)
for q in PINS:      # 핀과 살
    A2 = np.zeros(S[0]*S[1]*S[2]); PQ = PM & tub & (abs(ax[0][:, None, None]-q[0]) < q[2]); Pq = np.pad(P_, 1)
    for axx in (0, 2):
        for sg in (1, -1):
            sl = [slice(1, -1)]*3; sl[axx] = slice(2, None) if sg > 0 else slice(0, -2); I, J, K_ = np.nonzero(PQ & Pq[tuple(sl)]); xc, zc = ax[0][I]+(axx == 0)*sg*h/2-q[0], ax[2][K_]+(axx == 2)*sg*h/2-q[1]; w = np.abs(xc if axx == 0 else zc)/np.hypot(xc, zc)*h*h/4
            for a in (0, 1):
                for b in (0, 1): o = [I+(a if axx == 2 else (sg > 0)), J+b, K_+(a if axx == 0 else (sg > 0))]; np.add.at(A2, (o[0]*S[1]+o[1])*S[2]+o[2], w)
    g2 = np.nonzero(A2)[0]; X2 = co(g2); n2 = np.c_[X2[:, 0]-q[0], 0*g2, X2[:, 2]-q[1]]; n2 /= np.maximum(np.linalg.norm(n2, axis=1), 1e-9)[:, None]; gi = np.r_[gi, g2]; a1 = np.r_[a1, np.searchsorted(up, g2)]; a2 = np.r_[a2, np.searchsorted(ut, g2)+N1]; AT = np.r_[AT, A2[g2]]; Xg = np.r_[Xg, X2]; nrm = np.r_[nrm, n2]
isT = np.arange(len(gi)) < nT0; FL_ = json.loads(kv.get('flare', json.dumps(Q['pins'].get('flare', [0, 1])))); KG = tg/(tg+np.where(isT, 0, FL_[0]*np.clip(1-(np.abs(Xg[:, 1])-13)/FL_[1], 0, 1)))      # 핀 구멍을 관 쪽에서 나팔꼴로: 풀이 두꺼워져 모서리가 무르게 받음
GPN = np.where(isT, 0., GAP)      # 핀마다 다른 틈: gaps=[앞, …] (한쪽 mm)
if 'gaps' in kv: _d = np.stack([np.hypot(Xg[:, 0]-q[0], Xg[:, 2]-q[1]) for q in PINS], 1); GPN = np.where(isT, 0., np.array(json.loads(kv['gaps']))[_d.argmin(1)]); GAP = max(json.loads(kv['gaps']))
print('관 접착 넓이 mm2', round(AT.sum()), '점', len(gi), '모든 점', N, flush=True)
# 볼 = 옆판 면, 나사
XQ = np.array([272., 0, 73.]); CH = []
_o = np.array(json.load(open(HERE.parent/'iface.json', encoding='utf8'))['keel']['outline'], float); _i = int(np.argmax(_o[:, 0])); _t = _o[:_i+1]; _b = _o[_i+1:][::-1]; _b = _b[_b[:, 0] > 200]; _t = _t[_t[:, 0] > 200]
PT_ = lambda x: np.interp(x, _t[:, 0], _t[:, 1])      # 옆판 위 끝: x 308 뒤는 볼 (z 82) 보다 낮음. 풀과 닿음은 판이 있는 데만
PB_ = lambda x: np.interp(x, _b[:, 0], _b[:, 1])
for q in (1, -1):
    k = np.zeros(N1, bool); Xp = X[:N1]
    for x0, x1, Yc, z0_, z1_ in ((222, Q['front'][1]+1.5, Q['y_plate'], *Q['front_z']), (Q['rear'][0]+1, 334, Q['y_plate'], Q['rear_z'][0], float(kv.get('ztop', Q['shoulder']+.2)))) if Q['y_free'] == Q['y_plate'] else ((222, 232.4, Q['y_plate'], *Q['front_z']), (235, Q['front'][1], Q['y_free'], *Q['front_z']), (Q['rear'][0]+1, 334, Q['y_plate'], Q['rear_z'][0], float(kv.get('ztop', Q['shoulder']+.2)))): k |= (abs(Xp[:, 1]*q-Yc) < .8*h) & (Xp[:, 1]*q > Yc-.8*h) & (Xp[:, 0] > x0-.1) & (Xp[:, 0] < x1+.1) & (Xp[:, 2] > z0_) & (Xp[:, 2] < z1_)
    for t in PINS: k &= np.hypot(X[:N1, 0]-t[0], X[:N1, 2]-t[1]) > t[4]/2+.2*h
    if 'fullcheek' not in kv: k &= (Xp[:, 2] < PT_(Xp[:, 0])+.2) & (Xp[:, 2] > PB_(Xp[:, 0])-.2)
    ii = np.nonzero(k)[0]; id_ = -np.ones(N1, int); id_[ii] = np.arange(len(ii)); CH.append((q, ii))
def carea(q, ii):      # 볼 면 점 넓이: 그 점이 든 살 칸의 바깥 면
    id_ = np.zeros(N1, bool); id_[ii] = True; m = id_[np_]; f_ = m.sum(1) == 4; A = np.zeros(N1); np.add.at(A, np_[f_][m[f_]], h*h/4); return A[ii]
Ci = np.concatenate([i for _, i in CH]); Cq = np.concatenate([np.full(len(i), q) for q, i in CH]); AC = np.concatenate([carea(q, i) for q, i in CH]); ok = AC > 0; Ci, Cq, AC = Ci[ok], Cq[ok], AC[ok]; BV = json.loads(kv.get('bevel', json.dumps(Q.get('bevel', [0, 1])))); _xc = X[Ci]; TC = tg+np.where(_xc[:, 0] > 290, BV[0]*np.clip((_xc[:, 2]-PT_(_xc[:, 0]))/BV[1]+1, 0, 1), 0); RB_ = json.loads(kv.get('rbev', '[0,322,334]')); TC = TC+RB_[0]*np.clip((_xc[:, 0]-RB_[1])/(RB_[2]-RB_[1]), 0, 1); KC = tg/TC      # rbev=[깊이, x0, x1]: 볼 뒤 끝을 얕게 깎아 풀이 점점 두꺼워지게      # 판 위 끝 비탈: 풀이 두꺼워져 무르게 받음
print('볼 접착 넓이 mm2 (한쪽)', round(AC.sum()/2), flush=True)
IX = {float(a): float(b) for a, b in [t.split(':') for t in kv.get('insx', '').split(',') if t]}      # 그 x 의 인서트만 다른 길이
SW = [(x, z, q, np.nonzero((np.hypot(X[:N1, 0]-x, X[:N1, 2]-z) < 2.+.75*h) & (X[:N1, 1]*q > Q['y_plate']-IX.get(x, INS)-.6*h) & (X[:N1, 1]*q < 29))[0]) for x, z in Q['screws'] for q in (1, -1)]
def rig(p):      # 오른쪽 판의 6 자유도 -> 점 움직임 (3 x 6)
    r = p-XQ; R = np.zeros((len(p), 3, 6)); R[:, range(3), range(3)] = 1; R[:, 1, 3], R[:, 2, 3] = -r[:, 2], r[:, 1]; R[:, 0, 4], R[:, 2, 4] = r[:, 2], -r[:, 0]; R[:, 0, 5], R[:, 1, 5] = -r[:, 1], r[:, 0]; R[:, :, 3:] /= 50; return R
def spring(i1, i2, k3):      # i2: 점 번호 배열 | 판 (q = 1 이면 6 자유도, -1 이면 땅). k3: 점마다 3x3
    n = len(i1); D = lambda i: i[:, None]*3+np.arange(3); out = [(np.repeat(D(i1), 3, 1), np.tile(D(i1), (1, 3)), k3.reshape(n, 9))]
    if isinstance(i2, np.ndarray): out += [(np.repeat(D(i2), 3, 1), np.tile(D(i2), (1, 3)), k3.reshape(n, 9)), (np.repeat(D(i1), 3, 1), np.tile(D(i2), (1, 3)), -k3.reshape(n, 9)), (np.repeat(D(i2), 3, 1), np.tile(D(i1), (1, 3)), -k3.transpose(0, 2, 1).reshape(n, 9))]
    elif i2 == 'R':
        R = rig(X[i1]); kr = np.einsum('kij,kjl->kil', k3, R); rr = np.einsum('kji,kjl->il', R, kr); c = 3*N+np.arange(6); out += [(np.repeat(D(i1), 6, 1), np.tile(c, (n, 3)), -kr.reshape(n, 18)), (np.tile(c, (n, 3)), np.repeat(D(i1), 6, 1), -kr.reshape(n, 18)), (np.repeat(c, 6)[None], np.tile(c, 6)[None], rr.reshape(1, 36))]
    return sp.coo_matrix((np.concatenate([o[2].ravel() for o in out]), (np.concatenate([o[0].ravel() for o in out]), np.concatenate([o[1].ravel() for o in out]))), (nd, nd)).tocsr()
if FX:
    _sp0 = spring; HOLD = int(kv.get('hold', -1))      # 판 안쪽으로 땅에 잡는 옆판 (-1 왼쪽, 1 오른쪽). 다른 판은 핀·나사에만 매달림
    def pmat(ii, q):      # 살 점 ii 에서 본 판의 움직임 = P u
        m_ = len(ii); j = TPL.query(X[ii][:, [0, 2]])[1]; r3 = np.arange(m_)*3; rr_, cc_, vv_ = [r3, r3+2], [pB[q]+2*j, pB[q]+2*j+1], [np.ones(m_)]*2
        if q == -HOLD: r_ = rig(X[ii])[:, 1]; rr_ += [r3+1]*3; cc_ += [np.full(m_, 3*N+c) for c in (1, 3, 5)]; vv_ += [r_[:, c] for c in (1, 3, 5)]
        return sp.csr_matrix((np.concatenate(vv_), (np.concatenate(rr_), np.concatenate(cc_))), (3*m_, nd))
    def spring(i1, i2, k3):
        if isinstance(i2, np.ndarray): return _sp0(i1, i2, k3)
        m_ = len(i1)
        if not m_: return sp.csr_matrix((nd, nd))
        S_ = pmat(i1, 1 if i2 == 'R' else -1)-sp.csr_matrix((np.ones(3*m_), (np.arange(3*m_), (i1[:, None]*3+np.arange(3)).ravel())), (3*m_, nd)); return (S_.T@sp.bsr_matrix((k3, np.arange(m_), np.arange(m_+1)), shape=(3*m_, 3*m_)).tocsr()@S_).tocsr()
    for q in (1, -1): dq = np.stack([pB[q]+2*nq, pB[q]+2*nq+1], 2).reshape(-1, 8); K = K+sp.coo_matrix(((Ke2[None]*TP[Ii, Jj][:, None, None]).ravel(), (np.repeat(dq, 8, 1).ravel(), np.tile(dq, (1, 8)).ravel())), (nd, nd)).tocsr()
def pdisp(ii, q, u):      # 판 움직임 (q: 수 또는 점마다)
    q = np.broadcast_to(q, len(ii)); o_ = np.zeros((len(ii), 3))
    if not FX: m = q > 0; o_[m] = np.einsum('kij,j->ki', rig(X[ii[m]]), u[3*N:3*N+6]); return o_
    for s_ in (1, -1):
        m = q == s_
        if m.any(): o_[m] = (pmat(ii[m], s_)@u).reshape(-1, 3)
    return o_
def mspring(k, q, A3):      # 둥근 구멍 속 핀·나사: 점들의 평균 움직임만 이음 (y 둘레로는 헛돎. 점마다 이으면 없는 돌림힘 10 N·m 이 생겼음)
    if not FX: return spring(k, 'R' if q > 0 else 'L', np.tile(A3/len(k), (len(k), 1, 1)))
    m_ = len(k); av = sp.csr_matrix((np.full(3*m_, 1/m_), (np.tile(np.arange(3), m_), np.arange(3*m_))), (3, 3*m_)); S_ = av@(pmat(k, q)-sp.csr_matrix((np.ones(3*m_), (np.arange(3*m_), (k[:, None]*3+np.arange(3)).ravel())), (3*m_, nd))); return (S_.T@sp.csr_matrix(A3)@S_).tocsr()
if REAL: SW = [(x, z, q, np.nonzero((np.hypot(X[:N1, 0]-x, X[:N1, 2]-z) < 2.4) & (X[:N1, 1]*q > 28-INS-.6*h) & (X[:N1, 1]*q < 28.5))[0]) for x, z in Q['screws'] for q in (1, -1)]; assert all(len(t[3]) > 5 for t in SW), '인서트 점이 모자람'
KSs = sum(((mspring(k, q, np.diag([KS, 0, KS])) if not REAL else sp.csr_matrix((nd, nd)))+spring(k, 'R' if q > 0 else 'L', np.tile(np.diag([0, KS*(not REAL or x != 320), 0])/len(k), (len(k), 1, 1))) for x, z, q, k in SW), sp.csr_matrix((nd, nd))); K320 = sum((spring(k, 'R' if q > 0 else 'L', np.tile(np.diag([0, KS, 0])/len(k), (len(k), 1, 1))) for x, z, q, k in SW if REAL and x == 320), sp.csr_matrix((nd, nd))).tocsr()      # x 320 나사의 옆 (y) 잡음: 뒷발 경우에는 스프링 대신 정한 힘
THR = float(kv.get('thru', 0)); PT = [(j, q, np.nonzero((X[N1:N, 1]*q > ((30.4 if t[0] < 274 and Q['y_free'] > 29 else 28.4) if THR else 28.4)) & (np.hypot(X[N1:N, 0]-t[0], X[N1:N, 2]-t[1]) < t[2]/2+.3*h))[0]+N1) for j, t in enumerate(PINS) for q in (1, -1)] if THR else []; PT = [t for t in PT if len(t[2])]; assert not THR or PT, '판 구멍 자리에 핀 격자가 없음 (pend 를 32.4 로)'      # thru=N/mm: 핀이 옆판 구멍까지 지나가 판이 핀을 바로 밂 (x, z 만)
YB = lambda x: 31.75 if x > 276 else 30.35      # 옆판 겹 (바깥 덧판까지) 의 가운데
def swt(k, x): y_ = abs(X[k, 1]); d_ = y_-y_.mean(); return 1/len(k)+(YB(x)-y_.mean())*d_/(d_**2).sum()      # 인서트를 막대로 보고 y = YB 에서의 움직임을 읽는 무게 (같은 무게로 힘을 되돌려 줌 = 기우는 힘 포함)
def sop(k, x, q):      # 인서트 - 옆판 (3 x nd)
    m_ = len(k); w_ = swt(k, x); i_ = 3*np.arange(m_); av = sp.csr_matrix((np.r_[w_, w_], (np.r_[np.zeros(m_, int), np.full(m_, 2)], np.r_[i_, i_+2])), (3, 3*m_)); return (av@(sp.csr_matrix((np.ones(3*m_), (np.arange(3*m_), (k[:, None]*3+np.arange(3)).ravel())), (3*m_, nd))-pmat(k, q))).tocsr()
SOP = [sop(k, x, q) for x, z, q, k in SW] if REAL else []; SS = [None]*len(SOP); SFN = [np.zeros(3)]*len(SOP)
def scrK(s):
    if s is None: return np.diag([1., 0, 1])*KS*(1 if SGAP == 0 else 1e-6), np.zeros(3)      # 첫 풀이는 나사 없이 (풀과 핀이 먼저)
    n, on, d = s
    if not on: return np.diag([1., 0, 1])*KS*1e-6, np.zeros(3)
    nn_ = np.outer(n, n); return KS*(nn_+max(1-SGAP/max(d, 1e-9), 0)*(np.diag([1., 0, 1])-nn_)), KS*SGAP*n
KSC = lambda: sum((O_.T@sp.csr_matrix(scrK(s)[0])@O_ for O_, s in zip(SOP, SS)), sp.csr_matrix((nd, nd))).tocsr()
PGAP = float(kv.get('pgap', 0))      # 판 구멍에서 핀이 노는 반지름 틈. 할선 굳기로 되풀이
PS = [None]*len(PT)      # 핀마다 (방향 n, 닿음, 거리). None = 틈 없이 (첫 풀이)
def pinK(s):      # 틈이 있는 핀 끝의 접선 굳기와 미리 준 힘 (뉴턴): 힘 = THR (|d| - 틈) n
    if s is None: return np.diag([1., 0, 1])*THR, np.zeros(3)
    n, on, d = s
    if not on: return np.diag([1., 0, 1])*THR*1e-4, np.zeros(3)
    nn_ = np.outer(n, n); return THR*(nn_+max(1-PGAP/max(d, 1e-9), 0)*(np.diag([1., 0, 1])-nn_)), THR*PGAP*n
KPT = lambda: sum((mspring(k, q, pinK(s)[0]) for (j, q, k), s in zip(PT, PS)), sp.csr_matrix((nd, nd)))
def FPT(ff):      # 틈만큼 가야 닿는 몫
    for (j, q, k), s in zip(PT, PS):
        g_ = np.tile(pinK(s)[1]/len(k), (len(k), 1)); ff += np.bincount((k[:, None]*3+np.arange(3)).ravel(), g_.ravel(), nd)-(pmat(k, q).T@g_.ravel() if FX else 0)
def PFO(u, U): return [(lambda A, b, D: A@D-b)(*pinK(s), (U[k]-pdisp(k, q, u)).mean(0)) for (j, q, k), s in zip(PT, PS)]      # 핀이 판을 미는 힘 (이번 풀이의 선형화)
NOP = 'nopla' in kv      # nopla=1 (scr=1e-6 와 같이): 살이 하나도 없다고 봄. 핀, 관, 옆판만 나름
NC = np.full(len(gi), NOP); NCq = json.loads(kv.get('relief2', '[]'))      # relief2=[[x0,x1,도],…]: 그 x 사이에서 관 옆 (y 축에서 ±도) 을 파내고 비워 둠. 풀도 닿음도 없음 (풀로 채우면 떨어진 뒤에도 풀 덩어리가 끼므로 비움)
for x0_, x1_, dg_ in NCq: NC |= (Xg[:, 0] > x0_) & (Xg[:, 0] < x1_) & (np.abs(nrm[:, 2]) < np.sin(np.radians(dg_)))
if NCq: print('파낸 자리의 접착 넓이 mm2', round(AT[NC].sum()), '/', round(AT.sum()), flush=True); AT = np.where(NC, 0., AT)
KY = float(kv.get('piny', 0))      # 핀 끝을 옆으로 (y) 잡는 스프링 N/mm: 멈춤 띠·B8R 대신. 아무것도 관을 옆으로 안 잡으면 관이 떠 있음
if KY: K = K+sum((sp.coo_matrix((np.full(len(k)**2, KY/len(k)**2), (np.repeat(3*k+1, len(k)), np.tile(3*k+1, len(k)))), (nd, nd)).tocsr() for j, q, k in PT), sp.csr_matrix((nd, nd)))
REG = float(kv.get('reg', 1e-6))      # 모든 점을 땅에 묶는 아주 무른 스프링 N/mm (수치용). 물체가 크게 움직이면 거짓 힘이 되므로 합을 찍음
print('좌우 거울로 다른 칸: 살', int((E_ != E_[:, ::-1]).sum()), '관', int((tub != tub[:, ::-1]).sum()), '/', int(P_.sum()), int(tub.sum()), '나사', [(x, z, sum(len(k) for a, b, q, k in SW if (a, b, q) == (x, z, 1)), sum(len(k) for a, b, q, k in SW if (a, b, q) == (x, z, -1))) for x, z in Q['screws']], '핀', [(j, q, len(k)) for j, q, k in PT], '관-살 점', int((Xg[:, 1] > .01).sum()), int((Xg[:, 1] < -.01).sum()), '볼', int((Cq > 0).sum()), int((Cq < 0).sum()), flush=True)
K = (K+KSs).tocsr(); nn = np.einsum('ki,kj->kij', nrm, nrm); I3 = np.eye(3); ny = np.zeros((3, 3)); ny[1, 1] = 1
ml = None
ROT = lambda u: float(np.degrees(u[3*N+4]/50)) if not FX else float(np.degrees(sum(q*(u[pB[q]+2*n207+1].mean()-u[pB[q]+2*n286+1].mean())/79 for q in (1, -1))))      # 두 판의 서로 돌림 (도)
FEET = json.loads(kv.get('feet', '{"a":[288,0,106,0,0],"b":[-450,33,187,139,0],"c":[288,-404,106,-69,0],"e":[267,-444,125,-53,0],"h":[288,-404,106,-69,108],"k":[510,0,0,0,0],"i":[288,-404,106,-69,-180],"kk":[510,510,0,0,0],"c2":[0,0,394,-473,0],"k2":[0,0,510,0,0],"m":[510,-715,188,-122,0]}')) if 'feet' not in kv or kv['feet'][0] == '{' else None; FTN = ''; FEET.update(json.loads((HERE/'c45_feet.json').read_text()) if (HERE/'c45_feet.json').exists() else {})      # 여섯째 = 같은 순간의 꼬리 휨 N·m (+ = 꼬리를 아래로, 비틀림 경우만). 경우 이름 뒤에 +a 처럼. [x328 오른쪽, 왼쪽, x246 오른쪽, 왼쪽 (+ 아래로 당김, - 위로 밂, N, 감사 값), 나사 x 320 을 더 당기는 옆힘]
def solve(case):
    global FTN; case, _, FTN = case.partition('+'); TM_ = FEET[FTN][5] if FTN and len(FEET[FTN]) > 5 else None
    global ml, T0; mix = case[:3] == 'mix'; twist = case[:5] == 'twist' or mix; T0 = float(case[3 if mix else 5:] or T0) if twist else T0; f = np.zeros(nd); fixR = not twist
    if twist and not FX: f[3*N+4] = T0*1e3/50
    if twist and FX:
        for q in (1, -1): np.add.at(f, pB[q]+2*n286+1, -q*T0*1e3/79/len(n286)); np.add.at(f, pB[q]+2*n207+1, q*T0*1e3/79/len(n207))
    if TM_ and twist:      # 비틀림과 같은 순간의 꼬리 휨: 관 끝에 힘과 모멘트, 매달린 판의 몫은 x 207, 150 에서 되받음
        P = TM_*1e3/(895-334); Mz = P*(895-xe); k = It == It.max(); a_ = ax[2][Kt[k]]-at(ax[0][It[k]]); q_ = Mz*a_/(a_**2).sum(); t = P/k.sum(); n = nt_[k]+N1; r2 = P/2*745/57
        for a in range(8): np.add.at(f, 3*n[:, a], q_/8); np.add.at(f, 3*n[:, a]+2, -t/8)
        np.add.at(f, pB[-HOLD]+2*n207+1, r2/len(n207)); np.add.at(f, pB[-HOLD]+2*n150+1, (P/2-r2)/len(n150))
    if FTN:      # 뒷발. 판은 저마다 x 150 과 207 에서 받친다고 봄: 매달린 판 (비틀림 경우) 에는 받침힘을 밖에서 줌
        r3_, l3_, r2_, l2_, fy_ = FEET[FTN][:5]; zl = {i: XPl[near_x][:, 1].min() for i, near_x in ((x_, np.nonzero(abs(XPl[:, 0]-x_) < .6*h)[0]) for x_ in np.unique(XPl[:, 0]))}
        edge = lambda a, b: np.nonzero((XPl[:, 0] > a-.01) & (XPl[:, 0] < b+.01) & (XPl[:, 1] < np.array([zl[t] for t in XPl[:, 0]])+.1))[0]
        for q, F3, F2 in ((1, r3_, r2_), (-1, l3_, l2_)):
            for F_, xf_, n_ in ((F3, 328.5, near(328.5, 71.9, 2.9) if F3 > 0 else edge(*(FEET[FTN][6:8] if len(FEET[FTN]) > 7 else (316, 334)))), (F2, 246., edge(240, 252))):
                if not F_: continue
                np.add.at(f, pB[q]+2*n_+1, -F_/len(n_)); np.add.at(f, pB[q]+2*n_, max(F_, 0)*.058/len(n_)); xm_ = XPl[n_, 0].mean()
                if twist and q != HOLD: xa_ = XPl[n150, 0].mean(); xb_ = XPl[n207, 0].mean(); rb_ = F_*(xm_-xa_)/(xb_-xa_); np.add.at(f, pB[q]+2*n207+1, rb_/len(n207)); np.add.at(f, pB[q]+2*n150+1, (F_-rb_)/len(n150)); np.add.at(f, pB[q]+2*n150, -max(F_, 0)*.058/len(n150))
            for x, z, q_, k in SW:
                if x == 320 and q_ == q: np.add.at(f, 3*k+1, q*(abs(F3)*float(kv.get('fyk', .108))+fy_)/len(k))      # 판이 휘어 나사를 바깥으로 당기는 몫 (body 의 풀이 55 N / 510 N, 나쁜 쪽 부호) + 더한 옆힘
    roll = case[:4] == 'roll'      # 관 축 둘레 돌림 20 N·m (두 판 고정): 꼬리 뿌리 굳기
    if roll:
        k = It == It.max(); y_, z_ = ax[1][Jt[k]], ax[2][Kt[k]]-at(ax[0][It[k]]); q = float(case[4:] or 20)*1e3/(y_**2+z_**2).sum(); n = nt_[k]+N1
        for a in range(8): np.add.at(f, 3*n[:, a]+1, -q*z_/8); np.add.at(f, 3*n[:, a]+2, q*y_/8)
    elif case[:4] == 'pull':      # 꼬리관을 뒤로 당김, N (pull100): 끝 단면에 고르게
        k = It == It.max(); n = nt_[k]+N1
        for a in range(8): np.add.at(f, 3*n[:, a], float(case[4:] or 100)/k.sum()/8)
    elif mix or not twist:
        P = float(kv.get('mm', 1))*(float(case[4:] or 1) if case[:4] in ('down', 'side') else 1)*M0*1e3/(895-334)*(1 if case == 'up' or mix else -1); Mz = P*(895-xe); k = It == It.max(); a_ = ax[1][Jt[k]] if case[:4] == 'side' else ax[2][Kt[k]]-at(ax[0][It[k]]); q = Mz*a_/(a_**2).sum(); t = P/k.sum(); n = nt_[k]+N1
        for a in range(8): np.add.at(f, 3*n[:, a], q/8); np.add.at(f, 3*n[:, a]+(1 if case[:4] == 'side' else 2), -t/8)
    if mix and FX: r2 = P/2*745/57; np.add.at(f, pB[1]+2*n207+1, r2/len(n207)); np.add.at(f, pB[1]+2*n150+1, (P/2-r2)/len(n150))
    if mix and not FX: f[3*N+2] += P/2; f[3*N+4] -= P*(895-XQ[0])/2/50      # 한 발 착지: 비틀림 + 꼬리 휨을 함께. 오른쪽 판이 되받는 절반을 밖에서 줌
    act = np.ones(nd, bool); act[3*N:3*N+6] = twist
    if FX:
        act[[3*N, 3*N+2, 3*N+4]] = False
        if 'yfix' in kv: act[3*N:3*N+6] = False      # 두 옆판을 똑같이 옆으로 안 움직이게 (다른 블록이 두 판을 묶음). 없으면 매달린 판만 옆으로 자유 = 좌우가 다름
        for q in ((HOLD,) if twist else (1, -1)): act[pB[q]+2*n207+1] = False; act[np.r_[pB[q]+2*n150, pB[q]+2*n150+1]] = False
    act = np.nonzero(act)[0]; bT = np.full(len(gi), ST == 'crack') | (~isT & (GAP > 0)); fT, fC = np.ones(len(gi)), np.ones(len(Ci)); cT, cC = np.zeros(len(gi), bool), np.zeros(len(Ci), bool); DRY = X[Ci, 0] > float(kv.get('dry', 1e9))+.1; bC = np.full(len(Ci), CK == 'crack') | DRY; clT, clC = ~NC, np.full(len(Ci), not NOP); u = np.zeros(nd); hist = []
    slT = np.zeros(len(gi), bool); trT = np.zeros((len(gi), 3))      # 마찰: 미끄러진 점은 정해진 힘
    global FP_, FT_; TRK = []; PS[:] = [None]*len(PT); SS[:] = [None]*len(SS)
    more_ = 0; mid_ = []
    for it in range(int(kv.get('nit', 45))):
        kn, kt = EG/tg, GG/tg; a = AT*KG*kn*np.where(bT, clT, np.where(cT, 1, fT)); b = AT*KG*kt*np.where(bT, (mu > 0) & clT & ~slT, fT); k3 = a[:, None, None]*nn+b[:, None, None]*(I3-nn); Kt_ = K+KPT()+KSC()+(K320 if not FTN else 0*K320)+spring(a1, a2, k3)
        for q in (1, -1): m = Cq == q; aa = AC[m]*KC[m]*kn*np.where(bC[m], clC[m], np.where(cC[m], 1, fC[m])); bb = AC[m]*KC[m]*kt*np.where(bC[m], 0, fC[m]); Kt_ = Kt_+spring(Ci[m], 'R' if q > 0 else 'L', aa[:, None, None]*ny+bb[:, None, None]*(I3-ny))
        ff = f.copy()
        ga = GPN*a; np.add.at(ff, (a2[:, None]*3+np.arange(3)).ravel(), (ga[:, None]*nrm).ravel()); np.add.at(ff, (a1[:, None]*3+np.arange(3)).ravel(), (-ga[:, None]*nrm).ravel())      # 헐거운 핀: 틈만큼 가야 닿음
        FPT(ff)
        for O_, s in zip(SOP, SS): ff += O_.T@scrK(s)[1]
        if slT.any(): np.add.at(ff, (a1[:, None]*3+np.arange(3)).ravel(), trT.ravel()); np.add.at(ff, (a2[:, None]*3+np.arange(3)).ravel(), -trT.ravel())
        A_ = (Kt_+sp.eye(nd)*REG).tocsr()[act][:, act].tocsr(); t0 = time.time(); res = []
        if 'pard' in kv:      # pard=쓰레드 수: 한 번 나눈 행렬을 다음 회의 길잡이로 다시 씀 (답은 같은 허용오차의 CG)
            global PD_, NCG_
            if it == 0 or NCG_ > 25 or PD_[1].shape != A_.shape:
                from pypardiso import PyPardisoSolver
                try: PD_[0].free_memory(everything=True)
                except NameError: pass
                At_ = sp.triu(A_).tocsr(); At_.sort_indices(); so_ = PyPardisoSolver(mtype=2, size_limit_storage=0); so_.factorize(At_); PD_ = (so_, At_); print('    나눔', round(time.time()-t0), 's', flush=True)
            import scipy.sparse.linalg as sl; M_ = sl.LinearOperator(A_.shape, lambda v: np.ravel(PD_[0].solve(PD_[1], np.ascontiguousarray(v).ravel())))
        elif pyamg and twist is not None:
            if it % 4 == 0 or ml is None or ml.levels[0].A.shape != A_.shape:
                xf = X-X.mean(0); Bn = np.zeros((nd, 6)); Bn[0:3*N:3, 0] = Bn[1:3*N:3, 1] = Bn[2:3*N:3, 2] = 1; Bn[0:3*N:3, 3], Bn[1:3*N:3, 3] = -xf[:, 1], xf[:, 0]; Bn[1:3*N:3, 4], Bn[2:3*N:3, 4] = -xf[:, 2], xf[:, 1]; Bn[0:3*N:3, 5], Bn[2:3*N:3, 5] = xf[:, 2], -xf[:, 0]; Bn[3*N:] = np.eye(6); ml = pyamg.smoothed_aggregation_solver(A_, Bn[act], strength=('symmetric', dict(theta=.02)), max_coarse=500, coarse_solver='splu')
            M_ = ml.aspreconditioner(cycle='V')
        else: M_ = sp.diags(1/A_.diagonal())
        import scipy.sparse.linalg as sl; x, _ = sl.cg(A_, ff[act], x0=u[act], rtol=3e-6 if it > 2 else 1e-5, maxiter=20000, M=M_, callback=lambda q: res.append(0)); NCG_ = len(res); u = np.zeros(nd); u[act] = x; U = u[:3*N].reshape(-1, 3)
        dT = U[a2]-U[a1]; sn = ((dT*nrm).sum(1)-GPN)*kn*KG; tv = (dT-(dT*nrm).sum(1)[:, None]*nrm)*kt*KG[:, None]; uR = pdisp(Ci, Cq, u); dC = uR-U[Ci]; cn = dC[:, 1]*Cq*kn*KC; ct = dC.copy(); ct[:, 1] = 0; ct *= kt*KC[:, None]      # sn > 0: 관이 살을 누름. cn > 0: 판이 바깥으로 당김
        dPF = 0.; FP = PFO(u, U)
        for i_, O_ in enumerate(SOP):
            D_ = O_@u; d_ = float(np.linalg.norm(D_)); s_ = SS[i_]; n_ = D_/max(d_, 1e-12); A3_, b3_ = scrK(s_); f3_ = A3_@D_-b3_; tr_ = KS*max(d_-SGAP, 0)*n_; dPF = max(dPF, float(np.linalg.norm(tr_-f3_))/max(np.linalg.norm(tr_), 20.), 9. if s_ is None and SGAP else 0.); SS[i_] = (n_, d_ > SGAP, d_); SFN[i_] = f3_
        if PGAP:
            for i_, (j, q, k) in enumerate(PT):
                D_ = (U[k]-pdisp(k, q, u)).mean(0)*[1, 0, 1]; d_ = float(np.linalg.norm(D_)); s_ = PS[i_]; n_ = D_/max(d_, 1e-12)
                if s_ is None: PS[i_] = (n_, True, max(d_, PGAP)+PGAP*.1); dPF = 9.; continue
                tr_ = THR*max(d_-PGAP, 0)*n_; dPF = max(dPF, float(np.linalg.norm(tr_-FP[i_]))/max(np.linalg.norm(tr_), 20.)); PS[i_] = (n_, d_ > PGAP, d_)
        n0 = (bT.copy(), bC.copy(), clT.copy(), clC.copy(), slT.copy()); clT = np.where(bT, (sn > 0) & ~NC, True); clC = np.where(bC, (cn < 0) & (not NOP), True)
        if mu:      # 미끄러짐: 전단이 mu x 누름을 넘으면 그 힘으로 고정 (방향은 지난 풀이). 다시 붙는 것은 안 봄
            m = bT & clT & ~slT & (np.linalg.norm(tv, axis=1) > mu*np.maximum(sn, 0)*1.02); slT |= m; dirv = tv/np.maximum(np.linalg.norm(tv, axis=1), 1e-9)[:, None]; trT[m] = 0; trT = np.where(slT[:, None], np.where(m[:, None], dirv, trT/np.maximum(np.linalg.norm(trT, axis=1), 1e-12)[:, None])*(mu*np.maximum(sn, 0)*AT)[:, None], 0)
        eT = np.where(bT, 0, np.hypot(np.maximum(-sn, 0), np.linalg.norm(tv, axis=1))); eC = np.where(bC, 0, np.hypot(np.maximum(cn, 0), np.linalg.norm(ct, axis=1)))
        if ST == 'prog': m = eT > max(SC, .75*eT.max()); bT |= m & (AT > 0); clT = np.where(m, sn > 0, clT)
        if CK == 'prog': m = eC > max(SC, .75*eC.max()); bC |= m; clC = np.where(m, cn < 0, clC)
        dmx = 0; USE_ = []      # USE_: 점마다 쓴 인성의 몫 (1 = 정말 떨어짐)
        for sw, v_, w_, o_, f_, AA, kc_ in ((ST, np.maximum(-sn, 0), np.linalg.norm(tv, axis=1), bT, fT, AT, KG), (CK, np.maximum(cn, 0), np.linalg.norm(ct, axis=1), bC, fC, AC, KC)):      # 물러지는 풀: v_, w_ = 멀쩡할 때의 굳기로 친 당김, 전단
            if sw != 'soft': continue
            el = np.hypot(v_, w_); lam = el/SIG; de = np.hypot(v_/kn, w_/kt)/kc_; d0 = de/np.maximum(lam, 1e-9); df_ = 2*GC*1e-3/SIG; fn = np.where(lam > 1, np.clip((df_-de)/np.maximum(df_-d0, 1e-9)/np.maximum(lam, 1), 0, 1), 1.); fn = np.minimum(f_, fn); dmx = max(dmx, float(((f_-fn)*AA)[~o_].sum()/AA[~o_].sum())); f_[:] = np.where(o_, f_, fn); kap_ = d0*df_/np.maximum(f_*(df_-d0)+d0, 1e-12); USE_.append(np.where(f_ <= 0, 1., np.clip((kap_-d0)/np.maximum(df_-d0, 1e-9), 0, 1)))
        if ST == 'soft': cT = sn > 0; eT = np.where(bT, 0, np.where(cT, np.linalg.norm(tv, axis=1), eT)*fT)
        if CK == 'soft': cC = cn < 0; eC = np.where(cC, np.linalg.norm(ct, axis=1), eC)*fC*~bC
        SF_ = [float(((q < v)*AA).sum()/AA.sum()) for q, AA in ((fT[isT], AT[isT]), (fC, AC)) for v in (.999, .01)]
        if 'soft' in (ST, CK): print(f'    물러진 넓이 관 {SF_[0]:.0%} (끊김 {SF_[1]:.0%}) 볼 {SF_[2]:.0%} (끊김 {SF_[3]:.0%}) 이번 {dmx:.4f} 오른판 돌림 {ROT(u):.3f}', flush=True)
        ch = [int((p != q).sum()) for p, q in zip(n0, (bT, bC, clT, clC, slT))]; hist.append(ch); print(f'  {case} {it} cg {len(res)} {time.time()-t0:.0f} s 바뀜 (관풀 볼풀 관닿음 볼닿음 미끄럼) {ch} 떨어진 넓이 관 {AT[bT].sum()/AT.sum():.0%} 볼 {AC[bC].sum()/AC.sum():.0%} 가장 센 점 {eT.max():.2f} {eC.max():.2f}', flush=True)
        global PB_
        if FX:      # 옆판마다 평형 (y 둘레, N·m): 준 짝힘 + 받침 반력 + 핀 + 나사 = 0 이어야 함
            rs_ = Kt_@u-ff; rs_[act] = 0; PB_ = {}
            for q_ in (1, -1):
                xz = XPl-XQ[[0, 2]]; mo = lambda v: float((xz[:, 1]*v[0::2]-xz[:, 0]*v[1::2]).sum())/1e3; sl_ = slice(pB[q_], pB[q_]+2*NPL); m2 = lambda x_, z_, F_: float((z_-XQ[2])*F_[0]-(x_-XQ[0])*F_[2])/1e3
                scr_ = sum(m2(x, z, ((U[k]-pdisp(k, q, u))*KS/len(k)).sum(0) if not REAL else SFN[i_]) for i_, (x, z, q, k) in enumerate(SW) if q == q_); pin_ = sum(m2(PINS[j][0], PINS[j][1], v) for (j, q, k), v in zip(PT, FP) if q == q_)
                PB_[q_] = dict(준=round(mo(f[sl_]), 2), 받침=round(mo(rs_[sl_]), 2), 핀=round(pin_, 2), 나사=round(scr_, 2)); PB_[q_]['합'] = round(sum(PB_[q_].values()), 2)
        rg_ = -REG*u[:3*N].reshape(-1, 3); print('      무른 스프링의 거짓 힘 N: 살 y+', rg_[:N1][X[:N1, 1] > 0].sum(0).round(1).tolist(), '살 y-', rg_[:N1][X[:N1, 1] < 0].sum(0).round(1).tolist(), '관', rg_[N1:].sum(0).round(1).tolist(), flush=True)
        if KY: print('      핀 끝 멈춤 힘 y N', [round(float(-KY*U[k, 1].mean()), 2) for j, q, k in PT], flush=True)
        FAKE = max(float(np.linalg.norm(rg_[m_].sum(0))) for m_ in (np.r_[X[:N1, 1] > 0, np.zeros(N2, bool)], np.r_[X[:N1, 1] < 0, np.zeros(N2, bool)], np.r_[np.zeros(N1, bool), np.ones(N2, bool)])); FPM = max([float(np.linalg.norm(v)) for v in FP] or [1e9])
        FP_ = FP; LV = [ROT(u)]+[float(np.linalg.norm(v)) for v in FP]; TRK.append(LV); print('      돌림 도, 판 핀 힘 N', [round(v, 3) for v in LV], 'dPF', round(dPF, 3), flush=True)
        st_ = PT and it > 7 and dPF < .02 and dmx < 1.5e-3 and max(abs(a-b)/max(abs(b), 1e-9) for c_ in TRK[-3:-1] for a, b in zip(c_, LV)) < .01      # 두 번 이어서 돌림과 핀 힘이 1 % 안
        done_ = st_ or dPF < .02 and dmx < 1.5e-3 and (sum(ch) == 0 or it > 6 and ch[0]+ch[1] == 0 and ch[2] < .002*len(gi) and ch[3] < 3 and ch[4] == 0)
        dr_ = [abs(p_[0]-q_[0]) for p_, q_ in zip(TRK[-8:-1], TRK[-7:])]; SHR = len(dr_) > 5 and (dr_[-1] < dr_[-3] < dr_[-5] or max(dr_[-5:]) < 1e-6*abs(LV[0])); done_ = done_ and (SHR or 'noshr' in kv)      # 바뀜이 작아도 줄어들지 않으면 아직 떨어지는 중 (감사 12-31): 멈추지 않음
        if more_ and not SHR and 'noshr' not in kv: more_ = 0
        more_ = more_+1 if done_ or more_ else 0      # more=N: 멈출 만해진 뒤에도 N 번 더 (남은 점이 값을 흔드나)
        FT_ = fT.copy()
        if done_ and more_ <= int(kv.get('more', 0)): mid_.append([it, rate(case, u, U, sn, tv, eT, cn, ct, eC, bT, bC, it, dict(track=TRK[-1:], last_change=hist[-1], soft_tube=SF_[:2], soft_cheek=SF_[2:], tube_turn=None, tube_end=None))]) if more_ == 1 else None
        if more_ > int(kv.get('more', 0)): break
    if PT and FAKE > 1e-3*FPM: raise SystemExit(f'멈춤: 무른 스프링의 거짓 힘 {FAKE:.2f} N 이 핀 힘 {FPM:.0f} N 의 0.1 % 를 넘음')
    def USED(U_, *ff_):      # 관 풀, 볼 풀: 정말 떨어진 넓이 (f = 0), 인성의 절반 넘게 쓴 넓이, 가장 많이 쓴 점과 자리. soft_* 의 둘째 값은 '굳기 1 % 아래' 라 떨어진 것보다 훨씬 먼저 셈
        o_ = {}
        for n_, U1, f1, A1, P1 in zip(('tube', 'cheek'), U_, ff_, (AT, AC), (Xg, X[Ci])): k_ = A1 > 0; j_ = int(np.where(k_, U1, -1).argmax()); o_[n_] = dict(gone=float(A1[k_ & (f1 <= 0)].sum()/A1.sum()), half=float(A1[k_ & (U1 > .5)].sum()/A1.sum()), max=round(float(U1[j_]), 4), at=[round(float(t_), 1) for t_ in P1[j_]])
        return o_
    def turn(x_):      # 관 단면 x_ 의 돌림 (라디안): 관 축 둘레, 피치 (y), 요 (z). 판은 멀리서 고정
        k = It == int(np.argmin(np.abs(ax[0]-x_))); w = u[3*(nt_[k]+N1)[:, :, None]+np.arange(3)].mean(1); y_, z_ = ax[1][Jt[k]], ax[2][Kt[k]]-at(ax[0][It[k]]); w = w-w.mean(0); return [float(v) for v in ((y_*w[:, 2]-z_*w[:, 1]).sum()/(y_**2+z_**2).sum(), (z_*w[:, 0]).sum()/(z_**2).sum(), -(y_*w[:, 0]).sum()/(y_**2).sum())]
    def gauge(x_, z_=86.):      # 다이얼 자리: 관 단면 x_ 의 위아래 움직임과 양 옆판 (z_) 의 위아래 움직임 mm
        k = It == int(np.argmin(np.abs(ax[0]-x_))); j_ = near(x_, z_, 1.); return [round(float(u[3*(nt_[k]+N1)+2].mean()), 4)]+[round(float(u[pB[q]+2*j_+1].mean()), 4) for q in (1, -1)]
    FT_ = fT.copy(); o = rate(case, u, U, sn, tv, eT, cn, ct, eC, bT, bC, it, dict(settled=bool(SHR and more_ > int(kv.get('more', 0))), extra=more_-1, steps=[round(v_, 7) for v_ in dr_], fake_N=round(FAKE, 4), hold=HOLD if FX else None, tube_turn={str(x_): turn(x_) for x_ in (236, 286, 310, 330)}, tube_end=round(float(xe), 1), gauge={str(x_): gauge(x_) for x_ in (225, 235)} if FX else None, track=TRK[-4:], last_change=hist[-1], sig=SIG, gc=GC, soft_tube=SF_[:2], soft_cheek=SF_[2:], last=dmx, used=USED(USE_, fT, fC)))
    if mid_: o['before_more'] = [mid_[0][0], {k: mid_[0][1].get(k) for k in ('pla2', 'pla2_at', 'layer2', 'layer2_at', 'pla_cell', 'layer_cell', 'insert', 'rot_deg', 'plate_pin_N')}]
    return o
def patch(Xs, A, v, V3, area, side=None):      # 지름 원 안 넓이 가중 평균. 크기 평균 / 벡터 먼저 평균 (서로 지워짐, 견주기용)
    r = (area/np.pi)**.5; T3 = cKDTree(Xs); b = [(0, 0), (0, 0)]
    for j in np.argsort(-v)[:600]:
        q = T3.query_ball_point(Xs[j], r)
        if A[q].sum() < .5*area: continue
        b[0] = max(b[0], (float((v[q]*A[q]).sum()/A[q].sum()), int(j))); b[1] = max(b[1], (float(np.linalg.norm((V3[q]*A[q][:, None]).sum(0))/A[q].sum()), int(j)))
    return [dict(sf=round(2.5/max(m, 1e-6), 2), MPa=round(m, 2), at=Xs[j].round(1).tolist()) for m, j in b]
def rate(case, u, U, sn, tv, eT, cn, ct, eC, bT, bC, it, XT):
    s = (u[dp]@DB.T)*2700*em[:, None]; M = np.zeros((len(s), 3, 3)); M[:, 0, 0], M[:, 1, 1], M[:, 2, 2] = s[:, :3].T; M[:, 0, 1] = M[:, 1, 0] = s[:, 3]; M[:, 1, 2] = M[:, 2, 1] = s[:, 4]; M[:, 0, 2] = M[:, 2, 0] = s[:, 5]; c = np.c_[ax[0][Ip], ax[1][Jp], ax[2][Kp]]; full = (em == 1) & (c[:, 0] < 333)
    for sx, sz in Q['screws']: full &= ~((np.hypot(c[:, 0]-sx, c[:, 2]-sz) < 2.+1.6*h) & (abs(c[:, 1]) > 20))
    p = np.abs(np.linalg.eigvalsh(M)).max(1)*full; i = int(np.argmax(p)); f_ = np.nonzero(full)[0]; T3 = cKDTree(c[f_]); g_ = (np.arange(8)-3.5)/4; sub = np.stack(np.meshgrid(g_, g_, g_), -1).reshape(-1, 3); sub = sub[np.linalg.norm(sub, axis=1) <= 1]; av = (0, 0); al = (0, 0); ly = np.maximum(s[:, 0], 0)*full
    def ball(j): dd, ii = T3.query(c[j]+sub, p=np.inf, distance_upper_bound=h/2+1e-6); return f_[ii[np.isfinite(dd)]]
    for j in np.argsort(-p)[:300]: q = ball(j); av = max(av, (float(np.abs(np.linalg.eigvalsh(M[q].mean(0))).max()), int(j)))
    ew = np.linalg.eigvalsh(M); at_ = (0, 0); ac_ = (0, 0)      # 당김과 누름을 따로: 2 mm 평균 텐서의 가장 큰 당김, 가장 큰 누름
    for j in np.argsort(-ew[:, 2]*full)[:300]: at_ = max(at_, (float(np.linalg.eigvalsh(M[ball(j)].mean(0))[2]), int(j)))
    for j in np.argsort(ew[:, 0]*full)[:300]: ac_ = max(ac_, (float(-np.linalg.eigvalsh(M[ball(j)].mean(0))[0]), int(j)))
    SPL = dict(pull2=round(20/max(at_[0], 1e-6), 2), pull2_at=c[at_[1]].round(1).tolist(), pull_cell=round(20/(ew[:, 2]*full).max(), 2), push2_MPa=round(ac_[0], 1), push2_at=c[ac_[1]].round(1).tolist(), pla2_S=M[ball(av[1])].mean(0).round(1).tolist())
    for j in np.argsort(-ly)[:200]: q = ball(j); al = max(al, (float(s[q, 0].mean()), int(j)))
    w = []; TOP = [(round(20/float(p[j]), 2), c[j].round(1).tolist()) for j in np.argsort(-p)[:4000:400]]
    for x, z, q, k in SW: d = pdisp(k, q, u)-U[k]; fo = d.sum(0)*KS/len(k); fo = np.r_[-SFN[len(w)][0], fo[1], -SFN[len(w)][2]] if REAL else fo; w.append((x, z, q, *[round(float(t)) for t in fo]))
    ts = np.einsum('kij,kj->ki', CT, u[dt]@Bm((0, 0, 0)).T); tq = np.abs(ts[:, 0])*~pj; tx = float(tq.max()); ix = int(np.argmax(tq)); ins = max(np.hypot(t[3], t[5])*INS/IX.get(t[0], INS) for t in w)
    sM = np.stack([np.bincount(It[~pj], (ts[:, 0]*w_)[~pj], len(ax[0]))*h*h/1e3 for w_ in (ax[1][Jt], ax[2][Kt]-at(ax[0][It]))], 1); secM = {f'{x_:g}': np.abs(sM[np.abs(ax[0]-x_) < 1.1*h]).mean(0).round(1).tolist() for x_ in (229, 241, 255, 270, 286, 292, 298, 301, 304, 310, 316, 319, 322, 326, 330, 338)}      # 관 단면이 나르는 휨 N·m [옆, 위아래]
    o = dict(name=nm, case=case+('+'+FTN if FTN else ''), sgap=SGAP if REAL else None, dry=float(kv.get('dry', 999)), sig=SIG, h=h, state=ST, cheek=CK, t=tg, mu=mu, T=T0 if case[:5] == 'twist' or case[:3] == 'mix' else None, M=round(M0, 1), gyroid=F.GY, part=kv.get('part', 'C45'), it=it, pla_cell=round(20/p[i], 2), pla_at=c[i].round(1).tolist(), pla2=round(20/av[0], 2), pla2_at=c[av[1]].round(1).tolist(), cells2=round(4.19/h**3, 1), layer2=round(11.4/max(al[0], 1e-6), 2), layer_cell=round(11.4/max(ly.max(), 1e-6), 2), insert=round(min(20*4.6*INS/max(ins, 1e-6), 99), 2), screw_slip=[(w_[0], w_[1], w_[2], round(float(s_[2]), 3)) for w_, s_ in zip(w, SS)] if REAL else None, insert_pull=round(max(abs(t[4]) for t in w)), screws=w, tube_x_MPa=round(tx), tube_at=[round(float(q), 1) for q in (ax[0][It[ix]], ax[1][Jt[ix]], ax[2][Kt[ix]])], tube_open=round(float(AT[bT].sum()/AT.sum()), 3), cheek_open=round(float(AC[bC].sum()/AC.sum()), 3), rot_deg=round(float(ROT(u)), 4), press=round(float(sn.max()), 1))
    if ST == 'crack':      # 힘의 평형: 살의 오른쪽 반 (y > 0) 이 받는 y 둘레 돌림힘의 합 = 옆판이 주는 T
        fc = np.maximum(sn, 0)[:, None]*nrm*AT[:, None]; Rg = Xg-XQ; my = Rg[:, 2]*fc[:, 0]-Rg[:, 0]*fc[:, 2]; up_ = Xg[:, 1] > 0; o['bal'] = {'구멍 안벽': round(float(my[isT & up_].sum())/1e3, 2)}
        for q in PINS: m = ~isT & (np.hypot(Xg[:, 0]-q[0], Xg[:, 2]-q[1]) < q[2]); o['bal'][f'핀 {q[0]:g}'] = dict(Nm=round(float(my[m & up_].sum())/1e3, 2), Fz=[round(float(fc[m & g, 2].sum())) for g in (up_, ~up_)], F=[round(float(np.linalg.norm(fc[m & g].sum(0)))) for g in (up_, ~up_)], yc=[round(float((np.linalg.norm(fc[m & g], axis=1)*abs(Xg[m & g, 1])).sum()/max(np.linalg.norm(fc[m & g], axis=1).sum(), 1e-9)), 2) for g in (up_, ~up_)])
        k = c[:, 1] < 0; fe = (u[dp[k]]@Kq)*2700*em[k][:, None]; nd_ = np_[k].ravel(); fe = -fe.reshape(-1, 3); j_ = abs(X[nd_, 1]) < 1e-6; R0 = X[nd_[j_]]-XQ; o['bal']['가운데를 지나는 살'] = round(float((R0[:, 2]*fe[j_, 0]-R0[:, 0]*fe[j_, 2]).sum())/1e3, 2); o['bal']['합'] = round(o['bal']['구멍 안벽']+o['bal']['가운데를 지나는 살']+sum(v['Nm'] for v in o['bal'].values() if isinstance(v, dict)), 2); o['bal']['준 힘'] = o['T']
    o['pins'] = []; ct_ = np.c_[ax[0][It], ax[1][Jt], ax[2][Kt]]
    for q in PINS:      # 핀 단면마다 휨과 전단 (칸 가운데 응력의 합), 관 벽 누름 (벽 하나의 힘)
        k = np.nonzero(pj & (abs(ct_[:, 0]-q[0]) < q[2]))[0]; j_ = Jt[k]; a_ = h*h; I_ = lambda v: np.bincount(j_, v*a_, S[1]); Ny = I_(ts[k, 1]); Mz = I_(ts[k, 1]*(ct_[k, 2]-q[1])); Mx = I_(ts[k, 1]*(ct_[k, 0]-q[0])); V1, V2 = I_(ts[k, 4]), I_(ts[k, 3]); mm = np.hypot(Mz, Mx); iy = int(np.argmax(mm)); W_ = np.pi*q[2]**3/32; m = ~isT & (abs(Xg[:, 0]-q[0]) < q[2]); fw = [np.linalg.norm((np.where(bT, np.maximum(sn, 0), np.where(sn > 0, 1, FT_)*sn)[:, None]*nrm*AT[:, None]+np.where(bT, 0, FT_)[:, None]*tv*AT[:, None])[m & (Xg[:, 1]*g > 0)].sum(0)) for g in (1, -1)]
        o['pins'].append(dict(pin=q, M_Nm=round(float(mm.max())/1e3, 2), y=round(float(ax[1][iy]), 1), bend_MPa=round(float(mm.max())/W_), V=round(float(np.hypot(V1, V2).max())), tau_MPa=round(float(np.hypot(V1, V2).max())/(np.pi*q[2]**2/4)*4/3), wall_N=[round(float(t)) for t in fw], cells=int(len(k)/max(1, len(np.unique(j_)))), pla_line=round(float(np.abs(np.diff(V1)).max()/h/q[2]), 1)))
    for A_ in (5.6, 25., 88.):
        if ST not in ('crack', 'soft'): o[f'tube_{A_:g}'], o[f'tube_{A_:g}_net'] = patch(Xg[isT], AT[isT], eT[isT], (sn[:, None]*nrm+tv)[isT], A_)
        if CK not in ('crack', 'soft'): o[f'cheek_{A_:g}'], o[f'cheek_{A_:g}_net'] = patch(X[Ci], AC, eC, ct+cn[:, None]*np.array([0, 1., 0]), A_)
    if 'save' in kv: np.savez_compressed(HERE/f"out/c45g_{nm}_{case}{'+'+FTN if FTN else ''}.npz", X=X[Ci], q=Cq, A=AC, S=ct, n=cn, XT=Xg[isT], AT=AT[isT], ST=tv[isT], nT=-sn[isT])      # 풀 응력 (단위 힘으로 훑을 때 씀): 전단 벡터, 당김
    il = int(np.argmax(ly)); np.savez_compressed(HERE/f'out/c45s_{nm}_{case}{'+'+FTN if FTN else ''}.npz', c=c.astype(np.float32), s=s.astype(np.float32), full=full, em=em.astype(np.float32)); o['layer2_at'] = c[al[1]].round(1).tolist(); o['layer_cell_at'] = c[il].round(1).tolist(); o['layer_top'] = [(round(11.4/float(ly[j]), 2), c[j].round(1).tolist()) for j in np.argsort(-ly)[:400:20]]      # 가장 낮은 값마다 자리를 적고, 응력을 저장
    o['pin_move'] = []      # 핀이 살 구멍 안에서 옮겨간 거리 mm (y 띠마다 가장 큰 것): 구멍 반지름 여유보다 작아야 안 닿음
    for q in PINS:
        r_ = np.hypot(X[:N, 0]-q[0], X[:N, 2]-q[1]); y_ = X[:N, 1]; is_p = np.arange(N) >= N1
        for s_ in (1, -1):
            for y0 in np.arange(16, 29, h): A_, B_ = is_p & (r_ < q[2]/2+.1) & (abs(y_*s_-y0) < h/2+.01), ~is_p & (r_ < q[2]/2+float(kv.get('clr', 0))+2*h) & (abs(y_*s_-y0) < h/2+.01); (A_.any() and B_.any()) and o['pin_move'].append((q[0], s_, round(float(y0), 1), round(float(np.linalg.norm((U[B_]-U[A_].mean(0))[:, [0, 2]], axis=1).max()), 2)))
    o['pin_move'] = sorted(o['pin_move'], key=lambda v: -v[3])[:6]
    o['secM'] = secM; o.update(SPL); o['top'] = TOP; o['plate_bal'] = PB_ if FX else None; o['plate_pin_xz'] = [(PINS[j][0], q, round(float(v[0])), round(float(v[2]))) for (j, q, k), v in zip(PT, FP_)]; o['plate_pin_N'] = [round(float(np.linalg.norm(v))) for v in FP_]; o.update(XT if 'soft' in (ST, CK) else {k: XT[k] for k in ('fake_N', 'hold', 'track', 'last_change', 'tube_turn', 'tube_end', 'gauge') if k in XT}); o['g'] = GR; o['screw_N'] = sorted([(t[0], t[1], round(float(np.hypot(t[3], t[5]))), t[4]) for t in w], key=lambda t: -t[2])[:6]; print('::', json.dumps({k: v for k, v in o.items() if k != 'screws'}, ensure_ascii=False), flush=True); return o
R = []; CS = kv.get('case', 'twist').split(',')
for c in CS: R.append(solve(c)); (HERE/f'out/c45k_{nm}.json').write_text(json.dumps(dict(made=time.strftime('%Y-%m-%dT%H:%M'), args=ARG, done=len(R) == len(CS), rows=R), ensure_ascii=False, indent=1), encoding='utf8')      # 경우마다 저장: 멈춰도 끝난 경우는 남음
