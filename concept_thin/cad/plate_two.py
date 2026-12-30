"""옆판 (바깥 덧판 포함) 과 안쪽 덧판을 두 층으로 따로 푼 평면 응력. 층 사이는 풀 (전단 용수철 G/t) 이거나, 풀 없이 핀과 나사만.
python runjob.py 15 plate_two.py <그물 mm> t=2 F=720 glue=0|1 ks=0|20000 [cheek=1]   F = 핀 하나가 옆판 하나에 주는 힘 N (앞뒤 반대). 짐은 핀이 구멍 벽을 미는 쪽만 (한쪽 닿음, 되풀이). cheek=1: 짐이 핀 대신 안쪽 덧판 면 (x 222~334, C45 볼 접착) 에 곧게 변하는 전단으로 들어옴 (비틀림은 같은 F×74 mm).
pull=mm px0= px1= : 안쪽 덧판 아랫변을 위로 당김. outer=1 바깥 핀 덧판의 풀, tg=mm 풀 두께, sx= sz= 나사 하나 더, taper=mm tmin=mm : 둘레를 비스듬히 깎음
가정: 등방 55 GPa, 앞 스파 구멍 고정, 뿌리 핀이 나머지 모멘트를 받음, 바깥 덧판 (앞 2.5, 핀밖 to=2.5) 은 붙어 있음 (outer=1 이면 안쪽 덧판이 붙어 있음). tp= 옆판 두께, noout=1 바깥 덧판 없음, 핀은 휘지 않음, 판의 옆 휨과 벗겨짐 (peel) 은 못 봄. ks = 나사 하나가 두 층을 묶는 힘 N/mm (0 = 구멍 틈 0.2 때문에 안 닿음)"""
import sys, json, pathlib, numpy as np, shapely, shapely.affinity, scipy.sparse as sp, scipy.sparse.linalg as sl
from shapely.geometry import Polygon, Point, box
K = json.load(open(pathlib.Path(__file__).with_name('iface.json'), encoding='utf8'))['keel']; h = float(sys.argv[1]); a_ = dict(q.split('=') for q in sys.argv[2:]); g = lambda k, d: float(a_.get(k, d))
ti, F0, GL, KS, CH = g('t', 2), g('F', 720), g('glue', 0), g('ks', 0), g('cheek', 0); KG = 1000/g('tg', .15); E, nu = 55000., .3
O = Polygon(K['outline']).intersection(box(196, 40, 345, 110)); PF, PR, PZ = (236., 76.48, 4.1), (310., 73.73, 4.1), (286., 73., 7.2); SC = [(229., 66., 1.7), (229., 86., 1.7), (256., 75.5, 1.7), (272., 69., 1.7), (300., 73., 1.7), (320., 71.6, 1.7)]
if g('sx', 0): SC.append((g('sx', 0), g('sz', 66), 1.7))      # 나사 하나 더 (sx, sz)
pd = K['pin_doubler']; t_ = pd['tail']['z']; out = O.intersection(box(276, 60.5, 334, 95)).union(box(300, t_[0], 342, t_[1])); out = Polygon(pd['outline']) if 'outline' in pd else out; fr = O.intersection(box(196, 58, 232, 95)).difference(Point(236, 76.48).buffer(4.3)); A = O if float(a_.get('noout', 0)) else O.union(out); B = Polygon(K['tail_doubler']['outline']).intersection(box(196, 58, 334, 95))
if g('pull', 0): B = B.intersection(shapely.affinity.translate(B, 0, g('pull', 0)))      # 안쪽 덧판 아랫변만 pull mm 위로 (선만 바꿈)
if g('px0', 0): B = B.union(Polygon(K['tail_doubler']['outline']).intersection(box(196, 58, 334, 95)).difference(box(g('px0', 0), 0, g('px1', 0), 99)))      # pull 은 x px0~px1 에서만
B0 = B
OU = g('outer', 0)      # outer=1: 두 층 = (옆판 + 안쪽 덧판) 과 바깥 덧판 2.5 (앞 x 232 까지, 뒤 x 276 부터)
if 'pat' in a_: q_ = [float(v) for v in a_['pat'].split(',')]; out = Polygon(pd['outline']).intersection(O).intersection(box(q_[0], 0, q_[1], 99)); fr = Point(0, 0).buffer(.1)      # pat=x0,x1: 바깥 덧판을 뒤 핀 둘레 조각만 남김 (앞 덧판 없음)
if OU: IN_, A, B, B0 = B, O, out.union(fr), out.union(fr)
HO = [(207., 73.5, 10.2)]+SC+[PF, PR, PZ]
for x, z, r in HO: A = A.difference(Point(x, z).buffer(r, 48)); B = B.difference(Point(x, z).buffer(r, 48))
x0, z0, x1, z1 = A.bounds; xs = np.arange(x0-h, x1+h, h)+h/2; zs = np.arange(z0-h, z1+h, h)+h/2; X, Z = np.meshgrid(xs, zs, indexing='ij'); nz = len(zs); NN = (len(xs)+1)*(nz+1)
D = 1/(1-nu**2)*np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1-nu)/2]]); s3 = 3**-.5
def Bm(a, b): dx = np.array([-(1-b), 1-b, 1+b, -(1+b)])/2/h; dz = np.array([-(1-a), -(1+a), 1+a, 1-a])/2/h; M = np.zeros((3, 8)); M[0, ::2] = dx; M[1, 1::2] = dz; M[2, ::2] = dz; M[2, 1::2] = dx; return M
ke = sum(Bm(a, b).T@D@Bm(a, b) for a in (-s3, s3) for b in (-s3, s3))*h*h/4; me = np.kron(np.array([[4, 2, 1, 2], [2, 4, 2, 1], [1, 2, 4, 2], [2, 1, 2, 4]])/36, np.eye(2))*h*h
c = lambda S: shapely.contains_xy(S, X, Z); LY = []
TA = shapely.distance(shapely.points(X, Z), shapely.boundary(B0))/max(g('taper', 0), 1e-9) if g('taper', 0) else None      # 덧판 둘레를 taper mm 폭으로 tmin 까지 얇게 깎음 (겉 둘레만, 구멍은 그대로)
TP, NO = g('tp', 2), 0 if g('noout', 0) else 1      # tp= 옆판 두께, noout=1 바깥 덧판 없음
if g('tend', 0): TA = np.where(X > 260, X-276 if not g('fx', 0) else shapely.distance(shapely.points(X, Z), shapely.boundary(out))+np.maximum(0, X-g('fx', 0)), 232-X)*(1-g('tmin', .3)/g('to', 2.5))/g('tend', 10)+g('tmin', .3)/g('to', 2.5); TA = np.clip(TA, 1e-3, 1)*g('to', 2.5)      # tend=mm: 뒤 덧판의 앞 끝 (x 276~) 과 앞 덧판의 뒤 끝 (~232) 만 비스듬히
LT = ((A, TP*c(A)+2.*c(IN_)), (B, g('to', 2.5)*c(B)*(np.clip(TA/g('to', 2.5), 0, 1) if g('tend', 0) else np.clip(TA, g('tmin', .5)/g('to', 2.5), 1) if g('taper', 0) else 1))) if OU else ((A, TP*c(A)+NO*(g('to', 2.5)*c(out)+2.5*c(fr))), (B, ti*c(B)*(np.clip(TA, g('tmin', .5)/ti, 1) if g('taper', 0) else 1)))
for l, (S, t) in enumerate(LT):
    I, J = np.nonzero(c(S)); n = lambda i, j: i*(nz+1)+j; q = np.c_[n(I, J), n(I+1, J), n(I+1, J+1), n(I, J+1)]+l*NN; LY.append(dict(I=I, J=J, x=xs[I], z=zs[J], t=t[I, J], d=np.stack([2*q, 2*q+1], -1).reshape(len(q), 8)))
N = 4*NN+6; R_, C_, V_ = [], [], []
def add(d, k): m = d.shape[1]; R_.append(np.repeat(d, m, 1).ravel()); C_.append(np.tile(d, (1, m)).ravel()); V_.append(np.broadcast_to(k, (len(d), m, m)).ravel())
for L in LY: add(L['d'], L['t'][:, None, None]*E*ke)
key = {(i, j): m for m, (i, j) in enumerate(zip(LY[0]['I'], LY[0]['J']))}; pr = np.array([(key[i, j], m) for m, (i, j) in enumerate(zip(LY[1]['I'], LY[1]['J'])) if (i, j) in key])
if GL: add(np.c_[LY[0]['d'][pr[:, 0]], LY[1]['d'][pr[:, 1]]], KG*np.block([[me, -me], [-me, me]]))
rim = lambda L, x, z, r: np.nonzero(np.hypot(L['x']-x, L['z']-z) < r+1.2*h)[0]
if KS:
    for x, z, r in SC:      # 나사: 두 층 구멍 둘레의 평균을 묶음
        w = [np.bincount(L['d'][rim(L, x, z, r)][:, ::2].ravel(), minlength=2*NN*2)/(4*len(rim(L, x, z, r))) for L in LY]; m = [np.nonzero(v)[0] for v in w]
        for s in (0, 1): d = np.r_[m[0]+s, m[1]+s][None]; v = np.r_[w[0][m[0]], -w[1][m[1]]]; add(d, KS*np.outer(v, v)[None])
base = [np.concatenate(q) for q in (R_, C_, V_)]; fx = np.unique(np.concatenate([L['d'][np.hypot(L['x']-207, L['z']-73.5) < 10.2+1.2*h].ravel() for L in LY])); us = np.unique(np.concatenate([L['d'].ravel() for L in LY]+[4*NN+np.arange(6)])); fre = np.setdiff1d(us, fx)
PN = [PF, PR, PZ]
for sg in (1, -1):
    M0 = F0*(310-207)-F0*(236-207); Fz = [-F0*sg, F0*sg, -M0/79*sg]; f = np.zeros(N); f[4*NN+1::2] = Fz; con = [[rim(L, *p) for L in LY] for p in PN]; on = [[None]*2 for _ in PN]; u = None
    if CH:
        L = LY[0 if OU else 1]; w = np.where(L['x'] > 222, L['x']-278, 0); w = np.where(L['x'] > 222, w-w[L['x'] > 222].mean(), 0); w *= F0*74*sg/(w*L['x']).sum(); f[4*NN+1:4*NN+4:2] = 0; np.add.at(f, L['d'][:, 1::2].ravel(), np.repeat(w/4, 4))
    for it in range(8):
        Q = [[], [], []]; ch = 0
        for p, (x, z, r) in enumerate(PN):
            for l, L in enumerate(LY):
                m = con[p][l]; nx_, nz_ = (L['x'][m]-x), (L['z'][m]-z); rr = np.hypot(nx_, nz_); nx_, nz_ = nx_/rr, nz_/rr
                gap = nz_*np.sign(Fz[p]) if u is None else (u[4*NN+2*p]*nx_+u[4*NN+2*p+1]*nz_)-(u[L['d'][m][:, ::2]].mean(1)*nx_+u[L['d'][m][:, 1::2]].mean(1)*nz_)
                k = (gap > 0) & (not CH or p == 2); ch += 0 if on[p][l] is not None and (on[p][l] == k).all() else 1; on[p][l] = k; e = np.nonzero(k)[0]; v = np.zeros((len(e), 10)); v[:, 0:8:2] = -nx_[e, None]/4; v[:, 1:8:2] = -nz_[e, None]/4; v[:, 8] = nx_[e]; v[:, 9] = nz_[e]; kk = 3e4*L['t'][m][e]*h/r; dd = np.c_[L['d'][m][e], np.full(len(e), 4*NN+2*p), np.full(len(e), 4*NN+2*p+1)]
                Q[0].append(np.repeat(dd, 10, 1).ravel()); Q[1].append(np.tile(dd, (1, 10)).ravel()); Q[2].append((kk[:, None, None]*v[:, :, None]*v[:, None, :]).ravel())
        if not ch: break
        W = sp.coo_matrix((np.r_[base[2], np.concatenate(Q[2])], (np.r_[base[0], np.concatenate(Q[0])], np.r_[base[1], np.concatenate(Q[1])])), (N, N)).tocsr()+sp.diags(np.r_[np.zeros(4*NN), np.full(6, 1.)]); u = np.zeros(N); u[fre] = sl.splu(W[fre][:, fre].tocsc(), permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0., options=dict(SymmetricMode=True)).solve(f[fre])
    o = {}
    for l, (nm, L) in enumerate((('바깥 층', LY[0]), ('안쪽 덧판', LY[1]))):
        s = E*(D@Bm(0, 0)@u[L['d']].T).T; m_ = (s[:, 0]+s[:, 1])/2; b = np.hypot((s[:, 0]-s[:, 1])/2, s[:, 2]); P = np.maximum(m_+b, b-m_); ok = (L['x'] > 222)&(L['x'] < 334)&np.all([np.hypot(L['x']-x, L['z']-z) > r+1.5*h for x, z, r in HO], 0); i = np.where(ok, P, 0).argmax(); ed = (L['x'] > 222)&(L['x'] < 334); o[nm] = dict(MPa=round(float(P[i])), 자리=[round(float(L['x'][i]), 1), round(float(L['z'][i]), 1)], SF=round(200/float(P[i]), 2), 구멍_가장자리_칸까지=round(200/float(P[ed].max()), 2))
        o[nm]['핀 몫 N'] = [round(float(sum(3e4*L['t'][m]*h/PN[p][2]*np.maximum(0, (u[4*NN+2*p]*(L['x'][m]-PN[p][0])+u[4*NN+2*p+1]*(L['z'][m]-PN[p][1])-u[L['d'][m][:, ::2]].mean(1)*(L['x'][m]-PN[p][0])-u[L['d'][m][:, 1::2]].mean(1)*(L['z'][m]-PN[p][1]))/np.hypot(L['x'][m]-PN[p][0], L['z'][m]-PN[p][1]))))) for p in range(3) for m in [con[p][l]]]
    if GL:
        d = (u[LY[0]['d'][pr[:, 0]]]-u[LY[1]['d'][pr[:, 1]]]).reshape(-1, 4, 2).mean(1); T = KG*np.hypot(*d.T); gx, gz = LY[1]['x'][pr[:, 1]], LY[1]['z'][pr[:, 1]]; w = gx > 222; o['풀 MPa'] = dict(평균=round(float(T[w].mean()), 2), 한칸꼭대기=round(float(T[w].max()), 1), 자리=[round(float(q), 1) for q in (gx[w][T[w].argmax()], gz[w][T[w].argmax()])], 뒤끝_x334=round(float(T[gx > 331].max()), 1), **{f'핀 {p[0]:g} 둘레': round(float(T[np.hypot(gx-p[0], gz-p[1]) < p[2]+3].max(initial=0)), 1) for p in PN}, **({f'2mm평균 {n_}': round(max(float(T[(abs(gx-x) < 1)&(abs(gz-z) < 1)].mean()) for x, z in zip(gx[v_][::5], gz[v_][::5])), 1) if v_.any() else None for n_, v_ in (('앞', gx < 234), ('뒤', gx > 270))} if OU else {}), 한변2mm평균_꼭대기=round(max(float(T[(abs(gx-x) < 1)&(abs(gz-z) < 1)].mean()) for x, z in zip(gx[w][::7], gz[w][::7])), 1))
    if OU:      # 덧판 앞 끝 (x 276) 과 앞 덧판 뒤 끝 (x 232) 바로 옆 옆판의 길이 방향 응력과 최대 주응력, 2 mm 평균
        L = LY[0]; s = E*(D@Bm(0, 0)@u[L['d']].T).T
        for x_ in (233, 275): o[f'x {x_} 옆판 sx, 주응력 MPa'] = {f'z {z}': [round(float(v), 1) for v in (s[q, 0].mean(), ((s[q, 0]+s[q, 1])/2+np.sign(s[q, 0].mean())*np.hypot((s[q, 0]-s[q, 1])/2, s[q, 2])).mean())] for z in (59, 61, 63, 65, 73, 81, 83, 85, 88, 92) for q in [(abs(L['x']-x_) < 1)&(abs(L['z']-z) < 1)] if q.any()}
    print('h', h, a_, '방향', sg, '되풀이', it, o, flush=True)
