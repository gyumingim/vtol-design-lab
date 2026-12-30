"""안장 B7 입체 풀이: 진짜 G-code 채움, 오른쪽 반 + 대칭/반대칭. 배에는 볼트 둘레 자리에서만 닿음 (누름만), 나일론 볼트는 당김만, 발은 옆판의 비틀림 스프링에 달림. python sad.py B7F 1.0"""
import sys, numpy as np, scipy.sparse as sp, time
from scipy.ndimage import correlate1d as c1; from pypardiso import PyPardisoSolver
n_, hs = sys.argv[1], sys.argv[2]; h = float(hs.strip('isrw')); opt = dict(a.split('=') for a in sys.argv[3:]); d = np.load(f'{n_}_{hs}.npz'); R = d['D'].astype(float); g0_ = R.sum(); lo = d['lo']; bolts = d['bolts']; xb0, zb0 = d['bar']; foot = d['foot']; KB = 1900.; KL = 500.; KTH = float(opt.get('kth', 50e3)); PRE = float(opt.get('pre', 0))

if 'add' in opt:      # 자르지 않고 채움만 바꿔 봄: 상자 x0,x1,y0,y1,z0,z1 / 으로 여럿. 살 안쪽만
    gg = [d['lo'][k]+h*(np.arange(R.shape[k])+.5) for k in range(3)]
    for b_ in opt['add'].split('/'): b_ = [float(v) for v in b_.split(',')]; ix_ = np.ix_(*[(gg[k] > b_[2*k]) & (gg[k] < b_[2*k+1]) for k in range(3)]); R[ix_] = np.maximum(R[ix_], np.where(d['I'][ix_], .97, 0))
    print('added g both sides', round(float((R.sum()-g0_)*h**3*2*1.24e-3), 1))
if 'skin' in opt:      # 벽 한 줄 (0.45) 더: 겉면 칸에 .45/h 를 더함
    from scipy.ndimage import binary_erosion
    I_ = d['I']; I_ = np.concatenate([I_[:, :1], I_, I_[:, -1:]], 1); er = binary_erosion(I_, np.array([[[0, 1, 0]], [[1, 1, 1]], [[0, 1, 0]]]).reshape(3, 1, 3))[:, 1:-1]; sf = d['I'] & ~er; gg = [d['lo'][k]+h*(np.arange(R.shape[k])+.5) for k in range(3)]
    for b_ in opt['skin'].split('/'): b_ = [float(v) for v in b_.split(',')]; ix_ = np.ix_(*[(gg[k] > b_[2*k]) & (gg[k] < b_[2*k+1]) for k in range(3)]); R[ix_] = np.where(sf[ix_], np.minimum(np.maximum(R[ix_], .97*(R[ix_] > .97)), .97)*0+np.minimum(R[ix_]+.45/h, np.maximum(R[ix_], .97)), R[ix_])
    print('added with skin g both sides', round(float((R.sum()-g0_)*h**3*2*1.24e-3), 1))
if 'band' in opt:      # 겉에서 한 칸 (1.25) 만 꽉 채운 띠: 방향(1 위, -1 아래),y0,xa,xb,y1,xc,xd
    gg = [d['lo'][k]+h*(np.arange(R.shape[k])+.5) for k in range(3)]; I_ = d['I']; zm = d['bar'][1]
    for b_ in opt['band'].split('/'):
        sg_, y0_, xa, xb_, y1_, xc, xd = [float(v) for v in b_.split(',')]; up = np.zeros_like(I_)
        if sg_ > 0: up[:, :, :-1] = I_[:, :, 1:]; m_ = I_ & ~up & (gg[2] > zm+7)
        else: up[:, :, 1:] = I_[:, :, :-1]; m_ = I_ & ~up & (gg[2] < zm-3)
        t_ = np.clip((gg[1]-y0_)/(y1_-y0_), 0, 1)[None, :]; ok_ = (gg[1][None, :] > y0_) & (gg[1][None, :] < y1_) & (gg[0][:, None] > xa+(xc-xa)*t_) & (gg[0][:, None] < xb_+(xd-xb_)*t_); R = np.where(m_ & ok_[:, :, None], np.maximum(R, .97), R)
    print('added with band g both sides', round(float((R.sum()-g0_)*h**3*2*1.24e-3), 1))
tp = float(opt['tp']); gg = [d['lo'][k]+h*(np.arange(R.shape[k])+.5) for k in range(3)]; I_ = d['I']; XX, ZZ = np.meshgrid(gg[0], gg[2], indexing='ij'); keepw = np.hypot(XX-xb0, ZZ-zb0) < 14.5
for x_, z_, a_, _ in bolts: a_ = np.radians(a_); keepw |= np.abs((XX-x_)*np.cos(a_)+(ZZ-z_)*np.sin(a_)) < 7.
R = np.where(R < .1, 0, R); g1_ = np.where(d['D'] < .1, 0, d['D']).sum(); PM = np.zeros(R.shape, bool)
for j, y in enumerate(gg[1]):
    if 27.6 < y < 35.4: R[:, j] = np.where(I_[:, j] & ~keepw, float(opt.get('web', .4)), R[:, j])
js = [int(np.abs(gg[1]-v).argmin()) for v in (27., 36.)]; print('plates at y', gg[1][js])
for j in js: PM[:, j] = I_[:, j] & (np.hypot(XX-xb0, ZZ-zb0) > 10.6); R[:, j] = np.where(PM[:, j], 0, R[:, j])
al_ = PM.sum()*h*h*tp*2*2.7e-3; pl_ = PM.sum()*h*h*(h-tp-.3)*2*1.24e-3; gl_ = PM.sum()*h*h*.3*2*1.2e-3; print('grams both sides against old saddle: PLA', round(float((R.sum()-g1_)*h**3*2*1.24e-3+pl_), 1), 'aluminium', round(float(al_), 1), 'glue', round(float(gl_), 1))
pad = int(np.ceil(6/h)); R = np.pad(R, ((0, 0), (0, pad), (0, 0))); PM = np.pad(PM, ((0, 0), (0, pad), (0, 0))); n = np.array(R.shape); g = [lo[k]+h*(np.arange(n[k])+.5) for k in range(3)]; X, Y, Z = np.meshgrid(*g, indexing='ij'); rr = np.hypot(X-xb0, Z-zb0); tub = (rr < 10.1) & (rr > 7.); inn = rr <= 7.; R[inn] = 0; R[tub] = 0; R[R < float(opt.get('cut', .03))] = 0
from scipy.ndimage import label
lab, _ = label((R > 0) | tub | PM); keep = lab == lab[tub][0]; R[~keep] = 0; E = np.where(tub, 70000., np.where(PM, 70000.*tp/h, 2700.*R)); el = np.argwhere(E > 0); mt = tub[tuple(el.T)]; mp = PM[tuple(el.T)]; Ee = E[tuple(el.T)]; N1 = n+1
nu = .35; gp = np.array([-1, 1])/np.sqrt(3); cn = np.array([[a, b, c] for a in (0, 1) for b in (0, 1) for c in (0, 1)]); sg = 2*cn-1; D = np.zeros((6, 6)); mu = 1/(2*(1+nu)); D[:3, :3] = nu/((1+nu)*(1-2*nu)); D[range(3), range(3)] += 2*mu; D[range(3, 6), range(3, 6)] = mu
def Bm(x):
    B = np.zeros((6, 24))
    for a in range(8): s = sg[a]; q = 1+s*x; P, Q, S = np.array([s[0]*q[1]*q[2], s[1]*q[0]*q[2], s[2]*q[0]*q[1]])/8*2/h; B[:, 3*a:3*a+3] = [[P, 0, 0], [0, Q, 0], [0, 0, S], [Q, P, 0], [0, S, Q], [S, 0, P]]
    return B
Ke = sum(Bm(np.array(p)).T@D@Bm(np.array(p)) for p in ((a, b, c) for a in gp for b in gp for c in gp))*(h/2)**3; nid = (el[:, None]+cn[None])@np.array([N1[1]*N1[2], N1[2], 1]); un, con = np.unique(nid, return_inverse=True); con = con.reshape(-1, 8); nn = len(un); q = np.stack([un//(N1[1]*N1[2]), un//N1[2]%N1[1], un%N1[2]], -1)*h+lo; ed = (3*con[:, :, None]+np.arange(3)).reshape(-1, 24); iu = np.triu_indices(24); K = sp.csr_matrix((3*nn, 3*nn))
for a in range(0, len(el), 30000): e = ed[a:a+30000]; k = Ke[iu][None]*Ee[a:a+30000, None]; i, j = e[:, iu[0]], e[:, iu[1]]; K = K+sp.coo_matrix((k.ravel(), (np.minimum(i, j).ravel(), np.maximum(i, j).ravel())), (3*nn, 3*nn)).tocsr()
print(n_, h, 'el', len(el), 'nodes', nn, flush=True)
# 닿는 자리: 자리 윗면의 마디 (위에 살이 없는 것), 볼트 머리 자리, 볼트 구멍 벽
top = {}; [top.__setitem__((a, b), c) for a, b, c in sorted(map(tuple, np.round((q-lo)/h).astype(int)))]      # 줄마다 맨 위 마디
top = np.array([(*k, v) for k, v in top.items()]); tid = np.searchsorted(un, top@np.array([N1[1]*N1[2], N1[2], 1])); tq = q[tid]; C = []; B_ = []
F = []      # 단위 힘 (열)
def vec(k, v, w=None): f = np.zeros(3*nn); w = np.full(len(k), 1/len(k)) if w is None else w; [f.__setitem__(3*k+a, w*v[a]) for a in range(3)]; return f
for b, (x, z, a, sw) in enumerate(bolts):
    a = np.radians(a); ax = np.array([-np.sin(a), 0, np.cos(a)]); t = np.array([np.cos(a), 0, np.sin(a)]); rel = tq-[x, 31.5, z]; u, w = rel@t, rel@ax; k = (np.abs(u) < 12.2) & (tq[:, 1] > 26.9) & (tq[:, 1] < 36.1) & (w > -8) & (np.hypot(u, rel[:, 1]) > 2.4); wt = np.median(w[k]); k &= w > wt-1.7; C.append(tid[k]); print('pad', x, k.sum(), 'w', round(float(wt), 2))
    rel = q-[x, 31.5, z]; w = rel@ax; r = np.hypot(rel@t, rel[:, 1]); s = np.flatnonzero((np.abs(w-sw) < .75*h) & (r > 2.2) & (r < 4.4)); assert len(s) > 6, len(s); wall = np.flatnonzero((r < 2.3+h) & (w > sw) & (w < -1)); B_.append((s, wall, ax)); print('seat', len(s), 'wall', len(wall))
CN = np.concatenate(C); ci = np.repeat([0, 1], [len(c) for c in C]); nc = len(CN)
for (s, wall, ax) in B_: F += [vec(s, -ax), vec(wall, [1, 0, 0]), vec(wall, [0, 1, 0])]
en = np.flatnonzero((q[:, 1] > q[:, 1].max()-.1)); rx, rz = q[en, 0]-xb0, q[en, 2]-zb0; rx -= rx.mean(); rz -= rz.mean(); w = np.full(len(en), 1/len(en)); I = (rx**2+rz**2).sum(); f = []
for v in np.eye(3): f.append(vec(en, v, w))
m = np.zeros(3*nn); m[3*en+1] = -rz/(rz**2).sum(); f.append(m); m = np.zeros(3*nn); m[3*en] = rz/I; m[3*en+2] = -rx/I; f.append(m); m = np.zeros(3*nn); m[3*en+1] = rx/(rx**2).sum(); f.append(m)      # Mx: (y x Fz - z x Fy), My, Mz
BAL = [0., 0.]
def mom(v, x0, z0): v = v.reshape(-1, 3); rx_, ry_, rz_ = q[:, 0]-x0, q[:, 1], q[:, 2]-z0; return np.array([(ry_*v[:, 2]-rz_*v[:, 1]).sum(), (rz_*v[:, 0]-rx_*v[:, 2]).sum(), (rx_*v[:, 1]-ry_*v[:, 0]).sum()])
_u = np.array([mom(v, xb0, zb0) for v in f[3:]]); assert np.abs(_u-np.eye(3)).max() < .05, ('end moment sign or size wrong', _u.tolist()); _w = np.linalg.inv(_u)@np.array(f[3:]); f[3:] = list(_w); _u = np.array([mom(v, xb0, zb0) for v in f[3:]]); print('unit end moments (must be the unit matrix)', _u.round(3).tolist()); assert np.abs(_u-np.eye(3)).max() < 1e-6, 'end moment sign or size wrong'
def cnt(i): v = np.zeros(3*nn); v[3*CN[i]+2] = 1; return v
nb = len(F); FB = np.array(F).T; FT = np.array(f).T; FC = sp.csc_matrix((np.ones(nc), (3*CN+2, np.arange(nc))), (3*nn, nc)); A0 = np.c_[FB, FT]; kb = np.array([KB, KL, KL]*2); W = sp.csr_matrix(FB); K = (K+sp.triu(W@sp.diags(kb)@W.T)+sp.diags(np.full(3*nn, 1e-4))).tocsr(); G = np.c_[FB, FC.toarray()]; US = []; t0 = time.time(); y0 = np.flatnonzero(q[:, 1] < 1e-6); nr = nb+6+nc; U = {}
for sm in ('s', 'a'):
    fx = np.zeros(3*nn, bool)
    if sm == 's': fx[3*y0+1] = 1
    else: fx[3*y0] = 1; fx[3*y0+2] = 1
    fr = np.flatnonzero(~fx); A = K[fr][:, fr].tocsr(); A.sort_indices(); so = PyPardisoSolver(mtype=2, size_limit_storage=0); so.factorize(A); V = np.zeros((3*nn, nr), np.float32)
    for a in range(0, nr, 24):
        b = np.zeros((3*nn, min(24, nr-a)))
        for j in range(b.shape[1]):
            c = a+j; b[:, j] = A0[:, c] if c < nb+6 else 0
            if c >= nb+6: b[3*CN[c-nb-6]+2, j] = 1
        x = so.solve(A, np.asfortranarray(b[fr])); V[fr, a:a+b.shape[1]] = x.reshape(len(fr), -1)
    so.free_memory(everything=True); U[sm] = V; print(sm, round(time.time()-t0), 's', flush=True)
idx = np.r_[np.arange(nb), nb+6+np.arange(nc)]; Q = {k: np.r_[FB.T@V, V[3*CN+2]] for k, V in U.items()}      # 읽는 자리 x 힘
rel = [np.array([q[c][:, 1]-31.5 for c in C[b:b+1]]).ravel() for b in (0, 1)]; yy = np.concatenate(rel); gap0 = np.concatenate([(lambda w: w.max()-w)((q[C[b]]-[bolts[b][0], 0, bolts[b][1]])@B_[b][2]) for b in (0, 1)]); gap0 = np.where(gap0 < h*1.01, 0, gap0-h)      # 계단 한 칸은 없는 것으로 봄
area = 24*9-16.; kc = 2700/1.3*area/np.array([len(c) for c in C])[ci]; T3 = {'pull': 20., 'layer': 11.4, 'slip': 11.4}
def case(nm, legs):      # legs = [오른 (Fx, Fy, Fz), 왼 (거울 좌표)] 발에 닿는 힘 N
    P = []
    for L in legs:
        L = np.array(L, float); r = np.array([foot[0]-xb0, foot[1]-q[:, 1].max(), foot[2]-zb0])/1.; M = np.cross(r, L); P.append(np.r_[L, M])
    s, a = (P[0]+P[1])/2, (P[0]-P[1])/2; ps = np.zeros((2, nr)); ps[0, nb:nb+6] = s; ps[1, nb:nb+6] = a; m = nb+nc; ext = np.r_[Q['s']@ps[0]+Q['a']@ps[1], Q['s']@ps[0]-Q['a']@ps[1]]; S_, A_ = Q['s'][:, idx], Q['a'][:, idx]; H = np.block([[(S_+A_)/2, (S_-A_)/2], [(S_-A_)/2, (S_+A_)/2]]); isC = np.r_[np.zeros(nb, bool), np.ones(nc, bool)]; isC = np.r_[isC, isC]; seat = np.zeros(m, bool); seat[[0, 3]] = 1; seat = np.r_[seat, seat]; pd_ = np.r_[np.full(nb, -1), ci, np.full(nb, -1), np.where(ci >= 0, ci+2, 0)]; yr = np.r_[np.zeros(nb), yy, np.zeros(nb), yy]; g0 = np.r_[np.zeros(nb), gap0, np.zeros(nb), gap0]; kk = np.r_[np.full(nb, KB), kc, np.full(nb, KB), kc]
    on = isC.copy()      # p: 덧힘. 닿음 p = -kc (uz - gap - th y), 볼트가 느슨하면 p = kb*(-u) 로 스프링을 지움 (seat 좌표는 축 아래쪽이 +)
    for it in range(60):
        k = np.flatnonzero(on); nk = len(k); AA = np.zeros((nk+4, nk+4)); bb = np.zeros(nk+4); AA[:nk, :nk] = H[np.ix_(k, k)]
        for i, c in enumerate(k):
            if isC[c]: AA[i, i] += 1/kk[c]; AA[i, nk+pd_[c]] = -yr[c]; bb[i] = -ext[c]+g0[c]; AA[nk+pd_[c], i] = yr[c]
            else: AA[i, i] -= 1/kk[c]; bb[i] = -ext[c]
        for j in range(4): AA[nk+j, nk+j] += KTH      # 발이 도는 각: KTH th = -sum(p y)
        sol = np.linalg.solve(AA, bb); p = np.zeros(2*m); p[k] = sol[:nk]; th = sol[nk:]; u = ext+H@p; new = on.copy(); cc = isC; new[cc] = np.where(on[cc], p[cc] < 0, (u-g0-np.where(isC, yr*th[np.maximum(pd_, 0)], 0))[cc] > 0); new[seat] = u[seat] < 0
        if (new == on).all(): break
        on = new
    T = KB*u[seat]+p[seat]*0; T = np.where(on[seat], 0, T); push = [-p[(pd_ == j) & isC].sum() for j in range(4)]; res = dict(it=it, bolt=np.round(T).tolist(), push=np.round(push).tolist(), th_mrad=np.round(th*1e3, 2).tolist())
    bal = np.zeros((2, 6))      # reactions of bolts and pads, each side in its own mirrored frame
    for sd_ in (0, 1):
        w_u = u[sd_*m:sd_*m+nb]; co = -kb*w_u; ls = on[sd_*m:sd_*m+nb]; co = np.where(ls, 0, co); rv = FB@co; np.add.at(rv, 3*CN+2, p[sd_*m+nb:(sd_+1)*m]); bal[sd_] = np.r_[rv.reshape(-1, 3).sum(0), mom(rv, xb0, zb0)]
    yb = q[:, 1].max(); ap = np.array([np.r_[P_[:3], P_[3:]+np.cross([0, yb, 0], P_[:3])] for P_ in P]); mir = np.array([1, -1, 1, -1, 1, -1]); A_all = ap[0]+ap[1]*mir; R_all = bal[0]+bal[1]*mir; err = A_all+R_all
    print('   balance, whole saddle: applied', (A_all/[1, 1, 1, 1e3, 1e3, 1e3]).round(1).tolist(), 'reactions', (R_all/[1, 1, 1, 1e3, 1e3, 1e3]).round(1).tolist()); fs = max(np.abs(ap[:, :3]).sum(), 1.); ms = max(np.abs(ap[:, 3:]).sum(), 1.); BAL[0] = max(BAL[0], np.linalg.norm(err[:3])/fs); BAL[1] = max(BAL[1], np.linalg.norm(err[3:])/ms); assert np.linalg.norm(err[:3]) < .02*fs and np.linalg.norm(err[3:]) < .02*ms, ('not in balance (2 %)', err.tolist())
    ps[0, idx] = (p[:m]+p[m:])/2; ps[1, idx] = (p[:m]-p[m:])/2; us, ua = U['s']@ps[0], U['a']@ps[1]; print('==', nm, res, 'z balance', round(float(sum(P[0][2:3])+P[1][2]+T.sum()-sum(push)))); best = {}
    for sd, uu in (('R', us+ua), ('L', us-ua)):
        st = (uu[ed]@(D@Bm(np.zeros(3))).T)*Ee[:, None]; pl = ~(mt | mp); ix = tuple(el[pl].T); rho = R[ix]; L_ = 2/h; r_ = max(0, int(np.ceil((L_-1)/2-1e-3))); w = np.clip((L_+1)/2-np.abs(np.arange(-r_, r_+1)), 0, 1.); w /= w.sum()
        def bx(v): a = np.zeros(tuple(n)); a[ix] = v; [a := c1(a, w, axis=k_, mode='constant') for k_ in range(3)]; return a[ix]
        wm = np.maximum(bx(np.ones(pl.sum())*rho), .15); av = np.stack([bx(st[pl][:, j]) for j in range(6)], 1)/wm[:, None]; cp = lo+h*(el[pl]+.5); PR = lambda s: np.linalg.eigvalsh(s[:, [0, 3, 5, 3, 1, 4, 5, 4, 2]].reshape(-1, 3, 3))[:, 2]; ce = st[pl]/np.maximum(rho, .05)[:, None]; fl = rho > .5
        sp_ = st[mp]*h/tp; vm = np.sqrt(((sp_[:, 0]-sp_[:, 1])**2+(sp_[:, 1]-sp_[:, 2])**2+(sp_[:, 2]-sp_[:, 0])**2)/2+3*(sp_[:, 3:]**2).sum(1)); nx = np.isin(el[pl][:, 1], [j+k for j in js for k in (-1, 1)]); q5 = np.hypot(av[:, 3], av[:, 4]); print('   plate', sd, 'vM', round(float(vm.max())), (lo+h*(el[mp][vm.argmax()]+.5)).round(0).tolist(), 'glue face shear 2 mm avg', round(float(q5[nx].max()), 2), 'pull', round(float(av[nx, 1].max()), 2))
        if sd == 'R' or 'one' in nm:
            vv = PR(av)/20; o_ = []
            for i in np.argsort(-vv)[:20000]:
                if all(np.linalg.norm(cp[i]-c) > 9 for _, c in o_): o_.append((round(float(1/vv[i]), 2), cp[i]))
                if len(o_) == 6: break
            print('   pull spots', sd, [(a_, c.round(0).tolist()) for a_, c in o_])
        for k_, v, lim in (('pull', PR(av), 20.), ('layer', av[:, 1], 11.4), ('slip', np.hypot(av[:, 3], av[:, 4]), 11.4), ('cell', np.where(fl, PR(ce), 0), 20.), ('cell layer', np.where(fl, np.maximum(ce[:, 1], np.hypot(ce[:, 3], ce[:, 4])), 0), 11.4)):
            i = v.argmax(); sf = lim/max(v[i], 1e-9)
            if k_ not in best or sf < best[k_][0]: best[k_] = (round(float(sf), 2), sd, cp[i].round(1).tolist())
    print('  ', best, 'SF at 510 N bolt: x', round(float(max(T.max(), 1)/510), 2), flush=True); return res, best
z = np.zeros(3); fx = 91.7 if foot[0] < 100 else 67.7
for sgn in (1, -1): case(f'fore-aft {sgn}, two legs', [(sgn*fx, 0, 134)]*2)
case('side 1, two legs', [(0, 54, 89), (0, -54, 89)])
