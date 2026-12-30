"""안장 착지 풀이: 시간마다 푼 착지에서 짐 묶음의 바깥 끝 순간을 모두, 닿음까지 풀어 볼트 당김, 누름, 살의 여유를 모음 (pb4.py 가 만든 edge.json)"""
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
pad = int(np.ceil(6/h)); R = np.pad(R, ((0, 0), (0, pad), (0, 0))); n = np.array(R.shape); g = [lo[k]+h*(np.arange(n[k])+.5) for k in range(3)]; X, Y, Z = np.meshgrid(*g, indexing='ij'); rr = np.hypot(X-xb0, Z-zb0); tub = (rr < 10.1) & (rr > 7.); inn = rr <= 7.; R[inn] = 0; R[tub] = 0; R[R < float(opt.get('cut', .03))] = 0
from scipy.ndimage import label
lab, _ = label((R > 0) | tub); keep = lab == lab[tub][0]; R[~keep] = 0; E = np.where(tub, 70000., 2700.*R); el = np.argwhere(E > 0); mt = tub[tuple(el.T)]; Ee = E[tuple(el.T)]; N1 = n+1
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
    a = np.radians(a); ax = np.array([-np.sin(a), 0, np.cos(a)]); t = np.array([np.cos(a), 0, np.sin(a)]); rel = tq-[x, 31.5, z]; u, w = rel@t, rel@ax; U0, U1 = {328: (float(opt.get('u0', -16)), float(opt.get('u1', -6)))}.get(round(x), (-12, 12)); k = (u > U0-.2) & (u < U1+.2) & (tq[:, 1] > (float(opt.get('y0', 28.3)) if round(x) == 328 else 27)-.1) & (tq[:, 1] < (float(opt.get('y1', 34.5)) if round(x) == 328 else 36)+.1) & (w > -8) & (np.hypot(u, rel[:, 1]) > 2.4); wt = np.median(w[k]); k &= w > wt-1.7; C.append(tid[k]); print('pad', x, k.sum(), 'w', round(float(wt), 2))
    rel = q-[x, 31.5, z]; w = rel@ax; r = np.hypot(rel@t, rel[:, 1]); s = np.flatnonzero((np.abs(w-sw) < .75*h) & (r > 2.2) & (r < 4.4)); assert len(s) > 6, len(s); wall = np.flatnonzero((r < 2.3+h) & (w > sw) & (w < -1)); B_.append((s, wall, ax)); print('seat', len(s), 'wall', len(wall))
CN = np.concatenate(C); ci = np.repeat([0, 1], [len(c) for c in C]); nc = len(CN)
for (s, wall, ax) in B_: F += [vec(s, -ax), vec(wall, [1, 0, 0]), vec(wall, [0, 1, 0])]
en = np.flatnonzero((q[:, 1] > q[:, 1].max()-.1)); rx, rz = q[en, 0]-xb0, q[en, 2]-zb0; rx -= rx.mean(); rz -= rz.mean(); w = np.full(len(en), 1/len(en)); I = (rx**2+rz**2).sum(); f = []
for v in np.eye(3): f.append(vec(en, v, w))
m = np.zeros(3*nn); m[3*en+1] = -rz/(rz**2).sum(); f.append(m); m = np.zeros(3*nn); m[3*en] = rz/I; m[3*en+2] = -rx/I; f.append(m); m = np.zeros(3*nn); m[3*en+1] = rx/(rx**2).sum(); f.append(m)      # Mx: (y x Fz - z x Fy), My, Mz
BAL = [0., 0.]; LF = [-9.]; BR = []; AT = [(0.,), (0.,)]
_ij = np.round((q[CN][:, :2]-lo[:2])/h).astype(int); _in = [{(int(a), int(b)): i for i, (a, b) in enumerate(_ij) if ci[i] == c} for c in (0, 1)]; _tr = np.ones(len(CN))
for D_ in _in:      # 마디가 맡는 넓이 (네 칸 가운데 자리에 드는 몫)
    for (a, b), i in D_.items(): _tr[i] = sum(all((a+da*u, b+db*v) in D_ for u, v in ((1, 0), (0, 1), (1, 1))) for da in (1, -1) for db in (1, -1))/4
_tr = np.maximum(_tr, .25)
def bear(PC):      # 볼트 자리의 누름: 2h x 2h 넓이 평균의 가장 큰 값 MPa (앞, 뒤)
    o = []
    for c in (0, 1):
        for sd in (0, 1):
            v = PC[sd*(nb+nc)+nb:sd*(nb+nc)+nb+nc]/(_tr*h*h); D_ = _in[c]; best = 0.
            for (a, b) in D_:
                ks = [(D_.get((a+x_, b+y_)), (1-.5*abs(x_))*(1-.5*abs(y_))) for x_ in (-1, 0, 1) for y_ in (-1, 0, 1)]
                if all(k_[0] is not None for k_ in ks): bb_ = sum(v[k_[0]]*k_[1] for k_ in ks)/4; best = max(best, bb_); AT[c] = max(AT[c], (bb_, *q[CN][D_[(a, b)]][:2].round(1).tolist()))
            o.append(best)
    return max(o[:2]), max(o[2:])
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
rel = [np.array([q[c][:, 1]-31.5 for c in C[b:b+1]]).ravel() for b in (0, 1)]; yy = np.concatenate(rel); gap0 = np.concatenate([(lambda w: w.max()-w)((q[C[b]]-[bolts[b][0], 0, bolts[b][1]])@B_[b][2]) for b in (0, 1)]); gap0 = np.where(gap0 < h*1.01, 0, gap0-h)*(0 if opt.get('flat') else 1)      # 계단 한 칸은 없는 것으로 봄
area = np.array([24*9-16. if n_[2] == 'F' or b_ == 0 else (min(float(opt.get('u1', -6)), 12)-float(opt.get('u0', -16)))*(float(opt.get('y1', 34.5))-float(opt.get('y0', 28.3))) for b_ in (0, 1)]); kc = 2700/1.3*area[ci]/np.array([len(c) for c in C])[ci]; T3 = {'pull': 20., 'layer': 11.4, 'slip': 11.4}
def case(nm, legs, pts=None):      # legs = [오른 (Fx, Fy, Fz), 왼 (거울 좌표)] 발에 닿는 힘 N
    P = []
    for w_, L in enumerate(legs):
        L = np.array(L, float); fo_ = foot if pts is None else np.array(pts[w_])*[1, 1 if w_ == 0 else -1, 1]; r = np.array([fo_[0]-xb0, fo_[1]-q[:, 1].max(), fo_[2]-zb0])/1.; M = np.cross(r, L); P.append(np.r_[L, M])
    s, a = (P[0]+P[1])/2, (P[0]-P[1])/2; ps = np.zeros((2, nr)); ps[0, nb:nb+6] = s; ps[1, nb:nb+6] = a; m = nb+nc; ext = np.r_[Q['s']@ps[0]+Q['a']@ps[1], Q['s']@ps[0]-Q['a']@ps[1]]; S_, A_ = Q['s'][:, idx], Q['a'][:, idx]; H = np.block([[(S_+A_)/2, (S_-A_)/2], [(S_-A_)/2, (S_+A_)/2]]); isC = np.r_[np.zeros(nb, bool), np.ones(nc, bool)]; isC = np.r_[isC, isC]; seat = np.zeros(m, bool); seat[[0, 3]] = 1; seat = np.r_[seat, seat]; pd_ = np.r_[np.full(nb, -1), ci, np.full(nb, -1), np.where(ci >= 0, ci+2, 0)]; yr = np.r_[np.zeros(nb), yy, np.zeros(nb), yy]; g0 = np.r_[np.zeros(nb), gap0, np.zeros(nb), gap0]; kk = np.r_[np.full(nb, KB), kc, np.full(nb, KB), kc]
    prev = np.where(seat, -PRE, 0.); ext = ext+H@prev      # 미리 조인 힘 (볼트가 안장을 위로 당김)
    on = isC.copy()      # p: 덧힘. 닿음 p = -kc (uz - gap - th y), 볼트가 느슨하면 p = kb*(-u) 로 스프링을 지움 (seat 좌표는 축 아래쪽이 +)
    for it in range(60):
        k = np.flatnonzero(on); nk = len(k); AA = np.zeros((nk+4, nk+4)); bb = np.zeros(nk+4); AA[:nk, :nk] = H[np.ix_(k, k)]
        for i, c in enumerate(k):
            if isC[c]: AA[i, i] += 1/kk[c]; AA[i, nk+pd_[c]] = -yr[c]; bb[i] = -ext[c]+g0[c]; AA[nk+pd_[c], i] = yr[c]
            else: AA[i, i] -= 1/kk[c]; bb[i] = -ext[c]-PRE/kk[c]
        for j in range(4): AA[nk+j, nk+j] += KTH      # 발이 도는 각: KTH th = -sum(p y)
        sol = np.linalg.solve(AA, bb); p = np.zeros(2*m); p[k] = sol[:nk]; th = sol[nk:]; u = ext+H@p; new = on.copy(); cc = isC; new[cc] = np.where(on[cc], p[cc] < 0, (u-g0-np.where(isC, yr*th[np.maximum(pd_, 0)], 0))[cc] > 0); new[seat] = PRE+KB*u[seat] < 0
        if (new == on).all(): break
        on = new
    T = PRE+KB*u[seat]; T = np.where(on[seat], 0, T); push = [-p[(pd_ == j) & isC].sum() for j in range(4)]; PC = np.where(isC, -p, 0.); BR.append(bear(PC)); res = dict(pc=[[round(float((PC[pd_ == j]*np.r_[np.zeros(nb), q[CN][:, a_], np.zeros(nb), q[CN][:, a_]][pd_ == j]).sum()/max(push[j], 1e-9)), 1) for a_ in (0, 1)]+[round(float(np.sqrt(max((PC[pd_ == j]*(np.r_[np.zeros(nb), q[CN][:, 0], np.zeros(nb), q[CN][:, 0]][pd_ == j])**2).sum()/max(push[j], 1e-9)-((PC[pd_ == j]*np.r_[np.zeros(nb), q[CN][:, 0], np.zeros(nb), q[CN][:, 0]][pd_ == j]).sum()/max(push[j], 1e-9))**2, 0))), 1), round(float(PC[pd_ == j].max()/h**2), 1)] for j in range(4)], it=it, bolt=np.round(T).tolist(), push=np.round(push).tolist(), th_mrad=np.round(th*1e3, 2).tolist())
    bal = np.zeros((2, 6))      # reactions of bolts and pads, each side in its own mirrored frame
    for sd_ in (0, 1):
        w_u = u[sd_*m:sd_*m+nb]; co = -kb*w_u; co[[0, 3]] -= PRE; ls = on[sd_*m:sd_*m+nb]; co = np.where(ls, 0, co); rv = FB@co; np.add.at(rv, 3*CN+2, p[sd_*m+nb:(sd_+1)*m]); bal[sd_] = np.r_[rv.reshape(-1, 3).sum(0), mom(rv, xb0, zb0)]
    yb = q[:, 1].max(); ap = np.array([np.r_[P_[:3], P_[3:]+np.cross([0, yb, 0], P_[:3])] for P_ in P]); mir = np.array([1, -1, 1, -1, 1, -1]); A_all = ap[0]+ap[1]*mir; R_all = bal[0]+bal[1]*mir; err = A_all+R_all
    print('   balance, whole saddle: applied', (A_all/[1, 1, 1, 1e3, 1e3, 1e3]).round(1).tolist(), 'reactions', (R_all/[1, 1, 1, 1e3, 1e3, 1e3]).round(1).tolist()); fs = max(np.abs(ap[:, :3]).sum(), 1.); ms = max(np.abs(ap[:, 3:]).sum(), 1.); BAL[0] = max(BAL[0], np.linalg.norm(err[:3])/fs); BAL[1] = max(BAL[1], np.linalg.norm(err[3:])/ms); assert np.linalg.norm(err[:3]) < .02*fs and np.linalg.norm(err[3:]) < .02*ms, ('not in balance (2 %)', err.tolist())
    p_ = p+prev; ps[0, idx] = (p_[:m]+p_[m:])/2; ps[1, idx] = (p_[:m]-p_[m:])/2; us, ua = U['s']@ps[0], U['a']@ps[1]; LF[0] = max(LF[0], *[float((w_.reshape(-1, 3)[tid]@[0, 0, 1.])[(tq[:, 0] > 324) & (tq[:, 1] > 20) & (tq[:, 1] < 40)].max(initial=-9)) for w_ in (us+ua, us-ua)]); print('==', nm, res, 'z balance', round(float(sum(P[0][2:3])+P[1][2]+T.sum()-sum(push)))); best = {}
    for sd, uu in (('R', us+ua), ('L', us-ua)):
        st = (uu[ed]@(D@Bm(np.zeros(3))).T)*Ee[:, None]; pl = ~mt; ix = tuple(el[pl].T); rho = R[ix]; L_ = 2/h; r_ = max(0, int(np.ceil((L_-1)/2-1e-3))); w = np.clip((L_+1)/2-np.abs(np.arange(-r_, r_+1)), 0, 1.); w /= w.sum()
        def bx(v): a = np.zeros(tuple(n)); a[ix] = v; [a := c1(a, w, axis=k_, mode='constant') for k_ in range(3)]; return a[ix]
        wm = np.maximum(bx(np.ones(pl.sum())*rho), .15); av = np.stack([bx(st[pl][:, j]) for j in range(6)], 1)/wm[:, None]; cp = lo+h*(el[pl]+.5); PR = lambda s: np.linalg.eigvalsh(s[:, [0, 3, 5, 3, 1, 4, 5, 4, 2]].reshape(-1, 3, 3))[:, 2]; ce = st[pl]/np.maximum(rho, .05)[:, None]; fl = rho > .5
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
import json, io, contextlib
W = json.load(open('edge.json')); s_ = 'F' if foot[0] < 100 else 'R'; SM = {}; bx_ = [float(b[0]) for b in bolts]
for ks, L in W.items():
    if ks not in opt.get('rows', '0.15 0.4 3 F,0.15 0.4 3 R,0.15 0.6 3 R,0.15 0.5 3 R').replace('_', ' ').split(','): continue
    if ks.split()[3] != s_: continue
    B_x, P_x, mk, RC = {}, {}, {}, []
    for j_, w in enumerate(L):
        F_ = np.array(w['F']); F_[1, 1] *= -1; o_ = io.StringIO()
        with contextlib.redirect_stdout(o_): r_, b_ = case(f'{ks} {j_}', F_, w['R'])
        for k in range(4):      # 볼트: 오른쪽 앞, 뒤, 왼쪽 앞, 뒤
            x = bx_[k % 2]; B_x[x] = max(B_x.get(x, (0,)), (r_['bolt'][k], j_)); P_x[x] = max(P_x.get(x, (0,)), (r_['push'][k], j_))
        T_ = max(r_['bolt'])
        RC.append((T_, max(r_['push']), min(b_[m_][0] for m_ in ('pull', 'layer', 'slip')), min(b_[m_][0] for m_ in ('cell', 'cell layer')), r_['bolt'], r_['push'], r_['pc'], r_['th_mrad']))
        for m_, (sf, sd, at) in b_.items():
            if m_ not in mk or sf < mk[m_][0]: mk[m_] = (sf, sd, at, j_, T_, max(r_['push']))
    for k_ in (1, 3): pass
    # 뒤 볼트 자리의 가장 센 누름 다섯: 힘, 중심 x, y, 앞뒤 퍼짐, 칸 하나의 압력, 발이 도는 모멘트
    pk = sorted(((v[5][k_], *v[6][k_], v[7][k_], [round(t_) for t_ in v[4]], [round(t_) for t_ in v[5]]) for v in RC for k_ in (1, 3)), key=lambda t_: -t_[0])[:5]; print('  aft push N, centre x, y, spread x, cell MPa, foot turn mrad (x kth/1e3 = N mm), bolts, pushes', pk); al = [(v[5][k_], v[6][k_][0], v[6][k_][1]) for v in RC for k_ in (1, 3) if v[5][k_] > .5*pk[0][0]]; print('  over half the peak: centre x', min(a[1] for a in al), max(a[1] for a in al), 'y', min(a[2] for a in al), max(a[2] for a in al))
    print('  preload', PRE, 'highest rise of the saddle top behind x 324 (mm, gap 1.0)', round(LF[0], 2)); LF[0] = -9.; print('  bearing MPa mean over', 2*h, 'mm square, x 246, x 328:', np.round(np.max(BR, 0), 1).tolist(), 'at', AT); AT[:] = [(0.,), (0.,)]; BR.clear()
    SM[ks] = dict(n=len(L), bolt={str(k): v[0] for k, v in B_x.items()}, push={str(k): v[0] for k, v in P_x.items()}, marks=mk, F={str(v[3]): L[v[3]] for v in mk.values()}, F_bolt=[L[v[1]] for v in B_x.values()], rec=RC); print('##', ks, 'n', len(L), 'bolt', SM[ks]['bolt'], 'push', SM[ks]['push'], '|', {m_: v[0] for m_, v in mk.items()}, '|', {m_: (v[1], v[2], 'bolt', v[4], 'push', v[5]) for m_, v in mk.items()}, flush=True)
    for nm_, kk in (('mean over 2 mm', 2), ('one cell', 3)):
        lo_ = min(RC, key=lambda v: v[kk]*max(v[0], 1)); n4, n5 = sum(v[kk]*v[0] < 408 for v in RC), sum(v[kk]*v[0] < 510 for v in RC); ml = min(v[kk] for v in RC if v[kk]*v[0] < 510) if n5 else None; print('   scaled up until the saddle reaches its strength,', nm_, ': lowest bolt force then', round(lo_[kk]*lo_[0]), 'N (load x', lo_[kk], ', push', round(lo_[1]*lo_[kk]), ') | instants where the saddle goes before a 408 N bolt', n4, ', before a 510 N bolt', n5, 'of', len(RC), ', lowest load factor among those', ml, flush=True)
print('worst balance error, share of applied force, moment', [round(float(v), 4) for v in BAL]); json.dump(SM, open(f"edge_{opt.get('tag', 'x')}_{n_}_{hs}.json", 'w'), default=float)
