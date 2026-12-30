"""바깥 덧판 끝의 벗겨짐: 길이 x 두께 단면 (평면 변형) 을 풀까지 그물로 넣어 풂.
python runjob.py 15 plate_peel.py <풀 속 그물 mm> tap=10|0|20 tg=0.3 sup=0|1 [ti=2: 안쪽 덧판, 0 이면 판 한 장] [tp=2] [to=2.5] [a=0: 이미 떨어진 길이 mm]
왼쪽 끝을 당김 (카본에 고르게 1 MPa), 오른쪽은 가운데 대칭면. 값은 1 MPa 당: 실제 응력을 곱한다. 음수로 밀면 부호만 뒤집힌다.
sup=0: 옆으로 자유 (끝은 물려서 못 돌아감) = 시편과 같음. sup=1: 안쪽 면을 옆으로 못 움직이게 (C45 볼이 붙어 있는 자리) .
가정: 카본 직물 E1 55, E3 9, G13 4 GPa, nu .3 (층을 고르게 폄), 에폭시 E 2.7 GPa, nu .38, 모두 선형. 모서리는 특이점이라 한 칸 값은 그물에 따라 커짐: 2 mm 평균과 떨어짐 에너지 G 로 판단."""
import sys, json, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
h = float(sys.argv[1]); a_ = dict(q.split('=') for q in sys.argv[2:]); g = lambda k, d: float(a_.get(k, d)); tap, tg, sup, ti, tp, to, a0 = g('tap', 10), g('tg', .3), g('sup', 0), g('ti', 2), g('tp', 2), g('to', 2.5), g('a', 0); tmin = g('tmin', .3); LA, LD = g('la', 60), g('ld', 30)      # 덧판 앞 판 길이, 덧판 반길이
C = lambda E1, E3, G, n: np.linalg.inv(np.array([[1/E1-n*n/E1, -n/E1*(1+n), 0], [-n/E1*(1+n), 1/E3-n*n/E1, 0], [0, 0, 1/G]]))      # 평면 변형 (폭 방향 E2 = E1)
CC, CG = C(55e3, 9e3, 4e3, .3), None; n = .38; k = 2700/(1+n)/(1-2*n); CG = np.array([[k*(1-n), k*n, 0], [k*n, k*(1-n), 0], [0, 0, 2700/2/(1+n)]])
def solve(a):
    x = [0.]; s = h/2
    while x[-1] < max(tap, 4)+10+a0: x.append(x[-1]+h/2)
    while x[-1] < LD: s = min(s*1.15, 1.); x.append(x[-1]+s)
    x = np.array(x); xr = np.r_[x[x < LD-.3], LD]; xl = [0.]; s = h/2
    while xl[-1] > -LA: s = min(s*1.12, 1.); xl.append(xl[-1]-s)
    xs = np.unique(np.r_[np.array(xl)*(LA/-xl[-1]), xr]); nx = len(xs)
    lay = ([(ti, 'c', 12), (tg, 'g', max(2, round(tg/h)))] if ti else [])+[(tp, 'c', 14), (tg, 'g', max(4, round(tg/h))), (to, 'c', 14)]; ys, mt = [0.], []      # 덧판 층은 비스듬하면 두께를 줄여 맞춤 (기둥마다)
    for t, m, c in lay:
        q = np.linspace(0, 1, c+1)[1:]; q = 1-(1-q)**1.5 if m == 'c' and t == tp and len(mt) > (12 if ti else -1) else q; ys += list(ys[-1]+t*q); mt += [m]*c
    ys = np.array(ys); ny = len(ys); yb = ys[-1]-to; q = np.linspace(0, 1, 15)**1.4; ys[-15:] = yb+to*q; X = np.repeat(xs[:, None], ny, 1); Y = np.repeat(ys[None], nx, 0)
    td = np.clip(tmin+(to-tmin)*xs/tap, tmin, to) if tap else np.full(nx, to); td = np.where(xs < 0, tmin if tap else to, td); up = ys > yb+1e-9; Y[:, up] = yb+(ys[up]-yb)[None]*td[:, None]/to
    I, J = np.meshgrid(np.arange(nx-1), np.arange(ny-1), indexing='ij'); I, J = I.ravel(), J.ravel(); xm = (xs[I]+xs[I+1])/2; ig = ny-1-14-max(4, round(tg/h)); keep = (J < ig) | (xm > 0); keep &= ~((J == ny-1-15) & (xm < a) & (xm > 0))      # ig = 바깥 풀 첫 줄. a: 덧판 쪽 풀 한 줄을 뺌 = 떨어진 틈
    I, J = I[keep], J[keep]; N = lambda i, j: i*ny+j; E = np.stack([N(I, J), N(I+1, J), N(I+1, J+1), N(I, J+1)], 1); P = np.c_[X.ravel(), Y.ravel()]; D = np.where(np.array(mt)[J][:, None, None] == 'c', CC, CG)
    def Bm(r, s):
        dn = np.array([[-(1-s), 1-s, 1+s, -(1+s)], [-(1-r), -(1+r), 1+r, 1-r]])/4; Jc = np.einsum('ij,ejk->eik', dn, P[E]); de = np.linalg.det(Jc); d = np.einsum('eij,jk->eik', np.linalg.inv(Jc), dn); B = np.zeros((len(E), 3, 8)); B[:, 0, ::2] = d[:, 0]; B[:, 1, 1::2] = d[:, 1]; B[:, 2, ::2] = d[:, 1]; B[:, 2, 1::2] = d[:, 0]; return B, de, d, Jc
    K = 0; z = 3**-.5; J0 = np.einsum('ij,ejk->eik', np.array([[-1, 1, 1, -1], [-1, -1, 1, 1]])/4, P[E]); i0 = np.linalg.inv(J0); d0 = np.linalg.det(J0); Ka, Kb = 0, 0
    for r in (-z, z):
        for s in (-z, z):
            B, de, _, _ = Bm(r, s); G_ = np.zeros((len(E), 3, 4)); q = (d0/de)[:, None]*np.stack([i0[:, 0, 0]*r, i0[:, 1, 0]*r], 1); w = (d0/de)[:, None]*np.stack([i0[:, 0, 1]*s, i0[:, 1, 1]*s], 1)      # 굽힘을 맞추는 덧붙임 (QM6)
            for m, v in ((0, q), (2, w)): G_[:, 0, m] = v[:, 0]; G_[:, 1, m+1] = v[:, 1]; G_[:, 2, m] = v[:, 1]; G_[:, 2, m+1] = v[:, 0]
            K = K+np.einsum('eia,eij,ejb,e->eab', B, D, B, de); Ka = Ka+np.einsum('eia,eij,ejb,e->eab', B, D, G_, de); Kb = Kb+np.einsum('eia,eij,ejb,e->eab', G_, D, G_, de)
    K = K-Ka@np.linalg.inv(Kb)@Ka.transpose(0, 2, 1); d = np.stack([2*E, 2*E+1], -1).reshape(len(E), 8); n_ = 2*len(P); A = sp.coo_matrix((K.ravel(), (np.repeat(d, 8, 1).ravel(), np.tile(d, (1, 8)).ravel())), (n_, n_)).tocsr(); f = np.zeros(n_)
    BE = g('mom', 0); yt = ti+(tg if ti else 0)+tp      # mom=1: 당김 대신 굽힘. 옆판 겉면이 1 MPa (판 한 장, ti=0)
    l = np.nonzero(I == 0)[0]; col = np.arange(ny)[np.arange(ny) <= ig]; mts = np.array(mt)
    for j in range(ig): f[2*N(0, j)] -= (ys[j+1]-ys[j])/2*(mts[j] == 'c'); f[2*N(0, j+1)] -= (ys[j+1]-ys[j])/2*(mts[j] == 'c')
    if BE:
        f[:] = 0
        for j in range(ig):
            for q_ in (-z, z): y_ = (ys[j]+ys[j+1])/2+q_*(ys[j+1]-ys[j])/2; w_ = (ys[j+1]-ys[j])/2*(2*y_/yt-1); f[2*N(0, j)] -= w_*(1-q_)/2; f[2*N(0, j+1)] -= w_*(1+q_)/2
    fx = [2*N(nx-1, j) for j in range(ny)]+([2*N(i, 0)+1 for i in range(nx)] if sup else [2*N(0, j)+1 for j in col]+[]); use = np.unique(d); big = sp.lil_matrix((n_, n_)); T = None
    if BE: fx = [2*N(nx-1, j) for j in range(ny)]+[2*N(0, 0)+1]
    elif not sup:      # 왼쪽 끝: 고르게 당기되 돌아가지 못함 = 같은 u. 벌점으로 묶음. 두께 방향은 물린 만큼 그대로
        q = [2*N(0, j) for j in col]; m = len(q); W = 1e8*(np.eye(m)-1/m); A = A+sp.coo_matrix((W.ravel(), (np.repeat(q, m), np.tile(q, m))), (n_, n_)).tocsr(); fx = [2*N(nx-1, j) for j in range(ny)]+[2*N(0, 0)+1]
    fr = np.setdiff1d(use, fx); u = np.zeros(n_); u[fr] = sl.splu(A[fr][:, fr].tocsc()).solve(f[fr]); B, *_ = Bm(0, 0); S = np.einsum('eij,ejk,ek->ei', D, B, u[d]); return f@u, xs, I, J, ig, S, P[E].mean(1), mts, ny, u
U, xs, I, J, ig, S, c, mts, ny, u = solve(a0); ng = max(4, round(tg/h)); o = {}
for nm, q in (('풀', (J >= ig) & (J < ig+ng)), ('옆판 겉 0.15 mm', (J == ig-1))):
    for k_, m in (('벗김', 1), ('전단', 2)):
        xc = np.unique(c[q, 0]); v = np.array([S[q & (c[:, 0] == x_), m].mean() for x_ in xc]); w = np.array([xs[i+1]-xs[i] for i in np.unique(I[q])]); e = (xc > a0) if nm == '풀' else (xc > -3); xc, v, w = xc[e], v[e], w[e]; av = np.array([(v[abs(xc-x_) < 1]*w[abs(xc-x_) < 1]).sum()/w[abs(xc-x_) < 1].sum() for x_ in np.unique(np.clip(xc, xc[0]+1, xc[-1]-1))]); xx = np.unique(np.clip(xc, xc[0]+1, xc[-1]-1)); av5 = [(v[(xc >= x_) & (xc < x_+.5)]*w[(xc >= x_) & (xc < x_+.5)]).sum()/w[(xc >= x_) & (xc < x_+.5)].sum() for x_ in xc if x_ < xc[-1]-1]
        o[f'{nm} {k_}'] = {'2mm 평균 (가장 +, 자리)': [round(float(av.max()), 4), round(float(xx[av.argmax()]), 1)], '2mm 평균 (가장 -, 자리)': [round(float(av.min()), 4), round(float(xx[av.argmin()]), 1)], '0.5mm 평균 +/-': [round(float(max(av5)), 4), round(float(min(av5)), 4)], '한 칸 +/-': [round(float(v.max()), 4), round(float(v.min()), 4)]}
        if a_.get('prof') and nm == '풀': o[f'{nm} {k_}']['자리마다'] = [(p, round(float(np.interp(p, xc, v)), 4)) for p in (.1, .3, .5, 1, 2, 3, 5, 8, 10, 11, 12, 15, 20)]
b = J < ig; T_ = {}; q = b & (abs(c[:, 0]+1) < 1); o['끝 앞 1 mm 옆판 겉/안 x 응력'] = [round(float(S[(J == j) & q, 0].mean()), 3) for j in (ig-1, 0)]
da = .5; G = [(e, round(float((solve(e+da)[0]-solve(e)[0])/2/da)*1e3, 6)) for e in (a0, a0+2, a0+5)]; o['떨어짐 에너지 G (J/m2, 1 MPa 당) 떨어진 길이마다'] = G
print('h', h, a_, json.dumps(o, ensure_ascii=False), flush=True)
