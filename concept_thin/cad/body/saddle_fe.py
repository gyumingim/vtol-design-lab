"""안장 B7 의 3차원 풀이 -> out/saddle_fe.json.  GB=2.6 python ../runjob.py 13 saddle_fe.py F|R 칸크기
가로관이 안장 입구를 누르는 힘은 seat() (틈 0.15, 스프링 바닥 위의 보) 에서 받아, 구멍 벽 120도에 코사인으로 나눠 건다. 위 = 지붕, 아래 = 관 밑 살.
잡는 자리: 볼트 머리 자리 (둘 다), 위로 누를 때는 B8 블록이 있는 y 32.6~49.5 의 윗면도. 배 껍질이 받쳐 주는 몫은 안 셈. y 0 은 대칭면. 응력은 2 mm 평균. 세기 PLA 20, 층 사이 (y 방향) 11.4 (가정)"""
from body_lib import *; import scipy.sparse.linalg as sl, time, datetime; from scipy.ndimage import uniform_filter as uf, label; from matplotlib.path import Path as MP; from scipy.linalg import solveh_banded
I_ = lambda D, d: np.pi*(D**4-d**4)/64; EC, EA = 70000., 69000.; Bar = lambda s: EC*I_(20, 18)+EA*I_(17.7, 14)
def seat(D, spans, EI, loads, x0, x1, gap=0., line=False):      # 관을 스프링 바닥 (1500~6000 N/mm/mm) 위의 보로 보고 누르는 힘의 최댓값 MPa. gap 이 있으면 한쪽으로만 닿음
    h = .25; x = np.arange(x0, x1+h/2, h); n = len(x); top = 0.; o = []
    for k0 in (1500., 3000., 6000.):
        k = np.zeros(n)
        for p, q in spans: k[(x >= p-1e-9) & (x <= q+1e-9)] = k0
        Kb = np.zeros((4, 2*n)); f = np.zeros(2*n); e_ = np.array([[12, 6*h, -12, 6*h], [6*h, 4*h*h, -6*h, 2*h*h], [-12, -6*h, 12, -6*h], [6*h, 2*h*h, -6*h, 4*h*h]])/h**3; ei = np.array([EI(v+h/2) for v in x[:-1]]); L_ = 2*np.arange(n-1)      # 띠 행렬 (아래쪽)
        for r in range(4):
            for c in range(r+1): np.add.at(Kb[r-c], L_+c, ei*e_[r, c])
        for p, (Fv, Mv) in loads.items(): i = int(round((p-x0)/h)); f[2*i] += Fv; f[2*i+1] += Mv
        s = (k > 0)*1.; g = np.zeros(n); d = 2*np.arange(n)
        for _ in range(200):
            K = Kb.copy(); K[0, d] += k*h*s+1e-3; b = f.copy(); b[d] += k*h*s*g; w_ = solveh_banded(K, b, lower=True)[::2]
            if not gap: break
            s2 = ((k > 0) & (np.abs(w_) > gap))*1.; g2 = np.sign(w_)*gap
            if (s2 == s).all() and (g2*s2 == g*s).all(): break
            s, g = s2, g2
        else: print('seat: 닿는 자리가 안 정해짐', k0, int((s2 != s).sum()), flush=True)
        top = max(top, float(np.abs(k*s*(w_-g)).max()/D))
        o.append(k*s*(w_-g))
    return (x, o) if line else top
def cases(Q_, n_c=33.):      # 관이 안장을 누르는 눌림 (두 다리 / 한 다리, 바닥 굳기 셋): 자리 x, [(이름, N/mm (+ 위))]
    FV = Q_['foot_v']; sp = [(-94, -94+n_c), (94-n_c, 94)]; Me = Q_['bar']*1e3-FV*66; o = []
    for nm, L in (('두 다리', {-160.: (FV, -Me), 160.: (FV, Me)}), ('한 다리', {160.: (FV, Me)})):
        x, q = seat(20, sp, Bar, L, -160, 160, .15, True); o += [(nm, v) for v in q]
    return x, o
def solve(m, i, h):
    import legparts as LG; xb, zb = LG.H['bar_x'][i], LG.H['bar_z'][i]; Q_ = LG.Q['load']; m = m^box((-200, 0, 0), (600, 120, 120)); b = np.array(m.bounding_box()); lo, hi = b[:3]-[h, 0, h], b[3:]+h; n = np.ceil((hi-lo)/h).astype(int); xs = [lo[k]+h*(np.arange(n[k])+.5) for k in range(3)]; V = np.zeros(n, bool); G = np.stack(np.meshgrid(xs[0], xs[1], indexing='ij'), -1).reshape(-1, 2)
    for k, z in enumerate(xs[2]): V[:, :, k] = (sum((MP(p).contains_points(G).astype(int) for p in m.slice(float(z)).to_polygons()), np.zeros(len(G), int)) % 2 == 1).reshape(n[0], n[1])
    lb, _ = label(V); V = lb == np.argmax(np.bincount(lb[V]))
    nu = .35; gp = np.array([-1, 1])/np.sqrt(3); cn = np.array([[a, b_, c] for a in (0, 1) for b_ in (0, 1) for c in (0, 1)]); sg = 2*cn-1; D = np.zeros((6, 6)); mu = 1/(2*(1+nu)); D[:3, :3] = nu/((1+nu)*(1-2*nu)); D[range(3), range(3)] += 2*mu; D[range(3, 6), range(3, 6)] = mu; D *= 2700.
    def Bm(x):
        B = np.zeros((6, 24))
        for a in range(8): s = sg[a]; q = 1+s*x; X, Y, Z = np.array([s[0]*q[1]*q[2], s[1]*q[0]*q[2], s[2]*q[0]*q[1]])/8*2/h; B[:, 3*a:3*a+3] = [[X, 0, 0], [0, Y, 0], [0, 0, Z], [Y, X, 0], [0, Z, Y], [Z, 0, X]]
        return B
    Ke = sum(Bm(np.array(p)).T@D@Bm(np.array(p)) for p in ((a, b_, c) for a in gp for b_ in gp for c in gp))*(h/2)**3; el = np.argwhere(V); N1 = n+1; nid = lambda q: (q[..., 0]*N1[1]+q[..., 1])*N1[2]+q[..., 2]; un, con = np.unique(nid(el[:, None]+cn[None]), return_inverse=True); con = con.reshape(-1, 8); nn = len(un); ed = (3*con[:, :, None]+np.arange(3)).reshape(-1, 24); edf = ed.ravel()
    mul = lambda x: np.bincount(edf, (x[ed]@Ke).ravel(), 3*nn); q = np.stack([un//(N1[1]*N1[2]), un//N1[2] % N1[1], un % N1[2]], -1)*h+lo; c = np.stack([xs[k][el[:, k]] for k in range(3)], -1); base = np.zeros((nn, 3), bool); base[q[:, 1] < lo[1]+.1, 1] = True
    for xx in LG.bolts(i): s = LG.BO['seat'][f'{xx:g}']; g = (np.hypot(q[:, 0]-xx, q[:, 1]-LG.YB) < 4.4) & (np.abs(q[:, 2]-s) < .8*h); assert g.sum() > 4, xx; base[g] = True
    top = np.zeros(nn, bool); u_ = V.copy(); u_[:, :, :-1] &= ~V[:, :, 1:]; t_ = u_[tuple(el.T)] & (c[:, 1] > 32.6) & (c[:, 1] < 49.5) & (c[:, 2] > zb+10); last = {tuple(el[e_][:2]): e_ for e_ in np.flatnonzero(t_)}      # 줄마다 가장 위 칸
    top[np.unique(con[list(last.values())][:, [1, 3, 5, 7]])] = True; rr = np.hypot(q[:, 0]-xb, q[:, 2]-zb); O = {}; Ld, qs = cases(Q_)
    for nm, sign in (('위로 (지붕)', 1.), ('아래로 (관 밑 살)', -1.)):
        best = None
        for cn_, v in qs:
            for side in (1, -1):
                y = Ld*side; w = np.where((y > 0) & (sign*v > 0), np.abs(v), 0.)*.25; mom = (w*(y-40)).sum()
                if best is None or mom > best[0]: best = (mom, cn_, y, w)
        _, cn_, y, w = best; an = np.arctan2(q[:, 0]-xb, sign*(q[:, 2]-zb)); f = np.zeros((nn, 3)); sel = (rr < 10.15+1.01*h) & (np.abs(an) < np.pi/3); lay = np.round((q[:, 1]-lo[1])/h).astype(int); by = np.bincount(np.clip(np.round((y-lo[1])/h).astype(int), 0, N1[1]), w, N1[1]+1)
        for j in np.flatnonzero(by > 0):
            jj = j; g = np.flatnonzero(sel & (lay == jj))
            while not len(g): jj -= 1; assert jj > 0; g = np.flatnonzero(sel & (lay == jj))
            c_ = np.cos(an[g]); r_ = np.c_[np.sin(an[g]), sign*np.cos(an[g])]*c_[:, None]; r_ *= by[j]/np.abs(r_[:, 1].sum()); f[g, 0] += r_[:, 0]; f[g, 2] += r_[:, 1]
        fix = base.copy()
        if sign > 0: fix[top, 2] = True
        fr = np.flatnonzero(~fix.ravel()); dg = 1/np.bincount(edf, np.tile(np.diag(Ke), len(el)), 3*nn)[fr]
        def Kf(x_): z_ = np.zeros(3*nn); z_[fr] = x_.ravel(); return mul(z_)[fr]
        A = sl.LinearOperator((len(fr),)*2, Kf); t0 = time.time(); x_, info = sl.cg(A, f.ravel()[fr], rtol=1e-5, maxiter=12000, M=sl.LinearOperator(A.shape, lambda x_: dg*x_.ravel())); assert info == 0; Uu = np.zeros(3*nn); Uu[fr] = x_; S = Uu[ed]@(D@Bm(np.zeros(3))).T
        idx = tuple(el.T); w3 = max(3, int(round(2.1/h)) | 1); wm = np.maximum(uf(V.astype(float), w3), 1e-9); av = []
        for j in range(6): z_ = np.zeros(tuple(n)); z_[idx] = S[:, j]; av.append((uf(z_, w3)/wm)[idx])
        T = np.zeros((len(el), 3, 3))
        for (a, b_), v in zip(((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2)), av): T[:, a, b_] = T[:, b_, a] = v
        p1 = np.linalg.eigvalsh(T)[:, 2]; mz = c[:, 1] > 78; o = dict(하중=f'{cn_}, 이쪽 안장에 {w.sum():.0f} N', 움직임=round(float(np.abs(Uu).max()), 2))
        for lab, v, lim in (('가장 센 당김', p1, 20.), ('입구 (y 78 밖) 당김', np.where(mz, p1, 0), 20.), ('층 사이 당김', av[1], 11.4), ('층 사이 미끄럼', np.hypot(av[3], av[4]), 11.4)): j = int(np.argmax(v)); o[lab] = dict(MPa=round(float(v[j]), 2), SF=round(lim/max(float(v[j]), 1e-3), 2), xyz=c[j].round(1).tolist())
        O[nm] = o; print(nm, len(el), '칸', round(time.time()-t0), 's', o, flush=True)
    return O
if __name__ == '__main__':
    c, h = sys.argv[1], float(sys.argv[2]); m = load('B7'+c); f = OUT/'saddle_fe.json'; r = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), cad_g=round(m.volume()*RHO, 1), res=solve(m, 'FR'.index(c), h)); J = json.load(open(f, encoding='utf8')) if f.exists() else {}; J[f'{c} {h:g}'] = r; json.dump(J, open(f, 'w', encoding='utf8'), ensure_ascii=False, indent=1)
