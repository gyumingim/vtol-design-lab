"""안장 블록 B8F/B8R 의 입체 풀이 -> out/block_fe.json.  GB=2.6 python ../runjob.py 13 block_fe.py F|R 칸크기
부품은 G-code 에서 진짜 나온 플라스틱 (gcode_vox.py). 옆판 나사 M3 셋은 강철 봉 (판 겉면에서 물림, 머리 있음) 이고 벽을 누르기만 함. 판 쪽 면도 누르기만 함.
하중: 안장 볼트 둘이 너트를 밑으로 266 N 씩 당김. 또는 한 볼트가 당기고 반대쪽 끝을 안장이 같은 힘으로 밀어 올림 (배 껍질이 나누는 몫은 안 셈). 응력은 나온 플라스틱에 걸리는 값 (2 mm 창). 눌림 = 2.0 mm 깊이마다 (눌림_1mm2 = 1.2 mm 깊이) 나사가 벽을 미는 힘 / 지름 3"""
import legparts as LG, gcode_vox as GV; from body_lib import *; import scipy.sparse.linalg as sl, time, datetime; from scipy.ndimage import uniform_filter as uf, label
Q_ = LG.Q['load']['screw']; YP = LG.YP
FILL = 'nofill' not in sys.argv
def solve(c, h):
    i = 'FR'.index(c); n_ = 'B8'+c; K = IF['keel']['holes']; S = [(q['x'], q['z'], 46.9 if i == 0 else LG.BO['rear_seat'][0 if q['x'] < 290 else 1]) for q in K if q['k'].startswith(('앞다리',) if i == 0 else ('뒷다리', '꼬리관 뒤'))]+([tuple(LG.P['pin']['strip']['screw'])] if i else []); YF = lambda x: np.where((x > LG.P['pin']['strip']['x0']-.3) & (x < 342.3), YP+LG.P['pin']['relief']-.2, YP) if i else np.full(np.shape(x), YP)      # YF = 판이나 덧판의 겉면
    R, lo, h = GV.vox('10_블록', n_, h); R, lo = (R[:, ::-1, ::-1], np.array([lo[0], -(lo[1]+R.shape[1]*h), -(lo[2]+R.shape[2]*h)])) if i else (R, lo); R = np.minimum(R, 1.); R[R < .05] = 0; pad = int(np.ceil(1.2/h)); R = np.pad(R, ((0, 0), (0, 0), (pad, int(np.ceil(4/h))))); lo = lo-[0, 0, pad*h]; n = np.array(R.shape); g = [lo[k]+h*(np.arange(n[k])+.5) for k in range(3)]; X, Y, Z = np.meshgrid(*g, indexing='ij'); M = np.zeros(n, np.int8)      # 인쇄 자세 (x, -z, y)
    if FILL:      # 너트를 넣은 홈을 에폭시로 채움 (볼트 구멍은 빔). PLA 와 같은 굳기로 봄
        w = LG.BO['nut_w']/2
        for xb in LG.bolts(i): t_ = LG.BO['seat'][f'{xb:g}']+LG.BO['len']; k = (np.abs(X-xb) < w) & (Z > LG.YB-w/np.cos(np.pi/6)) & (Z < 49.4) & (-Y > t_-LG.BO['nut_h']) & (-Y < t_) & (np.hypot(X-xb, Z-LG.YB) > 2.25); R[k] = 1.
    lb, _ = label(R > 0, np.ones((3, 3, 3))); R[lb != np.argmax(np.bincount(lb[R > 0]))] = 0; M[R > 0] = 1
    dS = lambda x: LG.P['pin']['strip']['screw_d'] if i and x == LG.P['pin']['strip']['screw'][0] else 3.
    BU = LG.P['pin']['bush']; inb = lambda x, y: x in BU['x'] and y < LG.bushend(x)-.05      # 관을 끼운 깊이
    for x, z, ys in S:
      if x in BU['x']: M[(np.hypot(X-x, Y+z) < BU['hole']/2) & (Z < LG.bushend(x))] = 3      # 나사 + 알루미늄 관
    for x, z, ys in S: r = np.hypot(X-x, Y+z); r0 = dS(x)/2+.25; M[(r < r0) & (Z < ys+3) & (M != 3)] = 2; M[(r < r0+1) & (Z > ys) & (Z < ys+3)] = 2; M[(r >= r0) & (r < r0+1) & (Z > ys-1.01*h) & (Z < ys) & (M == 1)] = 1
    nu = .35; gp = np.array([-1, 1])/np.sqrt(3); cn = np.array([[a, b_, c_] for a in (0, 1) for b_ in (0, 1) for c_ in (0, 1)]); sg = 2*cn-1; D = np.zeros((6, 6)); mu = 1/(2*(1+nu)); D[:3, :3] = nu/((1+nu)*(1-2*nu)); D[range(3), range(3)] += 2*mu; D[range(3, 6), range(3, 6)] = mu
    def Bm(x):
        B = np.zeros((6, 24))
        for a in range(8): s = sg[a]; q = 1+s*x; X, Y, Z = np.array([s[0]*q[1]*q[2], s[1]*q[0]*q[2], s[2]*q[0]*q[1]])/8*2/h; B[:, 3*a:3*a+3] = [[X, 0, 0], [0, Y, 0], [0, 0, Z], [Y, X, 0], [0, Z, Y], [Z, 0, X]]
        return B
    Ke = sum(Bm(np.array(p)).T@D@Bm(np.array(p)) for p in ((a, b_, c_) for a in gp for b_ in gp for c_ in gp))*(h/2)**3; bs_ = M == 3; M[bs_] = 2; el = np.argwhere(M > 0); idx = tuple(el.T); mt = M[idx]; rho = np.where(mt == 1, R[idx], 0); E = np.where(mt == 1, 2700*rho, 200000*(3/3.5)**4); E[bs_[idx]] = 72000.; N1 = n+1; NT = int(np.prod(N1)); nid = lambda q: (q[..., 0]*N1[1]+q[..., 1])*N1[2]+q[..., 2]
    un, con = np.unique(nid(el[:, None]+cn[None])+NT*(mt == 2)[:, None], return_inverse=True); con = con.reshape(-1, 8); nn = len(un); ug = un % NT; q = np.stack([ug//(N1[1]*N1[2]), ug//N1[2] % N1[1], ug % N1[2]], -1)*h+lo; ed = (3*con[:, :, None]+np.arange(3)).reshape(-1, 24); edf = ed.ravel(); ce = lo+h*(el+.5); dg0 = np.bincount(edf, (E[:, None]*np.diag(Ke)).ravel(), 3*nn); mul = lambda x: np.bincount(edf, ((x[ed]@Ke)*E[:, None]).ravel(), 3*nn)
    st = un >= NT; t = np.flatnonzero(st); pos = np.minimum(np.searchsorted(un, un[t]-NT), nn-1); ok = un[pos] == un[t]-NT; A_, B_ = t[ok], pos[ok]; nr = np.zeros((len(A_), 3)); who = np.zeros(len(A_), int); hd = np.zeros(len(A_), bool)
    for j, (x, z, ys) in enumerate(S): r = q[A_][:, :2]-[x, -z]; d = np.hypot(*r.T); s_ = d < dS(x)/2+2.1; who[s_] = j; b = s_ & (np.abs(q[A_][:, 2]-ys) < .8*h) & (d > dS(x)/2+.4); hd |= b; nr[s_ & ~b, :2] = r[s_ & ~b]/np.maximum(d[s_ & ~b], .1)[:, None]; nr[b] = [0, 0, -1.]      # 나사가 이쪽으로 가면 누름
    yf = YF(q[:, 0]); fix = st & (q[:, 2] < yf+.1); face = np.flatnonzero(~st & (q[:, 2] < yf+.2+.6*h)); fr = np.flatnonzero(~np.repeat(fix, 3)); kn = 2700*h*20.; BO = LG.BO; O = {}
    def nut(xb): t = BO['seat'][f'{xb:g}']+BO['len']-BO['nut_h']; d = np.hypot(q[:, 0]-xb, q[:, 2]-LG.YB); g = np.flatnonzero(~st & (np.abs(q[:, 1]+t) < 1.01*h) & (d > 2.2) & (d < 3.7)); lev_ = q[g, 1].min(); g = g[q[g, 1] < lev_+.1*h] if len(g) else g; assert len(g) > 5, (xb, len(g)); return g
    xf, xr = LG.bolts(i); st_ = np.flatnonzero(~st); od = np.lexsort((-q[st_, 1], q[st_, 2], q[st_, 0])); w_ = q[st_][od]; low = st_[od][np.r_[True, (np.abs(np.diff(w_[:, [0, 2]], axis=0)) > .1*h).any(1)]]      # 줄마다 가장 아래 점
    for nm, who_, toe in (('볼트 둘 다', [xf, xr], None), (f'볼트 x {xr:g} 당김 + 앞 끝을 안장이 밀어 올림', [xr], lambda x: x < xf), (f'볼트 x {xf:g} 당김 + 뒤 끝을 안장이 밀어 올림', [xf], lambda x: x > xr)):
        f = np.zeros((nn, 3))
        for xb in who_: g_ = nut(xb); f[g_, 1] += Q_/len(g_)      # 밑 (-z) = +Y
        if toe is not None: g_ = low[toe(q[low, 0])]; f[g_, 1] -= Q_/len(g_)
        act = np.ones(len(A_), bool); af = np.ones(len(face), bool); x0 = None; t0 = time.time()
        for it in range(15):
            def full(x):
                y = np.zeros(3*nn); y[fr] = x.ravel(); o = mul(y).reshape(-1, 3); U = y.reshape(-1, 3); d = U[A_]-U[B_]; dn = (d*nr).sum(1); F = nr*(dn*act*kn)[:, None]+1e-7*kn*d; np.add.at(o, A_, F); np.add.at(o, B_, -F); o[face, 2] += U[face, 2]*af*kn; o[face, :2] += U[face, :2]*1e-6*kn; return o.ravel()[fr]
            dd = np.zeros((nn, 3)); w_ = kn*(nr**2*act[:, None]+1e-7); np.add.at(dd, A_, w_); np.add.at(dd, B_, w_); dd[face, 2] += af*kn; dd[face, :2] += 1e-6*kn; pre = 1/(dg0+dd.ravel())[fr]; L = lambda fn: sl.LinearOperator((len(fr),)*2, fn); x, info = sl.cg(L(full), f.ravel()[fr], x0=x0, rtol=1e-4, maxiter=20000, M=L(lambda x: pre*x.ravel())); assert info == 0; x0 = x; U = np.zeros(3*nn); U[fr] = x; U = U.reshape(-1, 3); dn = ((U[A_]-U[B_])*nr).sum(1); a2 = dn > 0; b2 = U[face, 2] < 0; ch = int((a2 != act).sum()+(b2 != af).sum()); act, af = a2, b2
            if ch <= 5: break
        F = np.where(act & ~hd, dn*kn, 0.)[:, None]*nr; br = {}; b1 = {}; tot = {}; mean_ = {}
        for j, (x, z, ys) in enumerate(S):
            g_ = who == j; y_ = q[A_][g_, 2]; y0_ = float(YF(np.array(x)))
            def peak(t):      # 점 층마다 맡는 깊이 (면에 있는 층은 반 칸) 를 더해 나눔
                b_ = 0.; ly = np.unique(np.round(y_, 3))
                for y0 in np.arange(y0_, max(ys-t, y0_)+.01, .25):
                    w_ = (y_ >= y0-.01) & (y_ < y0+t+.01); d_ = sum((h/2 if l < y0_+h/2 else h)*(BU['OD'] if inb(x, l) else dS(x)) for l in ly if y0-.01 <= l < y0+t+.01)      # 깊이 x 그 층의 지름 (관이 끝나는 곳에 걸치면 섞임)
                    if w_.any(): b_ = max(b_, float(np.hypot(*F[g_][w_][:, :2].sum(0)))/max(d_, h*dS(x)))
                return b_
            print(f'  x {x:g} 층마다 (깊이, 힘 N, 지름)', [(round(float(l-y0_), 2), round(float(np.hypot(*F[g_][np.abs(y_-l) < .01][:, :2].sum(0))), 1), BU['OD'] if inb(x, l) else dS(x)) for l in np.unique(np.round(y_, 3))], flush=True)
            br[f'x {x:g}'] = round(peak(2.), 2); b1[f'x {x:g}'] = round(peak(1.2), 2); mean_[f'x {x:g}'] = round(float(np.hypot(*F[g_][:, :2].sum(0)))/((BU['OD']-dS(x))*BU['L']*(x in BU['x']) + dS(x)*(ys-y0_) if x in BU['x'] else dS(x)*(ys-y0_)), 2); tot[f'x {x:g}'] = [round(float(v), 0) for v in F[g_].sum(0)[:2]]
        S_ = ((U.ravel()[ed]@(D@Bm(np.zeros(3))).T)*E[:, None])[mt == 1]; ix = tuple(el[mt == 1].T); w3 = max(3, int(round(2/h))); wr = np.zeros(tuple(n)); wr[ix] = rho[mt == 1]; wm = np.maximum(box2(wr, h), 1e-9); av = []
        for j in range(6): z_ = np.zeros(tuple(n)); z_[ix] = S_[:, j]; av.append((box2(z_, h)/wm)[ix])
        T = np.zeros((len(ix[0]), 3, 3)); cp = ce[mt == 1]
        for (a, b_), v in zip(((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2)), av): T[:, a, b_] = T[:, b_, a] = v
        o = dict(눌림_평균_MPa=mean_, 눌림_MPa=br, 눌림_1mm2_MPa=b1, 눌림_SF=round(20/max(br.values()), 2), 나사힘_xz=tot)
        for lab, v, lim in (('가장 센 당김', np.linalg.eigvalsh(T)[:, 2], 20.), ('층 사이 당김', av[2], 11.4), ('층 사이 미끄럼', np.hypot(av[4], av[5]), 11.4)): j = int(np.argmax(v)); o[lab] = dict(MPa=round(float(v[j]), 2), SF=round(lim/float(v[j]), 2), xyz=[round(float(k), 1) for k in (cp[j][0], cp[j][2], -cp[j][1])])
        T = np.zeros((len(ix[0]), 3, 3)); sr = [S_[:, j]/np.maximum(rho[mt == 1], .05) for j in range(6)]; full = rho[mt == 1] > .5      # 칸 하나: 반 넘게 찬 칸만 (가장자리의 조금 걸친 칸은 뺌)
        for (a, b_), v in zip(((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2)), sr): T[:, a, b_] = T[:, b_, a] = v
        for lab, v, lim in (('칸 하나: 당김', np.linalg.eigvalsh(T)[:, 2], 20.), ('칸 하나: 층 사이 당김', sr[2], 11.4), ('칸 하나: 층 사이 미끄럼', np.hypot(sr[4], sr[5]), 11.4)): v = np.where(full, v, 0); j = int(np.argmax(v)); o[lab] = dict(MPa=round(float(v[j]), 2), SF=round(lim/float(v[j]), 2), xyz=[round(float(k), 1) for k in (cp[j][0], cp[j][2], -cp[j][1])])
        o['평균'] = f'2.00 mm 상자 = 한 변 {2/h:.2f} 칸, 가운데 맞춤'
        O[nm] = o; print(n_, nm, len(el), '칸', f'{it+1}번, 바뀐 {ch}, {time.time()-t0:.0f} s', o, flush=True)
    return O
if __name__ == '__main__':
    c, h = sys.argv[1], float(sys.argv[2]); f = OUT/'block_fe.json'; r = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), cad_g=round(load('B8'+c).volume()*RHO, 1), res=solve(c, h)); J = json.load(open(f, encoding='utf8')) if f.exists() else {}; J[f'{c} {h:g}'+('' if FILL else ' 안 채움')] = r; json.dump(J, open(f, 'w', encoding='utf8'), ensure_ascii=False, indent=1)
