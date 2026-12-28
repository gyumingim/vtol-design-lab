"""꺾쇠 B9 의 3차원 풀이 (정육면체 8점 요소, 관은 에폭시 층의 스프링으로 붙음. 뒤에 base / soft / dry5) -> out/elbow_fe.json.  GB=2.6 python ../runjob.py 13 elbow_fe.py 이름표 F|R 칸크기
하중 = 다리관에 발의 옆힘과 휨 (15 도마다 온 방향, 축 누름 있을 때와 없을 때), 가로관 안쪽 끝을 잡음. 다리관 끝면은 안 붙음 (두 칸 띄움). 응력은 2 mm 평균. 세기 PLA 20, 층 사이 11.4 (가정)"""
import legparts as LG; from body_lib import *; import scipy.sparse.linalg as sl, time, datetime; from scipy.ndimage import uniform_filter as uf; from matplotlib.path import Path as MP
HN, FV = LG.Q['load']['foot_h'], LG.Q['load']['foot_v']      # 발의 옆힘과 다리 축 힘 N. 휨은 다리관 끝 (s 13) 에서 Mt 가 되도록 관 끝에 힘과 휨을 같이 줌
GLUES = dict(보통=dict(E=2500., t=.15, KN=16667., KT=6173.), 단단=dict(E=3500., t=.10, KN=56000., KT=13000.), 무름=dict(E=1500., t=.30, KN=5000., KT=1850.))      # 에폭시 층의 스프링 N/mm3 (모두 가정, 시험 아님). 보통 = E 2500, G 926 / 단단 = E 3500 x 1.6 (옆으로 못 퍼짐), 판정은 이것으로 / 무름 = E 1500
GN_ = '무름' if 'soft' in sys.argv else '보통' if 'base' in sys.argv else '단단'; GLUE = GLUES[GN_]; DRY = 5. if 'dry5' in sys.argv else 0.; NOROOF = 'noroof' in sys.argv; ENDB = 'endbond' in sys.argv      # endbond = 다리관 끝면까지 바닥에 붙음 (바닥 모서리에 풀을 두르고 넣을 때)
     # dry5 = 입구 5 mm 에 풀이 안 묻음
def solve(m, i, h, Mt, loose=False, cad=None):      # loose: 다리관 접착이 다 떨어져 관이 벽을 누르기만 할 때 (가로관은 붙은 채)
    C, F_, u, L = LG.axis(i); M, _ = LG.frame(i); R = M[:, :3]; m = m.transform(np.c_[R.T, -R.T@C]); cad = cad.transform(np.c_[R.T, -R.T@C]); ul = R.T@u; T0 = LG.TU['leg_s0']; b = np.array(m.bounding_box())
    TE = LG.Q['elbow']['socket_s']+7.; leg = cyl(ul*(T0+(0 if ENDB else 2.3*h)), ul*(TE+2), 20.3)-cyl(ul*(T0-1), ul*(TE+3), 18.); bar = cyl((0, -60, 0), (0, 16, 0), 20.3)-cyl((0, -61, 0), (0, 17, 0), 14.); lo = np.minimum(b[:3], [-TE-2, -60, -13])-h; lo[1] = -58; hi = np.maximum(b[3:], [12, 17, 16])+h; n = np.ceil((hi-lo)/h).astype(int); xs = [lo[k]+h*(np.arange(n[k])+.5) for k in range(3)]
    def vox(q):
        o = np.zeros(n, bool); G = np.stack(np.meshgrid(xs[0], xs[1], indexing='ij'), -1).reshape(-1, 2)
        for k, z in enumerate(xs[2]): o[:, :, k] = (sum((MP(p).contains_points(G).astype(int) for p in q.slice(float(z)).to_polygons()), np.zeros(len(G), int)) % 2 == 1).reshape(n[0], n[1])
        return o
    V = np.zeros(n, np.int8); V[vox(m)] = 1; V[(V == 1) & ~vox(cad)] = 1 if loose else 0 if NOROOF else 4      # 4 = 진짜 모양에서는 틈이라 에폭시가 차는 칸 (위쪽 틈, 관 끝 둘레). noroof 는 빈 칸으로 둠
    V[vox(leg)] = 2; V[vox(bar)] = 3; g = np.stack(np.meshgrid(*xs, indexing='ij'), -1); V[(V == 2) & (g@ul > TE)] = 0
    nu = .35; gp = np.array([-1, 1])/np.sqrt(3); cn = np.array([[a, b_, c] for a in (0, 1) for b_ in (0, 1) for c in (0, 1)]); sg = 2*cn-1; D = np.zeros((6, 6)); mu = 1/(2*(1+nu)); D[:3, :3] = nu/((1+nu)*(1-2*nu)); D[range(3), range(3)] += 2*mu; D[range(3, 6), range(3, 6)] = mu
    def Bm(x):
        B = np.zeros((6, 24))
        for a in range(8): s = sg[a]; q = 1+s*x; X, Y, Z = np.array([s[0]*q[1]*q[2], s[1]*q[0]*q[2], s[2]*q[0]*q[1]])/8*2/h; B[:, 3*a:3*a+3] = [[X, 0, 0], [0, Y, 0], [0, 0, Z], [Y, X, 0], [0, Z, Y], [Z, 0, X]]
        return B
    Ke = sum(Bm(np.array(p)).T@D@Bm(np.array(p)) for p in ((a, b_, c) for a in gp for b_ in gp for c in gp))*(h/2)**3; el = np.argwhere(V > 0); N1 = n+1; nid = lambda q: (q[..., 0]*N1[1]+q[..., 1])*N1[2]+q[..., 2]; NT = int(np.prod(N1)); un, con = np.unique(nid(el[:, None]+cn[None])+NT*((V[tuple(el.T)] == 2) if loose else (V[tuple(el.T)] == 2)+2*(V[tuple(el.T)] == 3)).astype(np.int64)[:, None], return_inverse=True); con = con.reshape(-1, 8); nn = len(un); ed = (3*con[:, :, None]+np.arange(3)).reshape(-1, 24); mt_ = V[tuple(el.T)]; Ee = np.where(mt_ == 1, 2700., np.where(mt_ == 4, GLUE['E'], 70000.)); edf = ed.ravel()
    mul = lambda x: np.bincount(edf, ((x[ed]@Ke)*Ee[:, None]).ravel(), 3*nn); ug = un % NT; q = np.stack([ug//(N1[1]*N1[2]), ug//N1[2] % N1[1], ug % N1[2]], -1)*h+lo; fr = np.flatnonzero(np.repeat(q[:, 1] > lo[1]+.1, 3)); dg = 1/np.bincount(edf, (Ee[:, None]*np.diag(Ke)).ravel(), 3*nn)[fr]
    def Kf(x): y = np.zeros(3*nn); y[fr] = x.ravel(); return mul(y)[fr]
    if loose: return slip(locals())
    AR = {}      # 접착층: 관과 플라스틱이 맞닿은 칸 면마다 (넓이 x 면이 관 반지름 쪽을 보는 만큼) 을 네 점에 나눠, 반지름 쪽 E/t, 미끄럼 G/t 스프링으로 이음
    for ax in range(3):
        a_, b2 = [tuple(slice(None) if k != ax else sl_ for k in range(3)) for sl_ in (slice(None, -1), slice(1, None))]; dn_ = np.eye(3, dtype=int)[ax]
        for t_ in (2, 3):
            for P1, P2, sh in ((a_, b2, 1), (b2, a_, 0)):
                f_ = np.argwhere(np.isin(V[P1], (1, 4)) & (V[P2] == t_))      # f_ = 두 칸 가운데 앞 칸
                if len(f_): pt = np.argwhere(np.ones((2, 2))); cr = np.insert(pt, ax, 0, axis=1); nd = f_[:, None]+dn_+cr[None]; AR.setdefault(t_, []).append((nid(nd).ravel(), np.repeat(f_, 4, 0), np.full(4*len(f_), ax)))
    GA, GB_, GN, GW = [], [], [], []
    for t_, v in AR.items():
        I_, _, X_ = [np.concatenate(k) for k in zip(*v)]; ps = np.stack([I_//(N1[1]*N1[2]), I_//N1[2] % N1[1], I_ % N1[2]], -1)*h+lo; d_ = ul if t_ == 2 else np.array([0, 1., 0]); rd = ps-np.outer(ps@d_, d_); rd /= np.linalg.norm(rd, axis=1)[:, None]; w_ = h*h/4*np.abs(rd[range(len(rd)), X_]); e_ = (X_ == int(np.argmax(np.abs(ul)))) & (ps@ul < T0+1.01*h) & (t_ == 2) & ENDB; rd[e_] = -ul; w_ = np.where(e_, h*h/4*np.abs(ul).max(), w_); u_, iv = np.unique(I_, return_inverse=True); W_ = np.bincount(iv, w_); fi = np.zeros(len(u_), int); fi[iv] = np.arange(len(iv)); GA.append(np.searchsorted(un, u_)); GB_.append(np.searchsorted(un, u_+NT*(t_-1))); GN.append(rd[fi]); GW.append(W_)
    GA, GB_, GN, GW = [np.concatenate(k) for k in (GA, GB_, GN, GW)]; assert (un[GA] % NT == un[GB_] % NT).all() and (un[GB_] >= NT).all(); KN, KT = GLUE['KN'], GLUE['KT']; k_ = (un[GB_] >= 2*NT) | (q[GA]@ul < LG.Q['elbow']['socket_s']-DRY) | (DRY == 0); GA, GB_, GN, GW = GA[k_], GB_[k_], GN[k_], GW[k_]; print(f'  접착층 {GN_} {GLUE}, 마른 입구 {DRY:g} mm, 스프링 {KN:.0f} / {KT:.0f} N/mm3, 넓이 {GW.sum():.0f} mm2', flush=True)
    f_ = np.ones(len(GN)); WF = GW      # 두꺼운 풀은 칸 (4) 으로 들어 있으니 스프링은 어디나 얇은 층 하나
    def trac(Y): d = Y[GB_]-Y[GA]; dn = (d*GN).sum(1); return dn*KN*f_, (d-GN*dn[:, None])*KT*f_[:, None]
    def Kf(x):
        y = np.zeros(3*nn); y[fr] = x.ravel(); o = mul(y).reshape(-1, 3); a, b = trac(y.reshape(-1, 3)); F = (GN*a[:, None]+b)*WF[:, None]
        for k in range(3): o[:, k] += np.bincount(GB_, F[:, k], nn)-np.bincount(GA, F[:, k], nn)
        return o.ravel()[fr]
    dd = np.zeros((nn, 3)); k_ = (GN**2*(KN-KT)+KT)*GW[:, None]; np.add.at(dd, GA, k_); np.add.at(dd, GB_, k_); dg = 1/(1/dg+dd.ravel()[fr])
    A = sl.LinearOperator((len(fr),)*2, Kf); PR = [sl.LinearOperator(A.shape, lambda x: dg*x.ravel())]; PR = PR if 'jacobi' in sys.argv else [coarse(q, un//NT, h, con, Ke, Ee, fr, dg, A.shape, GA, GB_, GN, GW, KN, KT)]; c = g[tuple(el.T)]; en = np.unique(con[(V[tuple(el.T)] == 2) & (c@ul > TE-1.2*h)]); r = q[en]-np.outer(q[en]@ul, ul); e1 = np.array([0, 0, 1.]); O = {}
    k = mt_ == 1; ke = mt_ == 4; idx = tuple(el[k].T); w3 = max(3, int(round(2/h))); wt = np.zeros(tuple(n)); wt[idx] = 1; wm = np.maximum(box2(wt, h), 1e-9); se = float((q[en]@ul).mean()); AV = []; RAW = []; GT = []; EPX = []; ce_ = c[ke]
    for e in (e1, np.cross(ul, e1), None):      # 세 가지를 따로 풀고 더함: 앞뒤로 1, 옆으로 1, 다리 축으로 누름
        f = np.zeros((nn, 3)); t0 = time.time()
        if e is None: f[en] = -ul*FV/len(en)
        else: w = r@e; f[en] = np.outer(w/(w@w)*(Mt*1e3+HN*T0-HN*se), ul)-np.outer(np.full(len(en), HN/len(en)), e)      # Mt 는 다리관 끝 (s 13) 에서의 휨
        nit = [0]; x, info = sl.cg(A, f.ravel()[fr], rtol=1e-4, maxiter=8000, M=PR[0], callback=lambda _: nit.__setitem__(0, nit[0]+1)); assert info == 0; U = np.zeros(3*nn); U[fr] = x; S = (U[ed]@(D@Bm(np.zeros(3))).T)*Ee[:, None]; EPX.append(S[ke].T); S = S[k]; av = []
        for j in range(6): z = np.zeros(tuple(n)); z[idx] = S[:, j]; av.append((box2(z, h)/wm)[idx])
        AV.append(np.array(av)); RAW.append(S.T); a, b = trac(U.reshape(-1, 3)); GT.append(np.c_[a, b].T); print('풀림', round(time.time()-t0), 's,', nit[0], '번', flush=True)
    ck = c[k]; ij = ((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2))
    def p1(S):
        T = np.zeros((S.shape[1], 3, 3))
        for (a, b_), v in zip(ij, S): T[:, a, b_] = T[:, b_, a] = v
        return np.linalg.eigvalsh(T)[:, 2]
    for ax in (0., 1.):      # 축 힘이 없을 때와 있을 때
        for dg_ in range(0, 360, 15):      # 0 = 발을 인쇄 아래쪽 (-z) 으로 밂, 180 = 위쪽, 90 / 270 = 옆
            C_ = np.cos(np.radians(dg_)), np.sin(np.radians(dg_)), ax; S = sum(a*b_ for a, b_ in zip(C_, AV)); o = {}
            for lab, v, lim in (('가장 센 당김', p1(S), 20.), ('층 사이 당김', S[2], 11.4), ('층 사이 미끄럼', np.hypot(S[4], S[5]), 11.4)): j = int(np.argmax(v)); o[lab] = dict(MPa=round(float(v[j]), 2), SF=round(lim/float(v[j]), 2), xyz=ck[j].round(1).tolist(), s=round(float(ck[j]@ul), 1))
            S = sum(a*b_ for a, b_ in zip(C_, RAW))
            for lab, v, lim in (('칸 하나: 당김', p1(S), 20.), ('칸 하나: 층 사이 당김', S[2], 11.4), ('칸 하나: 층 사이 미끄럼', np.hypot(S[4], S[5]), 11.4)): j = int(np.argmax(v)); o[lab] = dict(MPa=round(float(v[j]), 2), SF=round(lim/float(v[j]), 2), xyz=ck[j].round(1).tolist(), s=round(float(ck[j]@ul), 1))
            S = sum(a*b_ for a, b_ in zip(C_, GT)); j, k_ = int(np.argmin(S[0])), int(np.argmax(np.linalg.norm(S[1:], axis=0))); o['접착층 떼는 힘'] = dict(MPa=round(float(-S[0, j]), 2), xyz=q[GA[j]].round(1).tolist()); o['접착층 미끄럼'] = dict(MPa=round(float(np.linalg.norm(S[1:, k_])), 2), xyz=q[GA[k_]].round(1).tolist())
            if ke.any(): v = p1(sum(a*b_ for a, b_ in zip(C_, EPX))); j = int(np.argmax(v)); o['에폭시 칸 하나: 당김'] = dict(MPa=round(float(v[j]), 2), xyz=ce_[j].round(1).tolist(), s=round(float(ce_[j]@ul), 1))
            O[f'{dg_} 도'+(' + 축 누름' if ax else '')] = o
    print(f'  평균 2.00 mm 상자 = 한 변 {2/h:.2f} 칸, 가운데 맞춤, 칸 {len(el)}')
    for lab in ('가장 센 당김', '층 사이 당김', '층 사이 미끄럼', '칸 하나: 당김', '칸 하나: 층 사이 당김', '칸 하나: 층 사이 미끄럼'): d = min(O, key=lambda d: O[d][lab]['SF']); print(' ', lab, d, O[d][lab], '| 네 방향', [O[f'{a} 도'][lab]['SF'] for a in (0, 90, 180, 270)], flush=True)
    for lab in ('접착층 떼는 힘', '접착층 미끄럼')+(('에폭시 칸 하나: 당김',) if ke.any() else ()): d = max(O, key=lambda d: O[d][lab]['MPa']); print(' ', lab, '(점 하나)', d, O[d][lab], flush=True)
    return O
def coarse(q, mat, h, con, Ke, Ee, fr, dg, shape, GA, GB, GN, GW, KN, KT, nb=8):
    """두 단계 사전조건: 재료마다 nb 칸 덩어리의 강체 움직임 6개로 거친 문제를 만들어 직접 풂. 답은 같고 (같은 잔차 기준) 되풀이만 줄어듦"""
    import scipy.sparse as sp; t0 = time.time(); nn = len(q); b = np.round((q-q.min(0))/h).astype(np.int64)//nb; k_ = b.max(0)+1; _, ag = np.unique(((mat*k_[0]+b[:, 0])*k_[1]+b[:, 1])*k_[2]+b[:, 2], return_inverse=True); ag = ag.ravel(); na = ag.max()+1; w = np.bincount(ag); c = np.stack([np.bincount(ag, q[:, j])/w for j in range(3)], 1); r = (q-c[ag])/(nb*h/2)
    R = np.zeros((nn, 3, 6)); R[:, range(3), range(3)] = 1; x, y, z = r.T; R[:, 1, 3], R[:, 2, 3] = -z, y; R[:, 0, 4], R[:, 2, 4] = z, -x; R[:, 0, 5], R[:, 1, 5] = -y, x
    fre = np.zeros(3*nn, bool); fre[fr] = True; R *= fre.reshape(nn, 3, 1); fx = ~fre.reshape(nn, 3).all(1); ca = ag[con]; e_ = np.flatnonzero((ca != ca[:, :1]).any(1) | fx[con].any(1)); n6 = 6*na; Ac = sp.csr_matrix((n6, n6)); ij = lambda a: (6*a[..., None]+np.arange(6))
    for i in range(0, len(e_), 4000):
        e = e_[i:i+4000]; B = np.zeros((len(e), 24, 48)); Re = R[con[e]]
        for a in range(8): B[:, 3*a:3*a+3, 6*a:6*a+6] = Re[:, a]
        M = np.matmul(B.transpose(0, 2, 1), np.matmul(Ke, B))*Ee[e, None, None]; I = ij(ca[e]).reshape(len(e), 48); Ac = Ac+sp.csr_matrix((M.ravel(), (np.repeat(I, 48, 1).ravel(), np.tile(I, (1, 48)).ravel())), (n6, n6))
    B = np.concatenate([R[GB], -R[GA]], 2); I = np.concatenate([ij(ag[GB]), ij(ag[GA])], 1); K = (GN[:, :, None]*GN[:, None]*(KN-KT)+np.eye(3)*KT)*GW[:, None, None]; M = np.matmul(B.transpose(0, 2, 1), np.matmul(K, B)); Ac = Ac+sp.csr_matrix((M.ravel(), (np.repeat(I, 12, 1).ravel(), np.tile(I, (1, 12)).ravel())), (n6, n6))
    d = Ac.diagonal(); Ac = (Ac+sp.diags(np.where(d > 0, d*1e-6, 1.))).tocsc(); lu = sl.splu(Ac, permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0., options=dict(SymmetricMode=True)); P = sp.csr_matrix((R.ravel(), np.repeat(ij(ag), 3, 0).ravel(), np.arange(0, 18*nn+1, 6)), (3*nn, n6))[fr]; PT = P.T.tocsr(); print(f'  거친 문제 {n6}, 인수 {lu.nnz/1e6:.1f} M, {time.time()-t0:.0f} s', flush=True)
    return sl.LinearOperator(shape, lambda x: dg*x.ravel()+P@lu.solve(PT@x.ravel()))
def slip(G):      # 관과 벽을 스프링으로 이음: 누를 때만 버팀. 미끄럼은 거의 안 잡음 (1 %, 떠다니지 않게)
    h, un, NT, q, nn, con, el, V, ul, lo, n, ed, Ee, D, Bm, mul, fr, dg, g, T0, Mt, TE = [G[k] for k in 'h un NT q nn con el V ul lo n ed Ee D Bm mul fr dg g T0 Mt TE'.split()]
    t = np.flatnonzero(un >= NT); pos = np.searchsorted(un, un[t]-NT); ok = (pos < nn) & (un[np.minimum(pos, nn-1)] == un[t]-NT); A_, B_ = t[ok], pos[ok]; ax = q[A_]@ul; rad = q[A_]-np.outer(ax, ul); R_ = np.linalg.norm(rad, axis=1); k_ = R_ > 9.; A_, B_, rad = A_[k_], B_[k_], rad[k_]/R_[k_, None]; kn = 2700*h*20.; c = g[tuple(el.T)]; en = np.unique(con[(V[tuple(el.T)] == 2) & (c@ul > TE-1.2*h)]); r = q[en]-np.outer(q[en]@ul, ul); se = float((q[en]@ul).mean()); e1 = np.array([0, 0, 1.]); e2 = np.cross(ul, e1); k = Ee == 2700.; idx = tuple(el[k].T); w3 = max(3, int(round(2/h))); wt = np.zeros(tuple(n)); wt[idx] = 1; wm = np.maximum(box2(wt, h), 1e-9); O = {}; act = np.ones(len(A_), bool)
    for dg_ in range(0, 360, 45):
        e = np.cos(np.radians(dg_))*e1+np.sin(np.radians(dg_))*e2; w = r@e; f = np.zeros((nn, 3)); f[en] = np.outer(w/(w@w)*(Mt*1e3+HN*T0-HN*se), ul)-np.outer(np.full(len(en), HN/len(en)), e); act[:] = True; x0 = None; t0 = time.time()
        for it in range(12):
            def full(x):
                y = np.zeros(3*nn); y[fr] = x.ravel(); o = mul(y).reshape(-1, 3); Y = y.reshape(-1, 3); d = Y[A_]-Y[B_]; dn = (d*rad).sum(1); F = rad*(dn*np.where(act, kn, 0.))[:, None]+.01*kn*(d-rad*dn[:, None]); np.add.at(o, A_, F); np.add.at(o, B_, -F); return o.ravel()[fr]
            dd = np.zeros((nn, 3)); np.add.at(dd, A_, kn*(rad**2*act[:, None]+.01)); np.add.at(dd, B_, kn*(rad**2*act[:, None]+.01)); pre = 1/(1/dg+dd.ravel()[fr]); x, info = sl.cg(sl.LinearOperator((len(fr),)*2, full), f.ravel()[fr], x0=x0, rtol=1e-4, maxiter=12000, M=sl.LinearOperator((len(fr),)*2, lambda x: pre*x.ravel())); assert info == 0; x0 = x; U = np.zeros(3*nn); U[fr] = x; Y = U.reshape(-1, 3); new = ((Y[A_]-Y[B_])*rad).sum(1) > 0; ch = int((new != act).sum()); act = new
            if ch <= max(3, len(A_)//200): break
        S = ((U[ed]@(D@Bm(np.zeros(3))).T)*Ee[:, None])[k]; av = []
        for j in range(6): z = np.zeros(tuple(n)); z[idx] = S[:, j]; av.append((box2(z, h)/wm)[idx])
        T = np.zeros((k.sum(), 3, 3))
        for (a, b_), v in zip(((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2)), av): T[:, a, b_] = T[:, b_, a] = v
        o = {}
        for lab, v, lim in (('가장 센 당김', np.linalg.eigvalsh(T)[:, 2], 20.), ('층 사이 당김', av[2], 11.4), ('층 사이 미끄럼', np.hypot(av[4], av[5]), 11.4)): j = int(np.argmax(v)); o[lab] = dict(MPa=round(float(v[j]), 2), SF=round(lim/float(v[j]), 2), xyz=c[k][j].round(1).tolist(), s=round(float(c[k][j]@ul), 1))
        O[f'{dg_} 도'] = o; print('  떨어진 관', dg_, f'{it+1}번, 바뀐 {ch}, {time.time()-t0:.0f} s', {a: (b['SF'], b['xyz'], b['s']) for a, b in o.items()}, flush=True)
    return O
if __name__ == '__main__':
    tag, c, h = sys.argv[1], sys.argv[2], float(sys.argv[3]); i = 'FR'.index(c); Mt = LG.Q['load']['elbow']; f = OUT/'elbow_fe.json'; lo_ = 'loose' in sys.argv; ov = {k: float(v) for k, v in (a.split('=') for a in sys.argv[4:] if '=' in a)}; m = load('B9'+c)      # 뒤에 socket_D=33 처럼 적으면 그 모양으로 새로 만들어 풂
    if ov: LG.TU.update({k: v for k, v in ov.items() if k in LG.TU}); LG.Q['elbow'].update({k: v for k, v in ov.items() if k not in LG.TU}); m = LG.B9(i)
    else: assert abs(LG.B9(i).volume()-m.volume())*RHO < .05, '저장된 부품이 지금 값과 다름'
    cad = m; e_ = LG.Q['elbow']; keep = e_['roof_gap'], e_['end_gap'], e_['end_ch']
    if keep[0] < 1: e_['roof_gap'] = e_['end_gap'] = e_['end_ch'] = 0.; m = LG.B9(i); e_['roof_gap'], e_['end_gap'], e_['end_ch'] = keep      # m = 틈 없는 모양. 진짜 모양 (cad) 과의 차이는 에폭시 칸이 됨
    r = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), M_Nm=Mt, cad_g=round(cad.volume()*RHO, 1), shape=ov or '저장된 부품', res=solve(m, i, h, Mt, lo_, cad)); print(tag, r['cad_g'], 'g'); J = json.load(open(f, encoding='utf8')) if f.exists() else {}; J[f'{tag} {c} {h:g}'+(' 떨어짐' if lo_ else '')+('' if GN_ == '단단' else ' '+GN_)+(' 마른입구' if DRY else '')+(' 빈지붕' if NOROOF else '')+(' 끝면붙음' if ENDB else '')+(' jacobi' if 'jacobi' in sys.argv else '')] = r; json.dump(J, open(f, 'w', encoding='utf8'), ensure_ascii=False, indent=1)
