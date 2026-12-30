"""얇은 몸통 기체의 떨림 (플러터)·발산·흔들림·휨 어림. 계산일 뿐 잰 값 아님. python cad/runjob.py 15 flutter.py [표본 수]  ->  flutter.json
틀은 tools/flutter.py (12-24, Goland·Conner 검산) 의 보 요소와 Theodorsen 조각 공기힘을 그대로 쓰고, 시위가 변하는 날개라 지연 상태를 조각마다 두 개씩 둠 (R.T. Jones C(k)).
날개: 안쪽 스파 + 바깥 스파 (겹침 스프링) + PLA 껍질 (휨 일부, 닫힌 통 비틀림) + 뿌리 핀 비틀림 스프링 + 붐 앞뒤 팔 (관절 스프링, 모터·프롭) + 에일러론. 몸통은 자유 (대칭: 오르내림+피치, 반대칭: 구름).
꼬리: 꼬리관 Ø28/26 (x 330 에서 물림) + 블록 + V 판 (관 + 껍질) + 러더베이터. 몸통은 고정으로 봄.
안 넣은 것: 날개 앞뒤 휨, 붐 비틀림, 프롭 자이로·후류, 껍질 접힘, 유격의 비선형, 날개 끝 양력 줄어듦 (안 줄인 것이 안전쪽), 바깥 탄성축의 뒤젖힘 (곧은 축으로 봄)."""
import sys, json, pathlib, datetime, importlib.util, numpy as np
H_ = pathlib.Path(__file__).resolve().parent; sys.path[:0] = [str(H_)]
import geom as G, layout as X
_q = importlib.util.spec_from_file_location('flutter_base', H_.parent/'tools'/'flutter.py'); F = importlib.util.module_from_spec(_q); _q.loader.exec_module(F)
from scipy.linalg import eigh, eigvals
Ip, PI = F.Ip, np.pi; VNE, NEED = 100., 120.; CAP = 300.
L_ = json.load(open(H_/'layout.json', encoding='utf8')); p_ = L_['inputs']; PT, TG = X.points(p_, L_['items']); BY = p_['boom_y']/1e3; X0 = p_['spar'][0]/1e3; MT = L_['result']['mass']/1e3; SG = 9.81
ch = lambda y: np.array(G.at(y*1e3)[:2])/1e3      # 앞전 x, 시위 (m)
_s = {}
def sec(y, ail):      # 닫힌 통 넓이, 둘레 (m). ail = 경첩까지만
    k = round(y, 3), ail
    if k not in _s: le, c = ch(y); u, v = G.foil(y*1e3, G.at(y*1e3)[2]); m = G.U <= (.75 if ail else 1.); U = G.U[m]; _s[k] = (np.trapezoid((u-v)[m], U)*c*c*.95, (np.hypot(np.diff(u[m]), np.diff(U)).sum()+np.hypot(np.diff(v[m]), np.diff(U)).sum()+(u-v)[m][-1])*c)
    return _s[k]
def ks(P): H, dy, co, bs = P; return sum(d*(h.T@(np.outer(c[3], c[4])-c[2])@h) for h, d, c in zip(H, dy, co))      # 느린 공기힘 / V^2
def diverge(K, P): l = eigvals(K, ks(P)); l = l[np.isfinite(l)]; l = l.real[(np.abs(l.imag) < 1e-6*np.abs(l)) & (l.real > 0)]; return np.sqrt(l.min()) if len(l) else np.inf
def solve(M, K, P, V, zeta, extra=None, nm=9, wmin=9.):
    """P = (H [조각,3,n], dy, [strip3 계수], [b]). -> 플러터 m/s, Hz, 진동수"""
    n = min(nm, len(M)); w2, Q = eigh(K, M, subset_by_index=[0, n-1]); w = np.sqrt(np.clip(w2, 0, None)); H, dy, co, bs = P; Hq = H@Q; S = len(dy); Ma, Da, Ka = np.zeros((3, n, n)); R, Gq, Dq = np.zeros((3, S, n))
    for s in range(S): m, d, k, r, g, dd = co[s]; h = Hq[s]; Ma += dy[s]*h.T@m@h; Da += dy[s]*h.T@d@h; Ka += dy[s]*h.T@k@h; R[s] = dy[s]*r@h; Gq[s] = g@h; Dq[s] = dd@h
    if extra is not None: Ka = Ka+Q.T@extra[0]@Q; Da = Da+Q.T@extra[1]@Q
    Mi = np.linalg.inv(np.eye(n)+Ma); A1, A2, b1, b2 = .165, .335, .0455, .3; N = 2*n+2*S; Vf = ff = np.inf; last = None
    for v in V:
        L = np.zeros((N, N)); L[:n, n:2*n] = np.eye(n); L[n:2*n, :n] = Mi@(-np.diag(w2)-v*v*Ka+.5*v*v*R.T@Gq); L[n:2*n, n:2*n] = Mi@(-np.diag(2*zeta*w)-v*Da+.5*v*R.T@Dq); L[n:2*n, 2*n:2*n+S] = Mi@R.T*A1*v; L[n:2*n, 2*n+S:] = Mi@R.T*A2*v
        for j, bb in ((0, b1), (1, b2)): i = slice(2*n+j*S, 2*n+(j+1)*S); f = bb*v/bs; L[i, :n] = f[:,None]*v*Gq; L[i, n:2*n] = f[:,None]*Dq; L[i, i] = -np.diag(f)
        e = eigvals(L); o = e[np.abs(e.imag) > wmin]
        if len(o):
            q = o[o.real.argmax()]
            if q.real > 0: Vf = v if last is None else last[0]+(v-last[0])*(-last[1])/(q.real-last[1]); ff = abs(q.imag)/2/PI; break
            last = (v, q.real)
    return Vf, ff, w/2/PI
# --- 입력 범위 (가정). 비틀림배수 = 껍질 G 0.95 GPa 에 곱하는 값 (+-50 %)
WR = dict(E안쪽스파=(48, 66), E바깥스파=(55, 75), 비틀림배수=(.5, 1.5), 껍질휨E=(1.8, 3.2), 껍질휨몫=(0., 1.), 탄성축=(.30, .42), 핀스프링=(800, 2600), 스파겹침스프링=(600, 4000), 붐관절스프링=(400, 5000), 에일러론스프링=(1., 8.), 양력기울기=(.8, 1.), 감쇠=(.005, .02), 에일러론무게중심=(.013, .021), 붐무게=(.95, 1.08))
TR = dict(E관=(55, 75), G관=(3., 7.), 비틀림배수=(.5, 1.5), 껍질휨E=(1.8, 3.2), 껍질휨몫=(.3, 1.), 탄성축=(.28, .42), 판굽힘스프링=(80, 1200), 판비틀림스프링=(50, 900), 러더스프링=(.7, 4.), 몸통굽힘스프링=(1500, 12000), 몸통비틀림스프링=(300, 3000), 양력기울기=(.75, 1.), 감쇠=(.005, .02), 러더무게중심=(.013, .019))
F.LOG = {k for k in list(WR)+list(TR) if '스프링' in k}; mid = F.mid
UN = '스프링 N·m/rad, E·G GPa, 탄성축 = 시위 비 (바깥 날개. 안쪽은 스파 자리), 무게중심 = 경첩 뒤 m, 감쇠 = 임계 비'
gm = lambda *k: sum(i['m'] for i in L_['items'] if any(i['n'].startswith(a) for a in k))/2e3      # 한쪽 kg
def wingsys(p, bc, freeB=False, phone=0., balance=0.):
    y = np.array([0, .0315, .115, .17, .23, .30, BY, .45, .51, .56, .616, .70, .78, .86, .96, 1.]); J = 6; ga = p.get('에일러론GJ'); YA = np.array([.56, .624, .69, .76, .83, .90, .96]); B = F.Beam(y, 5+(len(YA) if ga else 0), joint=J); S = B.S; ib, i1, i2, ith, _ = [B.ex+k for k in range(5)]      # 에일러론GJ (N·m²) 를 주면 에일러론이 비틀림. 서보는 y 624. 안 주면 전처럼 단단함
    le, c = ch(.65); xo = le+p['탄성축']*c; xe = lambda q: X0 if q < BY else xo; E = np.eye(S.n); L = y[J+1]-y[J]      # 이음 마디의 w 는 안쪽 축 값, 바깥 첫 요소에서 옮김
    for e in range(len(y)-1):
        ym = (y[e]+y[e+1])/2; A, per = sec(ym, .56 < ym < .96); t = (1.0 if ym < .411 else .5)*1e-3; GJ = 4*A*A*t/per*.95e9*p['비틀림배수']*(.7 if .60 < ym < .64 else 1) if ym > .115 else 1e-3; sk = p['껍질휨E']*1e9*per*t*(.045*ch(ym)[1])**2*p['껍질휨몫'] if ym > .115 else 0
        for k_, a_, b_ in (('비틀림411', .40, .45), ('비틀림645', .616, .70)):      # 이음의 비틀림 스프링 (주면) 을 그 요소에 직렬로
            if k_ in p and a_ < ym < b_: GJ = 1/(1/GJ+1/(p[k_]*(y[e+1]-y[e])))
        o = p['E바깥스파']*1e9*Ip(16, 14)*1e-12; EI = max((p['E안쪽스파']*1e9*Ip(20, 16)*1e-12 if ym < BY else o if ym < .904 else 0)+sk+(.5*o if .301 < ym < BY else 0), 2.); B.el(e, EI, GJ)
        if e == J: i = B.idx[e]; b_ = F.bend(L, EI); S.K[np.ix_(i, i)] -= b_; Tj = E[list(i)].copy(); Tj[0, 3*J+2] = xo-X0; S.K += Tj.T@b_@Tj
    def rows(q):      # 자기 축 (xe) 의 w, θ
        w, t = B.rows(q)
        if y[J] <= q < y[J+1]: w = w+F.herm((q-y[J])/L, L)[0]*(xo-X0)*E[3*J+2]
        return w, t
    def lump(m, x, q, k=0.): w, t = rows(q); S.m(m, w+(x-xe(q))*t, k*t)
    S.k(p['스파겹침스프링'], E[3*B.N]-E[3*J+1]); S.k(p['핀스프링'], E[8]-E[ith]); [S.k(1e-2, E[3*k+2]-E[8]) for k in (0, 1)]      # 껍질 비틀림 -> 핀 -> 몸통 피치
    def dist(y0, y1, m, fx, k, n=10, rel=True): q = y0+(np.arange(n)+.5)/n*(y1-y0); cw = np.array([ch(a)[1] for a in q]); [lump(m*a/cw.sum(), fx(b), b, k*a if rel else k) for a, b in zip(cw, q)]
    cf = lambda f: (lambda q: ch(q)[0]+f*ch(q)[1]); ma = .0389
    dist(.115, .355, .306, cf(.42), .27); dist(.355, .411, .143, lambda q: .224, .055, 3, False)
    for a, b, m in ((.411, .645, .1328), (.645, .82, .072), (.82, 1., .0635)): dist(a, b, m, cf(.40 if a < .5 else .37), .23)
    ou = p_['outer']; dist(.115, .45, .079*.75, lambda q: X0, .007, rel=False); dist(.301, .904, .0442, lambda q: (ou['a'][0]+(q*1e3-ou['a'][1])/(ou['b'][1]-ou['a'][1])*(ou['b'][0]-ou['a'][0]))/1e3, .006, rel=False); dist(.115, .237, .02, lambda q: .286, .005, 4, False); lump(.0236, .289, .62, .01); lump(.0195, .19, .66, .01)      # 피토는 오른쪽만이라 반
    wb, tb = B.rows(BY); EIb = 62e9*Ip(25, 23)*1e-12; hub = (.137, .307); tip = (p_['xf']/1e3, p_['xr']/1e3); jx = [q/1e3 for q in p_['joint']]; S.m(.0257, wb, .05*tb)      # 덧관, 허브 쪽 선 (ESC 는 붐 밖, 12-28. 무게 12-30: C1+C2 306, C3 143, 덧관·테이프·플러그·선 가운데 팔에 안 든 몫 25.7)
    for k, (iq, sg) in enumerate(((i1, -1), (i2, 1))):      # 붐 팔 하나 = 휨 자유도 하나 (끝 처짐)
        Lb = abs(tip[k]-hub[k]); a = abs(jx[k]-hub[k]); kj = p['붐관절스프링']; fl = Lb**3/3/EIb+(Lb-a)**2/kj; shp = lambda s: ((s*s*(3*Lb-s)/6/EIb)+max(s-a, 0)*(Lb-a)/kj)/fl; S.k(1/fl, E[iq])
        for m, s in [(.2437, Lb), (.0365, Lb-(.07, .085)[k]), (.082, a)]+[((.113*Lb+.034)/6, Lb*(u+.5)/6) for u in range(6)]: S.m(m*p['붐무게'], wb+(hub[k]+sg*s-X0)*tb+shp(s)*E[iq], (.02 if s == Lb else 0)*tb)
    rc = p['에일러론무게중심']; mA = ma*p.get('에일러론무게', 1.); rb = (lambda q: sum(np.interp(q, YA, np.eye(len(YA))[k])*E[B.ex+5+k] for k in range(len(YA)))) if ga else (lambda q: E[ib])
    if ga: [S.k(ga/(b-a), E[B.ex+6+k]-E[B.ex+5+k]) for k, (a, b) in enumerate(zip(YA[:-1], YA[1:]))]
    for q in np.linspace(.57, .95, 9): w, t = rows(q); h = ch(q)[0]+.75*ch(q)[1]-xe(q); S.m(mA/9, w+(h+rc)*t+rc*rb(q), .012*(t+rb(q))); S.m(mA*rc*balance/.015/9, w+(h-.015)*t-.015*rb(q))
    S.k(1e-3 if freeB else p['에일러론스프링'], rb(.624))
    core = ~(((TG == 'boom') | (TG == 'wing')) & (np.abs(PT[:,2]) > .11)); m, x, z = PT[core,0]/2, PT[core,1], PT[core,3]; mc = m.sum(); xc = (m*x).sum()/mc; drop = {B.ex+4} | ({ib} if ga else set()); extra = None; wf, tf = E[3], E[ith]; T = np.eye(S.n)
    if bc == '대칭':
        drop.add(1); S.m(mc, wf+(xc-X0)*tf); S.M += ((m*(x-xc)**2).sum()+mc*.02**2)*np.outer(tf, tf); S.m(phone/2, wf+(.15-X0)*tf); kt = .5*F.RHO*.14*.36*np.cos(np.radians(p_['tail']['G']))**2*2.8; q = wf+(.93-X0)*tf; extra = [kt*np.outer(q, .65*tf), kt*np.outer(q, q)]
    else: T[3, :] = 0; T[3, 1] = .0315; S.M[1, 1] += (m*(PT[core,2]**2+(z-.066)**2)).sum()+.003+phone/2*.03**2; drop |= {0, 3, ith}      # 구름 φ = 가운데 기울기
    keep = [k for k in range(S.n) if k not in drop]; T = T[:, keep]; ya = np.r_[np.linspace(.03, .411, 9), np.linspace(.411, 1., 16)[1:]]; yc = (ya[1:]+ya[:-1])/2; H = np.zeros((len(yc), 3, S.n)); co, bs = [], []
    for s, q in enumerate(yc):
        le, c = ch(q); H[s, 0], H[s, 1] = rows(q)
        if q < .115: H[s, 0], H[s, 1] = (wf, tf) if bc == '대칭' else (q*E[1], 0*tf)
        if .56 <= q <= .96: H[s, 2] = rb(q)
        co.append(F.strip3(2*(xe(q)-le)/c-1, .5, c/2, p['양력기울기'])); bs.append(c/2)
    r = lambda M: T.T@M@T; M = r(S.M); Ks = r(S.K); return dict(M=M+1e-9*np.eye(len(M)), K=(Ks+Ks.T)/2, P=(H@T, np.diff(ya), co, np.array(bs)), extra=None if extra is None else [r(q) for q in extra], T=T, rows=rows, xe=xe, xo=xo, yc=yc, ib=ib, ith=ith, i1=i1, i2=i2, B=B, keep=keep, E=E, mc=mc, S=S)
def clampdiv(s): k = [i for i, d in enumerate(s['keep']) if d not in (1, 3, s['ith'])]; H, dy, co, bs = s['P']; return diverge(s['K'][np.ix_(k, k)], (H[:, :, k], dy, co, bs))
VG = np.concatenate([np.arange(5, 48, 2.5), np.arange(48, 90, 5.)])
def wing(p, bc='대칭', **k): s = wingsys(p, bc, **k); a = solve(s['M'], s['K'], s['P'], VG, p['감쇠'], s['extra'], nm=14 if '에일러론GJ' in p else 9); return a[0], a[1], clampdiv(s), a[2]      # 발산은 몸통을 잡은 값 (안전쪽)
def tail(p, bc='대칭', freeB=False, balance=0.):
    """V 판 하나 + 꼬리관 반쪽. tools/flutter.py tail() 에 새 치수 (벌림 36도, 관 Ø28/26, 시위 평균 140, 끝 360)"""
    c, s0, s1 = .14, .048, .36; XL = .8785; y = np.linspace(s0, s1, 10); ea = p['탄성축']*c; B = F.Beam(y, 5); S = B.S; ib, iz, ith, iph = [B.ex+k for k in range(4)]; tw = .5e-3
    for e in range(len(y)-1): ym = (y[e]+y[e+1])/2; GJ = 4*(1.05e-3)**2*tw/.2*.95e9*p['비틀림배수']*.8+(p['G관']*1e9*2*Ip(10, 8)*1e-12 if ym < .239 else 0); B.el(e, p['껍질휨E']*1e9*.2*tw*.0046**2*p['껍질휨몫']+(p['E관']*1e9*(Ip(10, 8) if ym < .239 else 0)*1e-12), GJ)
    e_ = np.eye(S.n); S.k(p['판굽힘스프링'], e_[1]); S.k(p['판비틀림스프링'], e_[2]); S.K[0, 0] += 1e8; S.k(1e-3 if freeB else p['러더스프링'], e_[ib]); g = np.radians(36); cg, sg = np.cos(g), np.sin(g); xr = .890
    def rig(x, s):
        n, t, a = np.zeros((3, S.n))
        if bc == '대칭': n[iz] = cg; n[ith] = -(x-xr)*cg; t[iz] = sg; t[ith] = -(x-xr)*sg; a[ith] = cg
        else: n[iz] = -sg; n[ith] = -(x-xr)*sg; n[iph] = s; t[iz] = cg; t[ith] = (x-xr)*cg; a[ith] = sg
        return n, t, a
    def lump(s, m, x, k): w, t = B.rows(s); n, tt, a = rig(x, s); S.m(m, w+(x-XL-ea)*t-n, tt, k*(t+a))
    def dist(a, b, m, x, k, n=8): [lump(q, m/n, x, k) for q in a+(np.arange(n)+.5)/n*(b-a)]
    dist(.048, .204, .0507, .915, .03); dist(.204, .36, .0341, .930, .028); dist(.048, .239, .0149, .910, .003); lump(.104, .013, .945, .006); dist(.05, .355, .0055, .9735, .001); mr = .0263; rc = p['러더무게중심']; hx = .9765
    for s in np.linspace(.065, .345, 10):
        w, t = B.rows(s); n, tt, a = rig(hx+rc, s); S.m(mr/10, w+(hx+rc-XL-ea)*t+rc*e_[ib]-n, tt, .012*(t+a+e_[ib])); n, tt, a = rig(hx-.015, s); S.m(mr*rc*balance/.015/10, w+(hx-.015-XL-ea)*t-.015*e_[ib]-n, tt)
    L1, L2 = .130, .435; E1 = p['E관']*1e9*Ip(28, 24)*1e-12; E2 = p['E관']*1e9*Ip(28, 26)*1e-12; Fx = np.zeros((2, 2))      # 관: x 330~460 두 겹, 460~895. 겉 덧관 (x 230~335) 은 물린 자리 앞이라 여기 안 들어감 (330~335 5 mm 는 안 셈)
    for a, b, EI in ((0, L1, E1), (L1, L1+L2, E2)): q = np.linspace(a, b, 60); r = np.c_[L1+L2-q, np.ones(60)]; Fx += np.trapezoid(r[:,:,None]*r[:,None,:], q, axis=0)/EI
    r = np.array([L1+L2, 1.]); Fx += np.outer(r, r)/p['몸통굽힘스프링']; Kt = np.linalg.inv(Fx)/2; sgn = -1 if bc == '대칭' else 1; Qd = np.diag([1., sgn]); S.K[np.ix_([iz, ith], [iz, ith])] += Qd@Kt@Qd
    for m, x, k in ((.0564/2+.0056, .917, .035), (.0885/2*.3+.005, .85, .03)): S.m(m, e_[iz]+sgn*(x-xr)*e_[ith], k*e_[ith])
    drop = {S.n-1, 3*B.N}
    if bc == '대칭': drop.add(iph)
    else: GJ = p['G관']*1e9*2e-12; S.k(.5/(L1/GJ/Ip(28, 24)+L2/GJ/Ip(28, 26)+1/p['몸통비틀림스프링']), e_[iph]); S.m(.0564/2, .02*e_[iph])
    keep = [i for i in range(S.n) if i not in drop]; ya = np.linspace(s0, s1, 17); ym = (ya[1:]+ya[:-1])/2; H = np.zeros((16, 3, S.n))
    for i, s in enumerate(ym): w, t = B.rows(s); n, _, a = rig(XL+ea, s); H[i, 0] = w-n; H[i, 1] = t+a; H[i, 2, ib] = 1
    ix = np.ix_(keep, keep); P = (H[:, :, keep], np.diff(ya), [F.strip3(2*p['탄성축']-1, .4, c/2, p['양력기울기'])]*16, np.full(16, c/2)); a = solve(S.M[ix]+1e-10*np.eye(len(keep)), S.K[ix], P, VG, p['감쇠']); return a[0], a[1], diverge(S.K[ix], P), a[2]
def summ(fn, R, n, fix=None, **kw):
    from scipy.stats import spearmanr
    P = [dict(q, **(fix or {})) for q in F.lhs(R, n)]; r = [fn(q, **kw) for q in P]; vf, ff, vd = [np.array([x[i] for x in r], float) for i in range(3)]; vf, vd = vf*3.6, vd*3.6; cl = lambda v: None if not np.isfinite(v) or v > CAP else round(float(v)); fr = np.array([x[3][:8] for x in r]); q = lambda v, a: cl(np.quantile(v, a, method='lower')); i = int(vf.argmin())
    o = dict(n=n, flutter_kmh=dict(min=cl(vf.min()), p5=q(vf, .05), mid=q(vf, .5)), diverge_kmh=dict(min=cl(vd.min()), p5=q(vd, .05), mid=q(vd, .5)), below_120=round(float((np.minimum(vf, vd) < NEED).mean()), 3), Hz=[[round(float(v), 1) for v in np.quantile(fr[:,k], (.05, .5, .95))] for k in range(fr.shape[1])], flutter_Hz=round(float(np.median(ff[vf < CAP])), 1) if (vf < CAP).any() else None)
    if vf[i] < CAP: o['worst'] = {k: float(f'{v:.3g}') for k, v in P[i].items()}; o['drivers'] = dict(sorted(((k, round(float(spearmanr([a[k] for a in P], np.minimum(vf, CAP)).statistic), 2)) for k in R if k not in (fix or {})), key=lambda t: -abs(t[1]))[:4])
    return o
def verify():      # Goland 외팔 날개를 새 solve() 로
    L, c, EI, GJ, m, Ia, xea, xcg = 6.096, 1.8288, 9.77e6, .987e6, 35.72, 8.64, .33, .43; b = c/2; y = np.linspace(0, L, 13); B = F.Beam(y, 0); xa = (xcg-xea)*c; [B.el(e, EI, GJ) for e in range(12)]
    for q in (np.arange(60)+.5)/60*L: w, t = B.rows(q); B.S.m(m*L/60, w+xa*t, np.sqrt(Ia/m-xa*xa)*t)      # Ia = 탄성축 둘레
    keep = list(range(3, 3*B.N)); ya = np.linspace(0, L, 25); ym = (ya[1:]+ya[:-1])/2; H = np.zeros((24, 3, B.S.n))
    for i, s in enumerate(ym): H[i, 0], H[i, 1] = B.rows(s)
    ix = np.ix_(keep, keep); P = (H[:, :, keep], np.diff(ya), [F.strip3(2*xea-1, .5, b)]*24, np.full(24, b)); r = solve(B.S.M[ix], B.S.K[ix], P, np.arange(100, 180, 4.), 0.); return dict(flutter_ms=round(float(r[0]), 1), known=137.2, Hz=round(float(r[1]), 2), known_Hz=11.25, diverge_ms=round(float(diverge(B.S.K[ix], P)), 1))
def shape(p, bc, phone=0.):      # 모드마다 어디가 크게 움직이나 (가장 큰 곳 = 1)
    s = wingsys(p, bc, phone=phone); w2, Q = eigh(s['K'], s['M']); f = np.sqrt(np.clip(w2, 0, None))/2/PI; R = []; B, T, E = s['B'], s['T'], s['E']; wb, tb = B.rows(BY); wt, tt = B.rows(.9999)
    for k in range(9):
        q = T@Q[:,k]; v = dict(body=q[3], hub=wb@q, tip=wt@q, front_motor=(wb+(p_['xf']/1e3-X0)*tb+E[s['i1']])@q, rear_motor=(wb+(p_['xr']/1e3-X0)*tb+E[s['i2']])@q); m = max(abs(a) for a in v.values()) or 1; v.update(body_pitch=.1*q[s['ith']], hub_twist=.1*tb@q, tip_twist=.1*tt@q, aileron=.05*q[s['ib']]); R.append(dict(Hz=round(float(f[k]), 1), **{a: round(float(b/m), 2) for a, b in v.items()}))
    return R
def static(p, n=3., V=70., ail=False):
    """대칭: 양력 n W 에서 무게·관성을 뺀 짐 -> 몸통에 견준 처짐. ail: 에일러론 구름 모멘트, 휘는 날개 / 단단한 날개"""
    s = wingsys(p, '반대칭' if ail else '대칭'); H, dy, co, bs = s['P']; q = .5*F.RHO*(V/3.6)**2; K = s['K']; N = len(K); v2 = (V/3.6)**2; Ka = ks(s['P']); kp = s['keep']; T, B, yc = s['T'], s['B'], s['yc']
    if ail:
        ib, phi = kp.index(s['ib']), kp.index(1); fr = [k for k in range(N) if k not in (ib, phi)]; A = K-v2*Ka; x = np.zeros(N); x[ib] = 1; x[fr] = np.linalg.solve(A[np.ix_(fr, fr)], v2*Ka[fr, ib]); e = np.zeros(N); e[ib] = 1; Mr = lambda z: float(sum(d*yy*((np.outer(c[3], c[4])-c[2])@h@z)[0] for h, d, c, yy in zip(H, dy, co, yc))); return Mr(x)/Mr(e)
    c = 2*bs; el = np.sqrt(1-yc**2); d = c/np.sum(c*dy)+el/np.sum(el*dy); d /= np.sum(d*dy); fz = np.zeros(N)
    for h, l, a, cc, w_ in zip(H, n*MT*SG/2*d*dy, yc, c, dy): fz += -l*(h[0]+(ch(a)[0]+.25*cc-s['xe'](a))*h[1])-q*cc*cc*.03*w_*h[1]      # 양력 위로, 캠버 모멘트 Cm -0.03 (가정)
    w0 = np.zeros((s['S'].n, 2)); w0[[3*k for k in range(B.N)], 0] = 1; w0[[3*k for k in range(7, B.N)], 1] = s['xo']-X0; w0[[3*k+2 for k in range(B.N)], 1] = 1; w0[s['ith'], 1] = 1; Rr = w0[kp]; Fi = fz-s['M']@Rr@np.linalg.solve(Rr.T@s['M']@Rr, Rr.T@fz); Kf = K-v2*Ka      # 단단한 몸 운동의 관성을 뺌
    fr = [k for k in range(N) if kp[k] not in (3, s['ith'])]; x = np.zeros(N); x[fr] = np.linalg.solve(Kf[np.ix_(fr, fr)], Fi[fr]); q_ = T@x; w = lambda y: float(-(s['rows'](y)[0]@q_)*1e3); th = lambda y: float(np.degrees(s['rows'](y)[1]@q_)); return dict(tip_mm=w(.9999), hub_mm=w(.39), tip_twist_deg=th(.9999), hub_twist_deg=th(.39), rigid_check=float(np.abs(K@Rr).max()))
Q3 = lambda v, d=1: [round(float(a), d) for a in np.quantile(v, (.05, .5, .95))]
def rng(fn, R, n): v = [fn(q) for q in F.lhs(R, n)]; return {k: Q3([z[k] for z in v], 2) for k in v[0]} if isinstance(v[0], dict) else Q3(v, 3)
PT18 = (917, 1160, 1450, 1657, 1708, 1881, 2003, 2400, 2974, 3959, 4644), (2927, 3261, 3658, 3914, 4043, 4178, 4321, 4661, 5153, 5908, 6393)      # 추력 g, rpm
def hover(n=60):
    """제자리 비행: 프롭 회전수와, 몸통 자이로가 느끼는 모터 토크 -> 회전 응답 (모드 합)"""
    r = {k: round(float(np.interp(L_['result'][k], *PT18))/60, 1) for k in ('hover_front_g', 'hover_rear_g')}; O = dict(rev1_Hz=r, src='제조사 표 (MN501-S KV360, P18x6.1, 24 V) https://www.ligpower.com/cn/product/mn501-s-kv360-motor-navigator-type.html, 최대 6393 rpm. 60~140 % 추력은 회전수 제곱으로 어림', rev1_60_140pct=[round(min(r.values())*np.sqrt(.6), 1), round(max(r.values())*np.sqrt(1.4), 1)], rev2_Hz={k: 2*v for k, v in r.items()})
    fr = np.linspace(1, 60, 1200); w = 2*PI*fr; tau, fg, Td, fc = .06, 20., .006, 3.; pk = {}; lag = 1/(1+1j*w*tau)*np.exp(-1j*w*Td)/(1-(fr/fg)**2+1.4j*fr/fg); l0 = abs(np.interp(fc, fr, np.abs(lag)))
    for q in F.lhs(WR, n):
        for ax, bc in (('pitch', '대칭'), ('roll', '반대칭')):
            s = wingsys(q, bc); w2, Q = eigh(s['K'], s['M']); T, E = s['T'], s['E']; wb, tb = s['B'].rows(BY); f1 = wb+(p_['xf']/1e3-X0)*tb+E[s['i1']]; f2 = wb+(p_['xr']/1e3-X0)*tb+E[s['i2']]; ab = (Q.T@T.T@(f1-f2 if ax == 'pitch' else f1+f2))*(Q.T@T.T@(E[s['ith']] if ax == 'pitch' else E[1])); wn = np.sqrt(np.clip(w2, 0, None)); ok = wn > 2*PI
            G_ = 1+(ab[ok][:,None]*(-w*w)/(w2[ok][:,None]-w*w+2j*q['감쇠']*wn[ok][:,None]*w)).sum(0)/ab[~ok].sum(); L0 = fc/fr*np.abs(G_*lag)/l0; sel = fr > 6; k = int(L0[sel].argmax()); nt = lambda f0, bw=.5: np.abs((1-(fr/f0)**2+1j*.01*bw*fr/f0)/(1-(fr/f0)**2+1j*bw*fr/f0)); L1 = L0*nt(fr[sel][k]*1.05); k2 = int(L1[sel].argmax()); L2 = L1*nt(fr[sel][k2]); i3 = np.argmin(abs(fr-fc)); L1 = L1/L1[i3]*L0[i3]; L2 = L2/L2[i3]*L0[i3]      # 노치 하나 (5 % 빗나감), 둘
            pk.setdefault(ax, []).append((fr[sel][k], L0[sel][k], wn[ok][0]/2/PI, abs(G_[i3]), L1[sel].max(), L2[sel].max()))
    for ax, v in pk.items(): v = np.array(v); O[ax] = dict(peak_Hz=Q3(v[:,0]), loop_gain_at_peak=Q3(v[:,1], 2), share_over_half=round(float((v[:,1] > .5).mean()), 2), first_mode_Hz=Q3(v[:,2]), amp_at_3Hz=Q3(v[:,3], 2), gain_one_notch=Q3(v[:,4], 2), gain_two_notch=Q3(v[:,5], 2))
    O['assume'] = '각속도 고리 끊김 3 Hz, 모터 지연 60 ms, 자이로 거름 20 Hz, 계산 지연 6 ms, 구조 감쇠 0.5~2 % (모두 가정). 고리 이득 1 이상이면 저절로 떨릴 수 있음, 0.5 아래가 목표'; return O
def boom_modes(n=200):      # 붐 팔 하나 (허브 고정) 위아래 = 옆
    f = {0: [], 1: []}; rs = np.random.default_rng(1)
    for _ in range(n):
        E, kj = rs.uniform(55, 75), np.exp(rs.uniform(np.log(400), np.log(5000)))
        for k in (0, 1):
            hub = (.137, .307)[k]; Lb = abs((p_['xf'], p_['xr'])[k]/1e3-hub); a = abs(p_['joint'][k]/1e3-hub); B = F.Beam(np.linspace(0, Lb, 9), 0); S = B.S; [B.el(e, E*1e9*Ip(25, 23)*1e-12, 1e3) for e in range(8)]; J_ = lambda y: max(y-a, 0.); kp = [3*e+d for e in range(1, 9) for d in (0, 1)]; n0 = len(kp); M = np.zeros((n0+1, n0+1))
            for m, y, k_ in [(.2437, Lb, .02), (.0365, Lb-(.07, .085)[k], .03), (.082, a, .01)]+[((.113*Lb+.034)/16, q, 0) for q in (np.arange(16)+.5)/16*Lb]: v = np.r_[B.rows(y)[0][kp], J_(y)]; M += m*np.outer(v, v)
            K = np.zeros_like(M); K[:n0, :n0] = S.K[np.ix_(kp, kp)]; K[n0, n0] = kj; f[k].append(np.sqrt(eigh(K, M+1e-9*np.eye(n0+1), eigvals_only=True)[:2])/2/PI)
    return {nm: dict(first_Hz=Q3(np.array(f[k])[:,0]), second_Hz=Q3(np.array(f[k])[:,1])) for k, nm in ((0, '앞 붐'), (1, '뒤 붐'))}
def main():
    if sys.argv[1:] == ['hover']: f = H_/'flutter.json'; O = json.load(open(f, encoding='utf8')); O['hover'] = hover(); O['made'] = datetime.datetime.now().isoformat(timespec='seconds'); json.dump(O, open(f, 'w', encoding='utf8'), ensure_ascii=False, indent=1, default=float); return print(O['hover'])
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 120; O = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), layout=L_['made'], model=__doc__, VNE_kmh=VNE, need_kmh=NEED, ranges=dict(wing=WR, tail=TR, unit=UN), verify=verify()); print(O['verify'], flush=True)
    m0 = mid(WR); s = wingsys(m0, '대칭'); r = s['T'].T; one = np.zeros(s['S'].n); one[[3*k for k in range(s['B'].N)]] = 1; one = one[s['keep']]; O['mass_check'] = dict(model_kg=round(float(2*one@s['M']@one), 3), layout_kg=MT, core_kg=round(2*s['mc'], 3), rigid=static(m0)['rigid_check']); print(O['mass_check'], flush=True)
    O['modes'] = {bc: shape(m0, bc) for bc in ('대칭', '반대칭')}; [print(bc, q) for bc in O['modes'] for q in O['modes'][bc]]
    for bc in ('대칭', '반대칭'):
        for a, fn, R, c in (('날개', wing, WR, '에일러론'), ('꼬리', tail, TR, '러더베이터')):
            for nm, k in ((bc, {}), (f'{bc}, {c} 연결 끊김', dict(freeB=True)), (f'{bc}, 끊김 + 무게 맞춤', dict(freeB=True, balance=1.))): O[f'{a} {nm}'] = o = summ(fn, R, n if not k else n//2, bc=bc, **k); print(a, nm, {a_: b for a_, b in o.items()}, flush=True)
    O['비틀림배수'] = {str(m): {bc: {k: v for k, v in summ(wing, WR, n//2, fix=dict(비틀림배수=m), bc=bc).items() if 'kmh' in k} for bc in ('대칭', '반대칭')} for m in (.5, 1., 1.5)}; print(O['비틀림배수'], flush=True)
    O['static'] = dict(cruise_1g_70=rng(lambda q: static(q, 1., 70.), WR, 60), pull_3g_100=rng(lambda q: static(q, 3., 100.), WR, 60), aileron_eff={str(v): rng(lambda q: static(q, V=v, ail=True), WR, 60) for v in (70., 100., 120.)}); print(O['static'], flush=True)
    def low(fn, R, bc, key, vals, m=60, **kw): return {f'{v:g}': (lambda o: dict(o['flutter_kmh'], below_120=o['below_120'], Hz=o['Hz'][:4]))(summ(fn, R, m, fix={key: v}, bc=bc, **kw)) for v in vals}
    O['조종면 스프링별'] = {f'{a} {bc}': low(fn, R, bc, key, (.5, .7, 1., 1.5, 2., 3.)) for a, fn, R, key in (('꼬리', tail, TR, '러더스프링'), ('날개', wing, WR, '에일러론스프링')) for bc in ('대칭', '반대칭')}; print(O['조종면 스프링별'], flush=True)
    O['약한 비틀림'] = {bc: low(wing, WR, bc, '비틀림배수', (.1, .2, .3, .5)) for bc in ('대칭', '반대칭')}; print(O['약한 비틀림'], flush=True)
    O['약한 핀'] = {bc: low(wing, WR, bc, '핀스프링', (100, 200, 400)) for bc in ('대칭', '반대칭')}; print(O['약한 핀'], flush=True)
    O['무게 맞춤 몫'] = {f'{a} {bc} {b}': (lambda o: dict(o['flutter_kmh'], below_120=o['below_120']))(summ(fn, R, 40, bc=bc, freeB=True, balance=b)) for a, fn, R in (('꼬리', tail, TR), ('날개', wing, WR)) for bc in ('대칭', '반대칭') for b in (.25, .5, .75, 1.3)}; print(O['무게 맞춤 몫'], flush=True)
    O['두드리기'] = {f'{ph:g} kg 폰': [Q3([w[i] for w in W_]) for i in (2, 3, 4)] for ph in (0., .167) for W_ in [[np.sqrt(np.clip(eigh(s['K'], s['M'], eigvals_only=True), 0, None))/2/PI for q in F.lhs(WR, 100) for s in [wingsys(q, '대칭', phone=ph)]]]}; O['두드리기 모드 (폰 167 g)'] = shape(m0, '대칭', .167)[2:5]; print(O['두드리기'], flush=True)
    O['hover'] = hover(); O['boom'] = boom_modes(); print(O['hover'], O['boom'], flush=True)
    json.dump(O, open(H_/'flutter.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1, default=float)
if __name__ == '__main__': main()
