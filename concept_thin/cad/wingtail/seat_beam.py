"""탄성 받침 위의 두 보 (관 + 날개 껍질), 틈 있음, 밀기만. spar_opts.py 가 불러 씀. V2 관 구멍은 v2().
joints/pin_beam.py, spar_beam.py 와 같은 생각. 구멍 굳기와 응력은 진짜 단면에서 푼 값 (seat_ring.py, seat_opts.py). 관을 구멍에 붙인 경우 = 틈 0, 당기기도 함. 하중은 wing_loads.py."""
import os; os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1'); import json, math, datetime, pathlib, sys, itertools, numpy as np
HERE = pathlib.Path(__file__).resolve().parent; from scipy.sparse import coo_matrix, diags; from scipy.sparse.linalg import spsolve; import walls; MW = json.load(open(HERE/'strength.json', encoding='utf8'))['walls_measured']; walls.measure = lambda: MW
import strength as S; K, G, W, T = S.K, S.G, S.W, S.T; I = lambda D, d: math.pi/64*(D**4-d**4); EC, EP_ = 55e3, 2700.
KH = 500.      # 허브 (남의 부품) 받침 굳기, N/mm 당 mm (가정)
SR = json.load(open(HERE/'out/seat_ring.json', encoding='utf8'))['rows']      # 진짜 단면에서 푼 굳기 k 와 1 N/mm 때 응력 s1
RIM = W['band411']      # y 411 맞댄 면 벽 폭
def sec(i, y, bd=False):      # 관 번호, y -> (k, s1). 구역 (y 411~414 벽 여러 줄, 429~453 고리, 641~648 벽 4줄) 안에서만 이어서 읽음
    Q = SR['V2' if YH < 0 else ('바깥', '안쪽')[i]]; zone = lambda v: 0 if YH < 0 else 1 if v <= 414 else 2 if v < 429 else 3 if v <= 453 else 4 if v < 641 else 5 if v < 645 else 6 if v <= 648 else 7 if v < 820 else 8
    Q = [q for q in Q if zone(q['y']) == zone(y)]; return tuple(float(np.interp(y, [q['y'] for q in Q], [q[n] for q in Q])) for n in (('kg', 's1g') if bd else ('k', 's1')))
def el(EI, h): a = 12*EI/h**3; return a*np.array([[1, h/2, -1, h/2], [h/2, h*h/3, -h/2, h*h/6], [-1, -h/2, 1, -h/2], [h/2, h*h/6, -h/2, h*h/3]])
def run(tubes, shell, y0, y1, cuts, load, kc, g, crush, h=1., phi0=True):
    """tubes = [(x, 시작 y, 끝 y, EI, 시작을 물림?, 구멍 (y) -> (굳기 종류, 살, 붙임?))], shell(y) = (EI, GJ). 껍질은 y0 에서 굽힘 없이 비틀림만 잡힘, 끊긴 자리 (cuts) 는 굽힘 0. load(y) = (N/mm, N mm/mm)"""
    y = np.arange(y0, y1+h/2, h); n = len(y); I_, J_, V_ = [], [], []; off = []; N = 0; num = lambda a, b: int(round((b-a)/h))
    def add(q, k): q = np.asarray(q); I_.extend(np.repeat(q, len(q))); J_.extend(np.tile(q, len(q))); V_.extend(np.asarray(k, float).ravel())
    for t in tubes: off.append(N); N += 2*(num(t[1], t[2])+1)
    ws = N; N += 3*n; f = np.zeros(N); add(np.arange(0, 0), np.zeros((0, 0)))
    for (x, a, e, EI, cl, _), o in zip(tubes, off):
        for m in range(num(a, e)): add(range(o+2*m, o+2*m+4), el(EI, h))
        if cl: add([o], [[1e7]]); add([o+1], [[1e10]])
    cut = {num(y0, c) for c in cuts}; ei = lambda m: 1. if m in cut else shell(y[m]+h/2)[0]
    for m in range(n-1): b = ws+3*m; add([b, b+1, b+3, b+4], el(ei(m), h)); GJ = shell(y[m]+h/2)[1]; add([b+2, b+5], GJ/h*np.array([[1, -1], [-1, 1]]))
    if phi0: add([ws+2], [[1e10]])
    q_, t_ = load(y); w_ = np.full(n, h); w_[[0, -1]] /= 2; f[ws::3] = q_*w_; f[ws+2::3] = t_*w_; I_.extend(range(N)); J_.extend(range(N)); V_.extend([1e-6]*N); A0 = coo_matrix((V_, (I_, J_)), (N, N)).tocsc(); C = []
    for i, ((x, a, e, _, _, bore), o) in enumerate(zip(tubes, off)):
        for m in range(n):
            if a-1e-6 <= y[m] <= e+1e-6:
                z, t, bd = bore(y[m]); C.append((ws+3*m, o+2*num(a, y[m]), x, (KH if y[m] < YH else sec(i, y[m], bd)[0]*(.05 if crush and z == 'T' else 1))*kc*w_[m], t, i, y[m], z, bd))
    a, s = np.array([q[0] for q in C]), np.array([q[1] for q in C]); x, k, bd = np.array([q[2] for q in C]), np.array([q[3] for q in C]), np.array([q[8] for q in C]); r = np.arange(len(C)); B = coo_matrix((np.r_[np.ones(len(C)), x, -np.ones(len(C))], (np.r_[r, r, r], np.r_[a, a+2, s])), (len(C), N)).tocsr(); gp = np.where(bd, 0, g+np.array([XG(q[5], q[6]) for q in C])); c = np.ones(len(C))
    for it in range(300):
        on = np.where(bd, 1, abs(c)); D = diags(k*on); U = spsolve((A0+B.T@D@B).tocsc(), f+B.T@(k*c*gp)); d = B@U; new = np.where(d > gp+1e-9, 1., np.where(d < -gp-1e-9, -1., 0.))
        if (np.where(bd, 0, new-c) == 0).all(): break
        c = new if it < 40 else np.where(r % 3 == it % 3, new, c)
    p = np.where(bd, k*d, k*np.sign(d)*np.maximum(abs(d)-gp, 0)); ln = p/np.array([w_[num(y0, q[6])] for q in C]); Mf = {}
    for c_ in (411.,)+CUTS: m = num(y0, c_); (0 <= m < n-1) and Mf.__setitem__(c_, float((el(ei(m), h)@U[[ws+3*m, ws+3*m+1, ws+3*m+3, ws+3*m+4]])[1]))
    return C, ln, Mf, it
XG = lambda i, y: 0.      # 구멍을 일부러 넓힌 자리의 틈 (반지름), spar_opts.py 가 바꿈
CUTS = (645., 820.); D_ = [16, 20]; YH = 411.
def wing_load(nz, k, eff=None):      # wing_loads.py 와 같은 하중 (양력선 식 에일러론, 날개 무게 한 번만 뺌). N/mm, N mm/mm
    import wing_loads as Q_; Lt = (nz*Q_.M*Q_.g0*(Q_.cg-float((Q_.d*Q_.q4).sum()))-.085*Q_.q*Q_.S_*Q_.mac)/(930-float((Q_.d*Q_.q4).sum())); Lw = nz*Q_.M*Q_.g0-min(Lt, 0)
    def L_(y):
        m = lambda v: np.interp(y, Q_.ys, v); lift = Lw*m(Q_.d)/4; da = k*m(Q_.DA)/2; on = ((y > W['ail'][0]) & (y < W['ail'][1]))*1.; c = m(S.c); arm = m(S.arm); return lift+da-nz*m(Q_.mass)/2*Q_.g0/1e3, (lift+da)*arm*1e3+S.Q*c*c*1e-6*S.CM0+k*S.DEL*.6*on*S.Q*c*1e-6*S.cm_*c
    return L_
def v2():
    O = {}
    # V 판 관: w 204 에서 껍질이 끊기고 관이 V2 를 듦
    cs = lambda w: K.tle(w)[1]; vz = lambda w: float(K.thalf(K.UT, cs(w)).max()); vs = lambda w: (EP_*2*np.trapezoid(K.thalf(K.UT, cs(w))**2, K.UT*cs(w))*.5, 1e8); rod = T['rod']; tw = S.USE['V2 봉 구멍']
    global D_, YH; D_, YH = [10], -1.
    for bond in (False, True):
        b = {}
        for g, kc in itertools.product((.1, .2, .3) if not bond else (0.,), (.75, 1., 1.25)):
            f = S.Q*1e-6*.8; C, ln, Mf, it = run([(0., 192., 239., EC*I(10, 8), True, lambda y: ('R', tw, bond))], vs, 204., 360., (), lambda y: (np.array([f*cs(q) for q in y])*max(1, 7.59/(f*np.trapezoid([cs(q) for q in y], y))), 0*y), kc, g, False, 1.)
            p = float(abs(ln).max()); s_ = max(abs(a)*sec(0, q[6], bond)[1] for q, a in zip(C, ln)); p > b.get('p', 0) and b.update(p=round(p, 2), mean=round(float(abs(ln).mean()), 2), sf=round(20/s_, 2), sf_glue=round(5/(p/(math.pi*10*.5)), 1), g=g, kc=kc, it=it)
        O['V2 관 구멍, 맞댄 면 떨어짐, '+('관 붙임' if bond else '관 마른 채')] = b; print('V2', bond, b, flush=True)
    YH = 411.; return O
