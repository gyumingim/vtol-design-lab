"""스파·관이 구멍 끝을 세게 누르는지: 탄성 받침 위의 두 보 (관 + 날개 껍질), 틈 있음, 밀기만 -> out/seat_beam.json. python seat_beam.py
joints/pin_beam.py, spar_beam.py 와 같은 생각. 틈 (반지름) 0.2 ±0.1, 받침 굳기 ±25 %. 관 두 개와 껍질을 뿌리 (y 111) 부터 이어서 풂.
맞댄 면 풀이 '붙음' 과 '떨어짐' (이음마다 관만 남음) 을 따로 풀고, 벽 한 줄짜리 구멍 (속 5 %) 이 눌려 못 버티는 경우 (굳기 1/20) 도 풂. 고리 굳기와 응력은 seat_ring.py (진짜 단면) 에서.
관을 구멍에 붙인 경우 = 틈 0, 당기기도 함. 별표 * = 검사자 하중 (3.8 g 에서 12.7 N·m), ** = 겹친 참고 경우. 에일러론 양력은 얇은 날개 이론의 절반 (온전히 넣으면 CL 이 2 근처라 날개가 못 냄)."""
import os; os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1'); import json, math, datetime, pathlib, sys, itertools, numpy as np
HERE = pathlib.Path(__file__).resolve().parent; from scipy.sparse import coo_matrix, diags; from scipy.sparse.linalg import spsolve; import walls; MW = json.load(open(HERE/'strength.json', encoding='utf8'))['walls_measured']; walls.measure = lambda: MW
import strength as S; K, G, W, T = S.K, S.G, S.W, S.T; I = lambda D, d: math.pi/64*(D**4-d**4); EC, EP_ = 55e3, 2700.
KH = 500.      # 허브 (남의 부품) 받침 굳기, N/mm 당 mm (가정)
SR = json.load(open(HERE/'out/seat_ring.json', encoding='utf8'))['rows']      # 진짜 단면에서 푼 굳기 k 와 1 N/mm 때 응력 s1
RIM = W['band411'] if len(sys.argv) < 2 else float(sys.argv[1])      # y 411 맞댄 면 벽 폭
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
    a, s = np.array([q[0] for q in C]), np.array([q[1] for q in C]); x, k, bd = np.array([q[2] for q in C]), np.array([q[3] for q in C]), np.array([q[8] for q in C]); r = np.arange(len(C)); B = coo_matrix((np.r_[np.ones(len(C)), x, -np.ones(len(C))], (np.r_[r, r, r], np.r_[a, a+2, s])), (len(C), N)).tocsr(); gp = np.where(bd, 0, g); c = np.ones(len(C))
    for it in range(300):
        on = np.where(bd, 1, abs(c)); D = diags(k*on); U = spsolve((A0+B.T@D@B).tocsc(), f+B.T@(k*c*gp)); d = B@U; new = np.where(d > gp+1e-9, 1., np.where(d < -gp-1e-9, -1., 0.))
        if (np.where(bd, 0, new-c) == 0).all(): break
        c = new if it < 40 else np.where(r % 3 == it % 3, new, c)
    p = np.where(bd, k*d, k*np.sign(d)*np.maximum(abs(d)-gp, 0)); ln = p/np.array([w_[num(y0, q[6])] for q in C]); Mf = {}
    for c_ in (411.,)+CUTS: m = num(y0, c_); (0 <= m < n-1) and Mf.__setitem__(c_, float((el(ei(m), h)@U[[ws+3*m, ws+3*m+1, ws+3*m+3, ws+3*m+4]])[1]))
    return C, ln, Mf, it
CUTS = (645., 820.); D_ = [16, 20]; YH = 411.
def wing_load(nz, k, eff):
    def L_(y):
        m = lambda v: np.interp(y, S.ys, v); lift = nz*S.M_*S.g0/2*m(S.d)/2; on = ((y > W['ail'][0]) & (y < W['ail'][1]))*1.; c = m(S.c); arm = m(S.arm); da = k*S.DEL*on*S.Q*c*1e-6; w = lift+da*S.cl_*eff-nz*S.mt/2*S.g0*1; return w, (lift*arm+da*S.cl_*eff*arm)*1e3+S.Q*c*c*1e-6*S.CM0+da*S.cm_*c      # N/mm, N mm/mm (S.d 는 2 mm 띠)
    return L_
def main():
    xs = K.spar(431)[0]; xi = W['inner']['x']; sh_ = {}
    for y in np.arange(111, 1001, 10.): u, l = G.foil(y, G.at(y)[2]); A, c, _ = S.shell(y); z = (u-l)/2*c; t = 1. if y < 411 else .5; sh_[y] = (EP_*2*np.trapezoid(z*z, G.U*c)*t, 950*4*A*A*t/(2.05*c), z.max())
    ky = np.array(list(sh_)); tb = [np.array([q[i] for q in sh_.values()]) for i in range(3)]; sh = lambda y: tuple(float(np.interp(y, ky, tb[i])) for i in (0, 1)); zm = lambda y: float(np.interp(y, ky, tb[2]))
    ti = S.USE['안쪽 스파 고리']; r = W['recv']; cases = [('당김 3.8 g', 3.8, 0), ('100 km/h, 에일러론 아래로', 1., 1), ('100 km/h, 에일러론 위로', 1., -1), ('* 3.8 g ×1.21', 3.8*1.214, 0), ('* 2.5 g ×1.21 + 에일러론', 2.5*1.214, 1), ('** 3.8 g ×1.21 + 에일러론', 3.8*1.214, 1)]; O = {}
    # y 411 안쪽 (다른 사람 부품) 은 굳기만 넣고 판정 안 함. 바깥 스파는 y 308 과 허브 y 391~411 에서 에폭시, 안쪽 스파는 어디에도 안 붙음 (IFACE.md)
    def tub(bo_, bi_):
        bi = lambda y: ('M' if y < 382 else 'R', 2.5, False) if y < 411 else ('R', ti, bi_) if y >= r['y'] else ('M', 1.85, bi_) if y <= 414 else ('T', .5, bi_)
        bo = lambda y: (('R', 2.5, True) if y <= 316 or y >= 391 else ('M', 2.5, False)) if y < 411 else ('R', 2.5, bo_) if r['y'] <= y <= r['y']+r['L'] else ('M', 1.85, bo_) if y <= 414 or 641 <= y <= 648 else ('T', .5, bo_)
        return [(0., 300., 903., EC*I(16, 14), False, bo), (-(xs-xi), 30., 450., EC*I(20, 16), True, bi)]
    for st, cut in (('풀 붙음', ()), ('y 411 풀 떨어짐', (411.,)), ('y 645 풀 떨어짐', (645.,)), ('y 820 풀 떨어짐', (820.,))):
        for bo_, bi_ in ((False, False), (True, False), (True, True)):
            best = {}
            for (cn, nz, k), g, kc, cr in itertools.product(cases, (.1, .2, .3), (.75, 1., 1.25), (False, True)):
                if cr and bo_: continue
                tg = cn[:cn.rfind('*')+1]+' ' if '*' in cn else ''; C, ln, Mf, it = run(tub(bo_, bi_), sh, 111., 1000., cut, wing_load(nz, k, .5), kc, g, cr, 3.)
                for q, p in zip(C, ln):
                    if q[6] < 411 or (cr and q[7] == 'T'): continue
                    Dt = 20 if q[5] else 16; key = tg+f'{"안쪽 Ø20" if q[5] else "바깥 Ø16"} {dict(R="고리", M="벽 4줄 자리", T="벽 한 줄 자리")[q[7]]}'+('' if q[5] else ' W1' if q[6] < 645 else ' W2' if q[6] < 820 else ' W3')
                    kk, s1 = sec(q[5], q[6], q[8]); lim = S.PLA/(abs(p)*s1+1e-9)
                    if lim < best.get(key, (0, 1e9))[1]: best[key] = (round(float(abs(p)), 2), round(float(lim), 2), float(q[6]), cn, g, kc, '한 줄 자리 뭉개짐' if cr else '')
                for y_, M in Mf.items():
                    if y_ in cut: continue
                    Is = sh(y_+1)[0]/EP_; s_ = abs(M)*zm(y_)/Is*.5/(RIM if y_ < 500 else 1.85 if y_ < 700 else .5); key = tg+f'맞댄 면 풀 y {y_:.0f}'
                    if s_ > best.get(key, (0,))[0]: best[key] = (round(float(s_), 3), round(float(S.EP/s_), 2), y_, cn, g, kc, '한 줄 자리 뭉개짐' if cr else '')
                if it > 290: print('안 모임', st, cn, g, kc, cr)
            nm = f'{st}, 바깥 스파 {"붙임" if bo_ else "마름"}, 안쪽 스파 {"붙임" if bi_ else "마름"}'; O[nm] = best; print('==', nm, flush=True); [print('  ', k_, v, flush=True) for k_, v in sorted(best.items())]
    # V 판 관: w 204 에서 껍질이 끊기고 관이 V2 를 듦
    cs = lambda w: K.tle(w)[1]; vz = lambda w: float(K.thalf(K.UT, cs(w)).max()); vs = lambda w: (EP_*2*np.trapezoid(K.thalf(K.UT, cs(w))**2, K.UT*cs(w))*.5, 1e8); rod = T['rod']; tw = S.USE['V2 봉 구멍']
    global D_, YH; D_, YH = [10], -1.
    for bond in (False, True):
        b = {}
        for g, kc in itertools.product((.1, .2, .3) if not bond else (0.,), (.75, 1., 1.25)):
            f = S.Q*1e-6*.8; C, ln, Mf, it = run([(0., 192., 239., EC*I(10, 8), True, lambda y: ('R', tw, bond))], vs, 204., 360., (), lambda y: (np.array([f*cs(q) for q in y])*max(1, 7.59/(f*np.trapezoid([cs(q) for q in y], y))), 0*y), kc, g, False, 1.)
            p = float(abs(ln).max()); s_ = max(abs(a)*sec(0, q[6], bond)[1] for q, a in zip(C, ln)); p > b.get('p', 0) and b.update(p=round(p, 2), mean=round(float(abs(ln).mean()), 2), sf=round(20/s_, 2), sf_glue=round(5/(p/(math.pi*10*.5)), 1), g=g, kc=kc, it=it)
        O['V2 관 구멍, 맞댄 면 떨어짐, '+('관 붙임' if bond else '관 마른 채')] = b; print('V2', bond, b, flush=True)
    (HERE/'out/seat_beam.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), k={'허브': KH, '고리': 'seat_ring.json'}, 벽411=RIM, note='[N/mm (풀은 MPa), 안전율, y, 하중, 틈, 굳기 배수, 한 줄 자리]', rows=O), ensure_ascii=False, indent=1, default=float), encoding='utf8')
if __name__ == '__main__': main()
