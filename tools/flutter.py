"""떨림 (플러터)·비틀림 발산 첫 어림 (12-24). 측정이 아니라 계산. 강성은 값 하나가 아니라 범위로 넣고 뽑아 셈 (Latin hypercube).
python tools/flutter.py [--spar 12/10 14/12 16/14] [--n 200] [--out results_2m/flutter.json]
모형: 보 (굽힘 w + 비틀림 θ) 유한요소 → 저차 모드 → 조각 (strip) 마다 Theodorsen 3자유도 (h 아래 +, α, 조종면 β) 공기힘,
  C(k) 는 R.T. Jones 2항 지연 식 → 속도마다 고유값. 시위가 일정해서 지연 상태를 모드마다 2개로 둠 (근사 아님).
(a) 날개: 카본 스파 + PLA 껍질, 스파 이음 스프링, 뿌리 핀 비틀림 스프링, 붐 허브 + 휘는 앞·뒤 팔 (모터), 에일러론. 경계 3가지: 몸통 고정 / 대칭 자유 (몸통 질량·꼬리 양력) / 반대칭 (구름 자유)
(b) V 판: 관 Ø10/8 + 껍질 + 뿌리 스프링 (블록 고정), 러더베이터  (c) (b) 를 꼬리관 Ø22/20 + 몸통 뒤쪽 스프링에 단 것 (대칭 = 위아래, 반대칭 = 옆 + 비틀림)
(d) 러더베이터·에일러론: (a)(b)(c) 속 β 자유도. 서보가 놀거나 (유격) 끊긴 경우 kβ ≈ 0 은 따로.
안 넣은 것: 붐 팔의 옆 방향 휨, 프롭 자이로·후류, 껍질 좌굴, 유격의 비선형 (한계 진동), 판 끝 3D 효과 (끝에서 양력이 줄지 않음 = 안전쪽), 피토 쪽 무게."""
import sys, re, json, time, argparse, pathlib, datetime, subprocess, numpy as np
from scipy.linalg import eigh, eigvals, block_diag
from scipy.stats import qmc, spearmanr
ROOT = pathlib.Path(__file__).resolve().parent.parent; PI = np.pi; RHO = 1.225
VMAX, MARGIN = 100., 1.2      # km/h. 최고 속도 가정 = 꼬리·몸통 강도 셈에 쓴 100 km/h (순항 69 의 1.45배, 보고서 권고 90 보다 위)
Ip = lambda D, d=0.: PI/64*(D**4-d**4)      # mm4
# ------------------------------------------------------------ 공기힘
def theo(a, c):
    s, ac = np.sqrt(1-c*c), np.arccos(c); T1 = -s*(2+c*c)/3+c*ac; T3 = -(1/8+c*c)*ac**2+c/4*s*ac*(7+2*c*c)-(1-c*c)*(5*c*c+4)/8; T4 = -ac+c*s; T5 = -(1-c*c)-ac**2+2*c*s*ac
    T7 = -(1/8+c*c)*ac+c/8*s*(7+2*c*c); T8 = -s*(2*c*c+1)/3+c*ac; T9 = .5*(s**3/3+a*T4); T10 = s+ac; T11 = ac*(1-2*c)+s*(2-c); T12 = s*(2+c)-ac*(2*c+1); T13 = .5*(-T7-(c-a)*T1)
    return T1, T3, T4, T5, T7, T8, T9, T10, T11, T12, T13
def strip3(a, c, b, eta=1.):
    """단위 폭: 힘 (P, Mα, Mβ) = -(M q'' + V D q' + V² K q) + V r · C(s)[V g q + d q']"""
    T1, T3, T4, T5, T7, T8, T9, T10, T11, T12, T13 = theo(a, c); R = RHO*b*b
    M = R*np.array([[PI, -PI*b*a, -T1*b], [-a*PI*b, PI*b*b*(1/8+a*a), -(T7+(c-a)*T1)*b*b], [-T1*b, 2*T13*b*b, -T3/PI*b*b]])
    D = R*np.array([[0, PI, -T4], [0, PI*(.5-a)*b, (T1-T8-(c-a)*T4+.5*T11)*b], [0, (-2*T9-T1+T4*(a-.5))*b, -T4*T11/(2*PI)*b]])
    K = R*np.array([[0, 0, 0], [0, 0, T4+T10], [0, 0, (T5-T4*T10)/PI]])
    return M, D, K, eta*RHO*b*np.array([-2*PI, 2*PI*b*(a+.5), -b*T12]), np.array([0, 1, T10/PI]), np.array([1, b*(.5-a), b*T11/(2*PI)])
def aero(H, dy, coef):      # H (조각, 3, n)
    M, D, K, r, g, d = coef; W = H*dy[:, None, None]; q = lambda X: np.einsum('sin,ij,sjm->nm', W, X, H, optimize=True); v = lambda x: np.einsum('sin,i->sn', H, x)
    R = v(r)*dy[:, None]; return q(M), q(D), q(K), R.T@v(g), R.T@v(d)
def sweep(M, K, A, b, V, zeta=.01, extra=None, wmin=3., nm=9):
    """플러터 (감쇠 0 을 지나는 가장 낮은 속도), 발산, 바람 없을 때 진동수 Hz. extra = (Ka·V², Da·V) 꼬리 양력 같은 더할 항."""
    n = min(nm, len(M)); w2, P = eigh(K, M, subset_by_index=[0, n-1]); w = np.sqrt(np.clip(w2, 0, None)); mo = lambda X: P.T@X@P; Ma, Da, Ka, G, Dc = map(mo, A); I = np.eye(n); O = np.zeros((n, n))
    if extra is not None: Ka, Da = Ka+mo(extra[0]), Da+mo(extra[1])
    Mi = np.linalg.inv(I+Ma); L = np.zeros((len(V), 4*n, 4*n)); v = V[:, None, None]; A1, A2, b1, b2 = .165, .335, .0455, .3
    L[:, :n, n:2*n] = I; L[:, n:2*n, :n] = Mi@(-np.diag(w2)-v**2*Ka+.5*v**2*G); L[:, n:2*n, n:2*n] = Mi@(-np.diag(2*zeta*w)-v*Da+.5*v*Dc); L[:, n:2*n, 2*n:3*n] = Mi*A1*v; L[:, n:2*n, 3*n:] = Mi*A2*v
    for k, bb in ((2, b1), (3, b2)): L[:, k*n:(k+1)*n, :n] = bb*v/b*v*G; L[:, k*n:(k+1)*n, n:2*n] = bb*v/b*Dc; L[:, k*n:(k+1)*n, k*n:(k+1)*n] = -bb*v/b*I
    e = np.linalg.eigvals(L); osc = np.abs(e.imag) > wmin; re = np.where(osc, e.real, -np.inf); j = re.argmax(1); gm = re[np.arange(len(V)), j]; Vf = ff = np.inf
    up = np.where(gm > 0)[0]
    if len(up): i = up[0]; Vf = V[0] if i == 0 else V[i-1]+(V[i]-V[i-1])*(-gm[i-1])/(gm[i]-gm[i-1]); ff = abs(e[i, j[i]].imag)/2/PI
    lam = eigvals(np.diag(w2), G-Ka) if w2[0] > 1 else np.array([np.inf]); lam = lam[np.isfinite(lam)]; lam = lam.real[(np.abs(lam.imag) < 1e-6*np.abs(lam)) & (lam.real > 0)]
    return Vf, ff, (np.sqrt(lam.min()) if len(lam) else np.inf), w/2/PI
# ------------------------------------------------------------ 구조
class Sys:
    def __init__(s, n): s.n = n; s.M = np.zeros((n, n)); s.K = np.zeros((n, n))
    def m(s, m, *rows):
        for r in rows: s.M += m*np.outer(r, r)
    def k(s, k, r): s.K += k*np.outer(r, r)
    def row(s, **_): return np.zeros(s.n)
def bend(L, EI): return EI/L**3*np.array([[12, 6*L, -12, 6*L], [6*L, 4*L*L, -6*L, 2*L*L], [-12, -6*L, 12, -6*L], [6*L, 2*L*L, -6*L, 4*L*L]])
def herm(t, L): return np.array([1-3*t*t+2*t**3, L*(t-2*t*t+t**3), 3*t*t-2*t**3, L*(t**3-t*t)])
class Beam:
    """마디 y, 자유도 w (아래 +), dw/dy, θ (앞전 위 +) + 이음 뒤쪽 기울기 + 더할 자유도 n_ex"""
    def __init__(s, y, n_ex, joint=None):
        s.y = np.array(y); s.N = len(y); s.S = Sys(3*s.N+1+n_ex); s.j = joint; s.ex = 3*s.N+1; s.idx = []
        for e in range(s.N-1): s.idx.append([3*e, 3*s.N if joint == e else 3*e+1, 3*e+3, 3*e+4])
    def el(s, e, EI, GJ):
        L = s.y[e+1]-s.y[e]; i = s.idx[e]; s.S.K[np.ix_(i, i)] += bend(L, EI); r = np.zeros(s.S.n); r[3*e+2], r[3*e+5] = -1, 1; s.S.k(GJ/L, r)
    def rows(s, y):      # w, θ 행
        e = min(max(int(np.searchsorted(s.y, y, side='right'))-1, 0), s.N-2); L = s.y[e+1]-s.y[e]; t = (y-s.y[e])/L; w, th = np.zeros(s.S.n), np.zeros(s.S.n); w[s.idx[e]] = herm(t, L); th[3*e+2], th[3*e+5] = 1-t, t; return w, th
    def dist(s, y0, y1, m, x, kg, n=8):      # 고르게 퍼진 무게 m (kg), x = 탄성축 뒤 (m), kg = 회전 반지름
        for y in y0+(np.arange(n)+.5)/n*(y1-y0): w, t = s.rows(y); s.S.m(m/n, w+x*t, kg*t)
def surf(B, ys, hinge, m, rcg, kcg, ib, y0, y1):      # 조종면: 경첩 뒤 rcg, β = 자유도 ib
    for y in ys:
        if y0 <= y <= y1: w, t = B.rows(y); b = np.zeros(B.S.n); b[ib] = 1; B.S.m(m/sum((ys >= y0) & (ys <= y1)), w+(hinge+rcg)*t+rcg*b, kcg*(t+b))
# ------------------------------------------------------------ 기체 값 (cg_2m.json = 슬라이스 순무게 + 구입품, STL 단면에서 잰 넓이·둘레)
IT = json.loads(pathlib.Path(__import__('os').environ.get('FLUTTER_CG') or ROOT/'results_2m/cg_2m.json').read_text(encoding='utf8'))['items']; NOSE = 63.75
XLE, C, XS = 142.8, .204, 182.6      # 날개 앞전, 시위 m, 스파 (페이지 mm)
BOOM = re.compile('붐|리프트|관절|모터선'); TIP = re.compile('모터 MN501|프롭 P18|모터 받침|무게추'); WING = re.compile('날개 [1-5] |날개 이음 PLA|에일러론|날개 바깥 스파|날개 안쪽 스파|알루미늄 봉|날개 속 전원선|조각 맞춤')
def boom_items():
    o = [(i['n'], i['m']/2e3, (i['x']-NOSE)/1e3) for i in IT if BOOM.search(i['n']) and not i['n'].startswith('출력 날개')]; return [q for q in o if not TIP.search(q[0])], [q for q in o if TIP.search(q[0])]
def fus():      # 몸통 반쪽 (꼬리 포함) 무게, 무게중심, 관성
    q = [(i['m']/2e3, (i['x']-NOSE)/1e3) for i in IT if not BOOM.search(i['n']) and not WING.search(i['n'])]; m = sum(a for a, _ in q); x = sum(a*b for a, b in q)/m; return m, x, sum(a*(b-x)**2 for a, b in q)+m*.03**2
RIGID, TIPS = boom_items(); FUS = fus()
_W = json.loads((ROOT/'results_2m/weights_2m.json').read_text(encoding='utf8')); _P = lambda k: _W['parts'][k][0]/2e3; _R = lambda k: sum(v for n, v in _W['raw'].items() if n.startswith(k))/2e3      # 한쪽 kg
WM = [(a, b, _P(f'날개 {i+1} ×2')) for i, (a, b) in enumerate(((.041, .1935), (.1935, .3693), (.3693, .56), (.56, .78), (.78, 1.)))]
_B = json.loads((ROOT/'results_2m/surf_balance.json').read_text(encoding='utf8'))['조종면']; _m = lambda n, k: sum(_B[f'{n} {s}'][k] for s in ('오른쪽', '왼쪽'))/2e3; AB, RB = [(_m(n, '무게_g'), _m(n, '경첩뒤_무게중심_mm'), _m(n, '무게중심둘레_회전반지름_mm')) for n in ('에일러론', '러더베이터')]      # 12-25 조종면: G-code 에서 잰 kg, m, m (surf_balance.py). 예전은 무게중심을 넓게 가정 (에일러론 19~28, 러더 13~18 mm)
SECF, SECA = (3829., 421., .47, .289), (3488., 328., .39, .215)      # 온 단면 / 에일러론 앞 단면: 넓이 mm2, 둘레 mm, 껍질 무게중심 /c, 회전 반지름 /c
WR = dict(E카본=(60, 100), G껍질=(.6, 1.3), 벽두께=(.42, .55), 구멍깎임=(.6, 1.), Exy껍질=(1.8, 3.2), 껍질굽힘몫=(.2, 1.), 탄성축=(.20, .40), 뿌리비틀림스프링=(300, 5000), 스파이음스프링=(200, 3000),
          붐관절스프링=(400, 5000), 에일러론스프링=(1.0, 8.0), 양력기울기=(.8, 1.), 감쇠=(.005, .02), 에일러론무게중심=(round(AB[1]-.0015, 4), round(AB[1]+.0025, 4)), 붐무게=(.95, 1.1))
UN = dict(E카본='GPa', G껍질='GPa', 벽두께='mm', Exy껍질='GPa', 탄성축='시위 비', 뿌리비틀림스프링='N·m/rad', 스파이음스프링='N·m/rad (Ø12 관 기준, 봉 지름^4 비례)', 붐관절스프링='N·m/rad', 에일러론스프링='N·m/rad', 에일러론무게중심='m (경첩 뒤)', 감쇠='임계 비')
LOG = {'뿌리비틀림스프링', '스파이음스프링', '붐관절스프링', '에일러론스프링', '판굽힘스프링', '판비틀림스프링', '러더스프링', '몸통굽힘스프링', '몸통비틀림스프링'}
def wing(p, spar=(12., 10.), bc='고정', walls=1, freeB=False, yA=(.56, .98), balance=0., V=None, ballast_in=None):
    y = np.array([0, .045, .12, .2, .28, .3525, .407, .48, .56, .64, .72, .80, .905, 1.]); J = 6; ea = p['탄성축']*C; B = Beam(y, 4, joint=J); S = B.S; ib, i1, i2, ifu = B.ex, B.ex+1, B.ex+2, B.ex+3; X = lambda x: x-XLE/1e3-ea
    D, d = spar; tw = p['벽두께']*1e-3*(1 if walls == 1 else (walls-.1)); G = p['G껍질']*1e9
    for e in range(len(y)-1):
        ym = (y[e]+y[e+1])/2; A, per, *_ = SECA if ym > .56 else SECF; GJ = 4*(A*1e-6)**2*tw/(per*1e-3)*G*p['구멍깎임'] if e >= 1 else 0.
        skin = p['Exy껍질']*1e9*per*1e-3*tw*(.0098**2)*p['껍질굽힘몫'] if e >= 1 else 0.      # 껍질 굽힘: 두께 방향 회전 반지름 약 9.8 mm (두께 29 mm)
        EI = p['E카본']*1e9*(Ip(20, 18) if ym < .407 else Ip(D, d) if ym < .905 else 0)*1e-12+skin; B.el(e, max(EI, 1.), GJ)
    r = np.zeros(S.n); r[3*J+1], r[3*B.N] = -1, 1; S.k(p['스파이음스프링']*(d/10.)**4, r)
    r = np.zeros(S.n); r[5] = 1; r[ifu] = -1; S.k(p['뿌리비틀림스프링'], r)
    # 무게
    for (a, b, m) in WM: _, _, xc, k = SECA if a >= .56 else SECF; B.dist(a, b, m*(1 if walls == 1 else 1+.75*(walls-1)), xc*C-ea, k*C)
    tube = lambda D, d, L: PI/4*(D*D-d*d)*L*1.55e-3
    B.dist(.0, .405, tube(20, 18, .405), X(XS/1e3), .007); B.dist(.409, .905, tube(D, d, .496), X(XS/1e3), .004); B.dist(.305, .505, .0424*(d/10)**2, X(XS/1e3), .003, 4); B.dist(.05, .35, .017, X(.21), .01, 4); B.dist(.57, .635, .0236+_R('43_'), X(.2515), .01, 2); B.dist(.60, .64, .005+2*_R('49_'), X(.1635), .01, 2)      # Al 봉, 전선, 에일러론 서보
    for q in IT:
        if q['n'].startswith('날개 이음 PLA'): [B.dist(yj-.015, yj+.015, q['m']/4e3, X((q['x']-NOSE)/1e3), .06, 2) for yj in (.1935, .3693)]      # 12-25 밤 이음 띠 (한쪽 날개 반, 이음 두 곳에 똑같이: 어림)
    wb, tb = B.rows(.3525); kb = p['붐무게']
    for n, m, x in RIGID: S.m(m*kb, wb+X(x)*tb, .02*tb); 
    S.m(.0939, .25*tb)      # 붐관 길이 870 의 관성
    Lf, Lr, EIb = .326, .285, p['E카본']*1e9*Ip(25, 23)*1e-12
    for i, sg, L, Lj in ((i1, -1, Lf, .205), (i2, 1, Lr, .192)):
        u = np.zeros(S.n); u[i] = 1; S.k(1/(L**3/3/EIb+Lj**2/p['붐관절스프링']), u)
        for n, m, x in TIPS:
            if (x > .2) == (sg > 0): S.m(m*kb, wb+X(x)*tb+u)
    ma, rc, kc = AB[0], p['에일러론무게중심'], AB[2]; ys = np.linspace(.57, .97, 9); hinge = .75*C-ea
    if balance: bal = ma*rc*balance/.02; [S.m(bal/9, B.rows(yy)[0]+(hinge-.02)*B.rows(yy)[1]-.02*np.eye(S.n)[ib]) for yy in ys]
    surf(B, ys, hinge, ma, rc, kc, ib, *yA); r = np.eye(S.n)[ib]; S.k(1e-3 if freeB else p['에일러론스프링'], r)
    # 경계
    T = np.eye(S.n); drop = {2}; fix = lambda i: drop.add(i); extra = None
    if bc == '고정': [fix(i) for i in (1, 3, ifu)]
    elif bc == '대칭자유':
        fix(1); mf, xf, If = FUS; e = np.eye(S.n); wf, tf = e[3], e[ifu]; S.m(mf, wf+X(xf)*tf); S.k(0, wf); S.M += If*np.outer(tf, tf)
        lt = X(.885); q = wf+lt*tf; k = .5*RHO*2*.14*.34*np.cos(np.radians(42))**2/2*3.5*2/2; extra = [k*np.outer(q, .65*tf), k*np.outer(q, q)]      # 꼬리 양력 (반쪽 = 판 하나), 내리흐름 0.35
    else: [fix(i) for i in (0, ifu)]; T[3, :] = 0; T[3, 1] = .045; S.M[1, 1] += .012; drop.add(3)      # 구름: w(45) = 45 φ, 몸통·꼬리 구름 관성 반쪽 0.012 (어림)
    keep = [i for i in range(S.n) if i not in drop]; T = T[:, keep]; ya = np.linspace(.0525, 1, 25); ym = (ya[1:]+ya[:-1])/2; dy = np.diff(ya); H = np.zeros((len(ym), 3, S.n))
    for s, yy in enumerate(ym):
        H[s, 0], H[s, 1] = B.rows(yy)
        if yA[0] <= yy <= yA[1]: H[s, 2, ib] = 1
    A = aero(H@T, dy, strip3(2*p['탄성축']-1, .5, C/2, p['양력기울기'])); red = lambda M: T.T@M@T; reg = 1e-9*np.eye(len(keep))
    return sweep(red(S.M)+reg, red(S.K), A, C/2, VG if V is None else V, p['감쇠'], None if extra is None else [red(x) for x in extra], wmin=2*PI*2)
TR = dict(E카본=(60, 100), G관=(3., 7.), G껍질=(.6, 1.3), 벽두께=(.42, .55), 구멍깎임=(.5, 1.), Exy껍질=(1.8, 3.2), 껍질굽힘몫=(.3, 1.), 탄성축=(.28, .42), 판굽힘스프링=(80, 1200), 판비틀림스프링=(50, 900),
          러더스프링=(.7, 4.), 몸통굽힘스프링=(500, 4000), 몸통비틀림스프링=(150, 2000), 양력기울기=(.75, 1.), 감쇠=(.005, .02), 러더무게중심=(round(RB[1]-.0015, 4), round(RB[1]+.0025, 4)))
UN.update(G관='GPa', 판굽힘스프링='N·m/rad', 판비틀림스프링='N·m/rad', 러더스프링='N·m/rad', 몸통굽힘스프링='N·m/rad', 몸통비틀림스프링='N·m/rad', 러더무게중심='m (경첩 뒤)')
def tail(p, bc='판만', walls=1, freeB=False, balance=0., tube=(22., 20.), V=None):
    c, s0, s1, XL = .14, .04, .34, .85; y = np.linspace(s0, s1, 10); ea = p['탄성축']*c; B = Beam(y, 5); S = B.S; ib, iz, ith, iph = B.ex, B.ex+1, B.ex+2, B.ex+3; tw = p['벽두께']*1e-3*(1 if walls == 1 else walls-.1)
    for e in range(len(y)-1):
        ym = (y[e]+y[e+1])/2; hole = p['구멍깎임'] if ym < .11 else 1.; GJ = 4*(1.10e-3)**2*tw/.2*p['G껍질']*1e9*hole+(p['G관']*1e9*2*Ip(10, 8)*1e-12 if ym < .24 else 0)
        B.el(e, p['Exy껍질']*1e9*.2*tw*.0046**2*p['껍질굽힘몫']+(p['E카본']*1e9*Ip(10, 8)*1e-12 if ym < .24 else 0), GJ)
    e_ = np.eye(S.n); S.k(p['판굽힘스프링'], e_[1]); S.k(p['판비틀림스프링'], e_[2]); S.K[0, 0] += 1e9 if bc == '판만' else 1e8; S.k(1e-3 if freeB else p['러더스프링'], e_[ib])
    g = np.radians(42); cg, sg = np.cos(g), np.sin(g); xr = .800
    # 블록 운동 → 판 자리: 아래 + 변위 = -(법선 위 변위), α. 대칭: Z (위 +), Θ (기수 위 +) / 반대칭: Y, Ψ, Φ
    def rig(x, s):      # 법선 위 변위, 판 길이 방향 변위, 받음각
        n, t, a = np.zeros(S.n), np.zeros(S.n), np.zeros(S.n)
        if bc == '대칭': n[iz] = cg; n[ith] = -(x-xr)*cg; t[iz] = sg; t[ith] = -(x-xr)*sg; a[ith] = cg
        if bc == '반대칭': n[iz] = -sg; n[ith] = -(x-xr)*sg; n[iph] = s; t[iz] = cg; t[ith] = (x-xr)*cg; a[ith] = sg
        return n, t, a
    def lump(s, m, x, k):      # x = 페이지 m
        w, t = B.rows(s); n, tt, a = rig(x, s); S.m(m, w+(x-XL-ea)*t-n, tt, k*(t+a))
    def dist(a, b, m, x, k, n=8): [lump(q, m/n, x, k) for q in a+(np.arange(n)+.5)/n*(b-a)]
    f = 1 if walls == 1 else 1+.7*(walls-1); dist(.04, .19, sum(v for n, v in _W['raw'].items() if n.startswith('12_') and '1of2' in n)/2e3*f+_R('44_'), .899, .027); dist(.19, .34, sum(v for n, v in _W['raw'].items() if n.startswith('12_') and '2of2' in n)/2e3*f, .899, .027); dist(.04, .24, .0088, .892, .003); lump(.080, .008+.0025, .926, .006); dist(.045, .335, .0052, .948, .001)
    mr, rc, kc = RB[0]*f, p['러더무게중심'], RB[2]; ss = .0415+(np.arange(10)+.5)/10*.2985
    for s in ss:
        w, t = B.rows(s); n, tt, a = rig(.948+rc, s); S.m(mr/10, w+(.948+rc-XL-ea)*t+rc*e_[ib]-n, tt, kc*(t+a+e_[ib]))
        if balance: n, tt, a = rig(.930, s); S.m(mr*rc*balance/.018/10, w+(.930-XL-ea)*t-.018*e_[ib]-n, tt)
    drop = {S.n-1, 3*B.N}      # 안 쓰는 자유도
    if bc == '판만': drop |= {iz, ith, iph}
    else:      # 꼬리관 (반쪽 = 강성의 1/2), 몸통 끝 x 630 → 블록 800, 접착 물림 15 mm 더
        L = .185; EI = p['E카본']*1e9*Ip(*tube)*1e-12; GJ = p['G관']*1e9*2*Ip(*tube)*1e-12; kr = p['몸통굽힘스프링']; F = np.array([[L**3/3/EI+L*L/kr, L*L/2/EI+L/kr], [L*L/2/EI+L/kr, L/EI+1/kr]]); Kt = np.linalg.inv(F)/2
        sgn = -1 if bc == '대칭' else 1; Q = np.diag([1., sgn]); S.K[np.ix_([iz, ith], [iz, ith])] += Q@Kt@Q
        for m, x, k in ((.0737/2+.005, .876, .035), (.0438/2*.6, .80, .05), (_R('50_'), .745, .06), (_R('51_'), .953, .015)): r = e_[iz]+sgn*(x-xr)*e_[ith]; S.m(m, r, k*e_[ith])
        if bc == '대칭': drop.add(iph)
        else: S.k(.5/(L/GJ+1/p['몸통비틀림스프링']), e_[iph]); S.m(.0737/2, .018*e_[iph])
    keep = [i for i in range(S.n) if i not in drop]; ya = np.linspace(s0, s1, 17); ym = (ya[1:]+ya[:-1])/2; H = np.zeros((16, 3, S.n))
    for i, s in enumerate(ym): w, t = B.rows(s); n, _, a = rig(XL+ea, s); H[i, 0] = w-n; H[i, 1] = t+a; H[i, 2, ib] = 1
    A = aero(H[:, :, keep], np.diff(ya), strip3(2*p['탄성축']-1, .4, c/2, p['양력기울기'])); ix = np.ix_(keep, keep)
    return sweep(S.M[ix]+1e-10*np.eye(len(keep)), S.K[ix], A, c/2, VG if V is None else V, p['감쇠'], wmin=2*PI*2)
VG = np.concatenate([np.arange(4, 60, 2.), np.arange(60, 181, 6.)])      # m/s, 180 m/s (648 km/h) 까지. 100 m/s 위는 압축성을 안 넣어 뜻 없음 → '없음' 으로 적음
# ------------------------------------------------------------ 검산
def verify():
    out = {}; global RHO; r0 = RHO
    L, c, EI, GJ, m, Ia, xea, xcg = 6.096, 1.8288, 9.77e6, .987e6, 35.72, 8.64, .33, .43; b = c/2; y = np.linspace(0, L, 13); B = Beam(y, 0); xa = (xcg-xea)*c; k = np.sqrt(Ia/m-xa*xa)
    for e in range(12): B.el(e, EI, GJ)
    B.dist(0, L, m*L, xa, k, 60); keep = [i for i in range(3, 3*B.N)]; ya = np.linspace(0, L, 41); ym = (ya[1:]+ya[:-1])/2; H = np.zeros((40, 3, B.S.n))
    for i, s in enumerate(ym): H[i, 0], H[i, 1] = B.rows(s)
    A = aero(H[:, :, keep], np.diff(ya), strip3(2*xea-1, .5, b)); ix = np.ix_(keep, keep); Vf, ff, Vd, f = sweep(B.S.M[ix], B.S.K[ix], A, b, np.arange(20, 200, 4.), 0.)
    Vda = PI/2/L*np.sqrt(GJ/(.5*RHO*2*PI*c*(xea-.25)*c))
    out['Goland 날개 (외팔보, 굽힘-비틀림)'] = dict(계산_플러터_ms=Vf, 알려진값_ms=137.2, 오차pct=(Vf/137.2-1)*100, 계산_진동수Hz=ff, 알려진_진동수Hz=11.25, 진동수오차pct=(ff/11.25-1)*100, 계산_발산_ms=Vd, 발산_닫힌식_ms=Vda, 발산오차pct=(Vd/Vda-1)*100,
        출처='Goland 1945 / Goland & Luke 1948. 137.2 m/s, 11.25 Hz 는 https://arxiv.org/pdf/2611.12599 표 5 에서 확인. 발산은 고른 날개 닫힌 식과 비교')
    b, a, cc, sp = .127, -.5, .5, .52; mw, mt = .62868+.18597, .62868+.18597+2*.47485; xal, ral, xb, rb = .434, .7321, .01996, .11397; msp = mw/sp      # 단위 폭
    Sa, Sb, Ia, Ib = msp*b*xal, msp*b*xb, msp*(b*ral)**2, msp*(b*rb)**2; M = np.array([[mt/sp, Sa, Sb], [Sa, Ia, Ib+b*(cc-a)*Sb], [Sb, Ib+b*(cc-a)*Sb, Ib]]); K = np.diag([2818.8, 37.3, 3.9])
    A = aero(np.eye(3)[None], np.array([1.]), strip3(a, cc, b)); Vf, ff, Vd, f = sweep(M, K, A, b, np.arange(4, 40, .5), 0.)
    out['Conner 1997 3자유도 (조종면 포함)'] = dict(계산_플러터_ms=Vf, 알려진값_ms=23.95, 오차pct=(Vf/23.95-1)*100, 계산_진동수Hz=ff, 출처='Conner·Tang·Dowell·Virgin, J. Fluids Struct. 11 (1997). 23.95 m/s 는 Liege 대학 발표 자료 (orbi.uliege.be 2268/75373) 와 같음. 입력 표는 기억에서 넣음 (원문 표로 다시 확인 못 함), 실험값은 약 20.6 m/s')
    RHO = r0; return out
# ------------------------------------------------------------ 범위 계산
def lhs(R, n, seed=1):
    u = qmc.LatinHypercube(len(R), seed=seed).random(n); return [{k: (float(np.exp(np.log(a)+x*(np.log(b)-np.log(a)))) if k in LOG else a+x*(b-a)) for (k, (a, b)), x in zip(R.items(), row)} for row in u]
def mid(R): return {k: (float(np.sqrt(a*b)) if k in LOG else (a+b)/2) for k, (a, b) in R.items()}
CAP = 360.      # km/h 위 = '없음'
def summ(fn, R, n, sens=True, fix=None, **kw):
    P = [dict(p, **(fix or {})) for p in lhs(R, n)]; r = [fn(p, **kw) for p in P]; vf, ff, vd = (np.array([x[i] for x in r], float) for i in range(3)); vf, vd = vf*3.6, vd*3.6; cl = lambda v: None if not np.isfinite(v) or v > CAP else round(float(v)); fr = np.array([x[3][:7] for x in r]); q = lambda v, a: cl(np.quantile(v, a, method='lower'))
    o = dict(플러터_kmh=dict(가장낮음=cl(vf.min()), p5=q(vf, .05), 가운데=q(vf, .5), p95=q(vf, .95)), 발산_kmh=dict(가장낮음=cl(vd.min()), p5=q(vd, .05), 가운데=q(vd, .5)), 플러터_120_아래_몫=round(float((vf < VMAX*MARGIN).mean()), 3), 플러터_100_아래_몫=round(float((vf < VMAX).mean()), 3),
             발산_120_아래_몫=round(float((vd < VMAX*MARGIN).mean()), 3), 진동수Hz_5_50_95=[[round(float(v), 1) for v in np.quantile(fr[:, i], (.05, .5, .95))] for i in range(fr.shape[1])])
    i = int(vf.argmin()); o['플러터_진동수Hz_가운데'] = round(float(np.median(ff[vf < CAP])), 1) if (vf < CAP).any() else None
    if vf[i] < CAP: o['가장낮은_경우'] = {k: float(f'{v:.3g}') for k, v in P[i].items()}
    if sens and (vf < CAP).mean() > .1: s = {k: float(spearmanr([p[k] for p in P], np.minimum(vf, CAP)).statistic) for k in R}; o['중요한입력_플러터'] = {k: round(v, 2) for k, v in sorted(s.items(), key=lambda t: -abs(t[1]))[:5]}
    if sens and (vd < CAP).mean() > .1: s = {k: float(spearmanr([p[k] for p in P], np.minimum(vd, CAP)).statistic) for k in R}; o['중요한입력_발산'] = {k: round(v, 2) for k, v in sorted(s.items(), key=lambda t: -abs(t[1]))[:4]}
    return o
def spars(a):
    if a: return [tuple(float(v) for v in s.split('/')) for s in a], None
    L = [(12., 10.), (14., 12.), (16., 14.)]; f = ROOT/'results_2m/spar_choice.json'
    if not f.exists(): return L, None
    t = json.loads(f.read_text(encoding='utf8')); ch = (float(t['outer_spar_OD_mm']), float(t['outer_spar_ID_mm'])); return L+([ch] if ch not in L else []), ch
def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--spar', nargs='*'); ap.add_argument('--n', type=int, default=150); ap.add_argument('--out', default=str(ROOT/'results_2m/flutter.json')); a = ap.parse_args(); t0 = time.time()
    ver = verify(); [print('검산', k, {q: (round(v, 2) if isinstance(v, float) else v) for q, v in d.items() if q != '출처'}) for k, d in ver.items()]; L, ch = spars(a.spar); R = {}
    def do(name, *q, **k): R[name] = summ(*q, **k); o = R[name]; print(f'{name:34s} F', *o['플러터_kmh'].values(), '| D', *o['발산_kmh'].values(), '| <120', o['플러터_120_아래_몫'], o['발산_120_아래_몫'], '| f', o['플러터_진동수Hz_가운데'], o.get('중요한입력_플러터', ''), f'{time.time()-t0:.0f}s', flush=True)
    for s in L:
        for bc in ('고정', '대칭자유', '반대칭'): do(f'날개 Ø{s[0]:g}/{s[1]:g} {bc}', wing, WR, a.n, spar=s, bc=bc)
    for bc in ('판만', '대칭', '반대칭'): do(f'V꼬리 {bc}', tail, TR, a.n, bc=bc)
    s0 = ch or L[0]      # 고른 스파 (없으면 첫 크기) 로 조종면·벽·땅시험 셈
    for bc in ('대칭자유', '반대칭'): do(f'날개 에일러론 서보 끊김·유격 {bc}', wing, WR, a.n//2, spar=s0, bc=bc, freeB=True); do(f'날개 에일러론 끊김 + 무게 맞춤 100 % {bc}', wing, WR, a.n//2, spar=s0, bc=bc, freeB=True, balance=1.)
    for bc in ('대칭', '반대칭'): do(f'V꼬리 러더베이터 서보 끊김·유격 {bc}', tail, TR, a.n//2, bc=bc, freeB=True); do(f'V꼬리 러더베이터 끊김 + 무게 맞춤 100 % {bc}', tail, TR, a.n//2, bc=bc, freeB=True, balance=1.)
    for bc in ('대칭자유', '반대칭'): do(f'날개 벽 2줄 {bc}', wing, WR, a.n//2, spar=s0, bc=bc, walls=2)
    KB = []      # 조종면 스프링 (서보 + 막대 + 조종면 비틀림) 이 얼마면 되나
    for nm, fn, R0, key, I0, bcs in (('에일러론', wing, WR, '에일러론스프링', AB[0]*(AB[1]**2+AB[2]**2), ('대칭자유', '반대칭')), ('러더베이터', tail, TR, '러더스프링', RB[0]*(RB[1]**2+RB[2]**2), ('대칭', '반대칭'))):
        for k in (.25, .5, 1., 1.5, 2., 3., 4., 6., 8.):
            q = [summ(fn, R0, a.n//3, sens=False, fix={key: k}, bc=b, **({'spar': s0} if fn is wing else {})) for b in bcs]; lo = lambda w: min((x['플러터_kmh'][w] or CAP) for x in q)
            KB.append(dict(조종면=nm, 스프링_Nm_rad=k, 조종면만_진동수Hz=round(float(np.sqrt(k/I0)/2/PI), 0), 가장낮음_kmh=lo('가장낮음'), p5_kmh=lo('p5'), 가운데_kmh=lo('가운데'))); print(KB[-1], f'{time.time()-t0:.0f}s', flush=True)
    SK = []      # 실제로 나는 상태 (자유) 에서 구조 감쇠 영향
    for z in (.003, .01, .02, .03):
        for nm, fn, R0, bcs in (('날개', wing, WR, ('대칭자유', '반대칭')), ('V꼬리', tail, TR, ('대칭', '반대칭'))): q = [summ(fn, R0, a.n//3, sens=False, fix={'감쇠': z}, bc=b)['플러터_kmh'] for b in bcs]; SK.append(dict(무엇=nm, 감쇠=z, 가장낮음_kmh=min(x['가장낮음'] or CAP for x in q), p5_kmh=min(x['p5'] or CAP for x in q)))
    need = VMAX*MARGIN; fly = {k: v for k, v in R.items() if not re.search('고정|판만|끊김|벽 2', k)}; lo = lambda v, w: v['플러터_kmh'][w] or CAP; dv = [v['발산_kmh']['가장낮음'] or CAP for v in R.values()]
    ok = {k: ('통과 (95 % 넘게)' if lo(v, 'p5') >= need else '모자람') + ('' if lo(v, '가장낮음') >= need else f", 가장 나쁜 값 {lo(v, '가장낮음')} 은 {need:.0f} 아래") for k, v in fly.items()}
    b = R[f'날개 Ø{s0[0]:g}/{s0[1]:g} 고정']['진동수Hz_5_50_95']; ts, ta = R['V꼬리 대칭']['진동수Hz_5_50_95'], R['V꼬리 반대칭']['진동수Hz_5_50_95']
    fr = dict(설명='몸통을 단단히 잡고 두드릴 때 [낮음, 가운데, 높음] Hz (공기힘 없음)', 날개_1=b[0], 날개_2=b[1], 날개_3=b[2], 꼬리_옆_비틀림_1=ta[0], 꼬리_위아래_1=ts[0], 꼬리_2=ts[1])
    git = subprocess.run(['git', 'rev-parse', '--short', 'HEAD'], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    res = dict(만든때=datetime.datetime.now().isoformat(timespec='seconds'), 도구='tools/flutter.py', git=git, 초=round(time.time()-t0), 뜻='모두 계산 추정, 측정 아님. None = 360 km/h 까지 없음. p5 = 범위에서 뽑은 경우의 5 % 가 이보다 낮음 (입력 범위가 가정이라 진짜 확률은 아님)',
        모형=__doc__, 최고속도_가정_kmh=VMAX, 최고속도_까닭='꼬리·몸통 강도 셈에 쓴 100 km/h. 순항 69 의 1.45배, 실속 53. 보고서 권고 (처음 90 넘기지 말 것) 보다 위', 여유=MARGIN, 필요_kmh=need, 검산=ver, 고른스파=ch, 입력범위={'날개': WR, 'V꼬리': TR, '단위': UN, '까닭': '스프링·감쇠·조종면 스프링은 잰 값이 없어 넓게 잡은 가정. 탄성축 = 스파 자리 (0.195) 와 껍질 상자 가운데 사이. G껍질 = PLA 층 사이·층 안'},
        무게입력=dict(출처='results_2m/cg_2m.json, weights_2m.json', 몸통반쪽_kg_x_I=FUS, 붐허브쪽_kg=sum(q[1] for q in RIGID), 모터팔끝_kg=sum(q[1] for q in TIPS)), 결과=R, 조종면스프링=KB, 감쇠영향=SK, 판정=ok, 발산_가장낮음_kmh=min(dv),
        고칠것=dict(꼭='서보 → 조종면 연결을 유격 없이 단단하게. 에일러론 2 N·m/rad 넘게 (서보를 켜고 뒷전 가운데를 200 g 으로 밀어 2.5 mm 안쪽), 러더베이터 1.5 넘게 (200 g 에 2.3 mm 안쪽). 1.0 이 겨우 되는 값이라 여유를 둠', 유격='뒷전에서 0.5 mm 안쪽 권고 (경험 값, 계산 아님)',
        무게맞춤='서보가 끊겨도 버티게 하려면 100 %% 무게 맞춤: 에일러론 한쪽 약 %.0f g (경첩 앞 20 mm), 러더베이터 판마다 약 %.0f g (경첩 앞 18 mm). 꼬리가 무거워져 앞 무게추도 늘어남 → 지금은 권하지 않음' % (AB[0]*AB[1]/.020*1e3, RB[0]*RB[1]/.018*1e3),
        속도='땅 시험 전 90 km/h, 최고 100 km/h', 여유더='날개 벽 2줄 (비틀림 강성 약 2배) 은 여유를 늘리지만 필수 아님. 바깥 스파를 굵게 해도 떨림 속도는 거의 그대로'),
        판정스파=s0, 발산_주의='발산은 날개 뿌리 고정·꼬리 모든 경우에서 셈. 자유 경계 (대칭·반대칭) 의 날개는 따로 안 셈', 경계_주의="'고정' = 몸통이 한없이 무겁다고 본 참고값 (나는 상태 아님). 판정은 대칭자유·반대칭으로 함", 땅시험=fr)
    cv = lambda o: o.item() if hasattr(o, 'item') else str(o); clean = lambda o: {str(k): clean(v) for k, v in o.items()} if isinstance(o, dict) else [clean(v) for v in o] if isinstance(o, (list, tuple)) else (round(float(o), 4) if isinstance(o, (float, np.floating)) else o)
    pathlib.Path(a.out).write_text(json.dumps(clean(res), ensure_ascii=False, indent=1, default=cv), encoding='utf8'); print(json.dumps(clean(ok), ensure_ascii=False, indent=0), clean(SK), fr, '발산', min(dv), f'{time.time()-t0:.0f}s')
if __name__ == '__main__': main()
