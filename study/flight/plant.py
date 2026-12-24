"""6자유도 기체 모델 (numba). 땅 좌표 NED (x 북, y 동, z 아래), 몸축 FRD, 원점 = 무게중심. SI 단위.
상태 y[22]: 0-2 자리, 3-5 속도 (NED), 6-9 자세 쿼터니언 (몸 -> NED), 10-12 각속도 (몸), 13-16 리프트 회전수 rad/s, 17 앞 프롭 회전수, 18 에일러론, 19 러더베이터 오른쪽, 20 왼쪽 (도, 뒷전 아래 +), 21 쓴 전기 Ah.
리프트 모터 번호: 0 앞오른쪽 (반시계), 1 뒤왼쪽 (반시계), 2 앞왼쪽 (시계), 3 뒤오른쪽 (시계) = ArduPilot Quad-X 순서.
출처: 공력 = ../aero/aero_db.json, 모터 = 제조사 표 (motor_fit.py), 앞 프롭 = UIUC APC 10x7E 풍동, 다리 = legs2.py/drop_tilt.py 와 같은 식.
프롭 원판이 바람을 맞을 때 = 깃 요소 + 운동량 이론 (Glauert 유입, Leishman 2006 식 2.x/4.x 꼴)."""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS'): os.environ.setdefault(_k, '2')
import json, pathlib, hashlib, collections, numpy as np, numba as nb
import warnings; warnings.filterwarnings('ignore', category=nb.errors.NumbaPerformanceWarning)
import mass_model as MM, motor_fit as MF
H = pathlib.Path(__file__).resolve().parent; G = 9.80665; jit = nb.njit(cache=True, fastmath=False)
AERO = pathlib.Path(os.environ.get('AERO_DB', H.parent/'aero/aero_db.json'))
Plant = collections.namedtuple('Plant', 'm I Iinv rho Sref cref bref al be st de ele rud da ail damp psx qd scale mp mt mdir kT kQ Kt R I0 Jr rT rL fp ftab feet leg mu slope strike pc pT bat opt')
# leg: k, preload mm, ring, mus, st, kb / fp: x z(FRD), J, Kt, R, I0, D, 정지 CdA / bat: Rb, SoC0, cap / opt: 0 내리흐름 손실, 1 땅효과, 2 되돌림전류, 3 프롭 모델 켬, 4 시간 칸 나누기 배수
def load_aero():
    b = AERO.read_bytes(); d = json.loads(b); al = np.array(d['alpha_deg']); st = np.stack([np.array(d['static'][k]) for k in ('CX', 'CY', 'CZ', 'Cl', 'Cm', 'Cn')]); ct = lambda n: np.stack([np.array(d['control'][n][k]) for k in ('CX', 'CY', 'CZ', 'Cl', 'Cm', 'Cn')])
    names = ('CXq', 'CZq', 'Cmq', 'CYp', 'Clp', 'Cnp', 'CYr', 'Clr', 'Cnr'); D = np.stack([np.array(d['damping'][k]) for k in names]); D0 = D.copy()
    for i in range(9):      # 실속 근처 차분 튐: 5점 가운데값 (−8~11 도 안은 그대로), 감쇠 계수는 부호 고정 (자동 회전 흉내 안 냄)
        for j in range(len(al)):
            if not -8 <= al[j] <= 11: D[i, j] = np.median(D0[i, max(0, j-2):j+3])
    for i in (2, 4, 8): D[i] = np.minimum(D[i], 0)
    ps = np.stack([[np.array(d['props_stopped'][o][k]) for k in ('CX', 'CZ', 'Cm')] for o in ('along', 'across')])      # [나란히 / 가로][CX CZ Cm][받음각]
    return dict(al=al, be=np.array(d['beta_deg'], float), st=st, de=np.array(d['control']['ele']['delta_deg'], float), ele=ct('ele'), rud=ct('rud'), da=np.array(d['control']['ail']['delta_deg'], float), ail=ct('ail'), damp=D, psx=ps, ref=d['meta']['기준'], sha=hashlib.sha1(b).hexdigest()[:10], ver=d['meta']['판'], made=d['meta']['made'], stall=d.get('stall', {}))
def prop_table():      # APC 10x7E: J < 0.44 는 6531 rpm, 그 위는 5001 rpm (UIUC Vol.1)
    f = lambda n: np.array([[float(v) for v in l.split()] for l in (H/f'inputs/apce_10x7_{n}.txt').read_text().splitlines()[1:] if l.strip()]); a, b, s = f('pg0817_6531'), f('pg0814_5001'), f('static_pg0811')
    k = np.interp(.44, a[:, 0], a[:, 1])/np.interp(.44, b[:, 0], b[:, 1]) if b[0, 0] < .44 else 1.06; kp = np.interp(.44, a[:, 0], a[:, 2])/np.interp(.44, b[:, 0], b[:, 2]) if b[0, 0] < .44 else 1.04; b = b[b[:, 0] > .45]
    J = np.concatenate([[0.], a[:, 0], b[:, 0], [1.1, 1.5]]); dJ = b[-1, 0]; sl = (b[-1, 1]-b[-4, 1])/(b[-1, 0]-b[-4, 0]); CT = np.concatenate([[s[-1, 1]], a[:, 1], b[:, 1]*k, [b[-1, 1]+sl*(1.1-dJ)*.6, b[-1, 1]+sl*(1.5-dJ)*.45]]); CP = np.concatenate([[s[-1, 2]], a[:, 2], b[:, 2]*kp, [-.012, -.03]])
    return np.stack([J, CT, CP])
CGREF = np.array([216.05, 0., 57.4])
def build(payload=0., px=202.5, tilt=0., tilt_fa=0., spin_in=False, dm=0., dcg=0., rho=1.225, aero=None, aero_scale=None, tail=1., footy=None, footx=None, qt=1., kt=1., mu=.35, slope=(0., 0.), soc=0., Rb=.030, Iscale=1., opt=(.03, 1., 0., 1., 1.), liftx=None, booml=None, terr=None, cn90=1., cm90=0., cl90=0., prop='avg', propx=1., wing_cn=0., cg_y=None, jr=3.6e-4, vfull=25.2):
    """tilt = 리프트 모터를 붐 둘레로 바깥으로 기울인 각 (도), tilt_fa = 앞 쌍 뒤로·뒤 쌍 앞으로. cn90 = 큰 각 (받음각 또는 옆미끄럼 45도 넘음, 30~45 도 사이 이어 줌) 의 Cn·CY 배율, cm90 = 거기에 더하는 Cm, cl90 = 더하는 Cl (x sin 옆미끄럼). prop = 멈춘 리프트 프롭 방향 along·avg·across, propx = 가로 값 배율. terr[4 또는 8] = 모터마다 바깥 기울임 오차 (도), 뒤 4개는 앞뒤 기울임 오차. dcg = 무게중심을 뒤로 옮긴 mm. aero_scale[6] = CX CY CZ Cl Cm Cn 배율. tail = 꼬리 넓이 배율 (안정·감쇠·조종 어림)."""
    a = aero or load_aero(); P = MM.points(MM.items(), payload); m, c, I = MM.props(P); m = m+dm; c = c+np.array([dcg, 0, 0]); I = I*Iscale
    if cg_y is not None: c = np.array([c[0], cg_y, c[2]])
    lx = liftx or MM.LIFTX; yb = booml or MM.YB; pos = [(lx[0], yb), (lx[1], -yb), (lx[0], -yb), (lx[1], yb)]; mp = np.array([MM.frd((x, y, 99.), c) for x, y in pos]); sp = np.array([1., 1., -1., -1.])*(-1. if spin_in else 1.)      # sp = 기체가 받는 요 반토크 부호 (반시계 프롭 = +)
    mt = []; s1, s2 = np.sin(np.radians(tilt)), np.sin(np.radians(tilt_fa))
    for i, (x, y) in enumerate(pos): f = 1. if x == lx[0] else -1.; e = 0. if terr is None else terr[i]; e2 = 0. if terr is None or len(terr) < 8 else np.sin(np.radians(terr[4+i])); s1 = np.sin(np.radians(tilt+e)); v = np.array([-f*s2+e2, np.sign(y)*s1, 0.])*(-1. if spin_in else 1.); v[2] = -np.sqrt(1-v@v); mt.append(v)
    st = a['st'].copy(); ele, rud, damp = a['ele'].copy(), a['rud'].copy(), a['damp'].copy(); al = a['al']
    if tail != 1.:      # 꼬리만의 몫 (어림): 승강 미계수 / 러더 미계수 / Cnb, Cma 에 꼬리 몫 = 조종 효과에 비례
        t = tail-1; ele *= tail; rud *= tail; a_ = np.radians(al); be = np.radians(a['be']); fa = np.sin(a_)*np.cos(a_); fb = np.sin(be)*np.cos(be); lin = np.clip(1-(np.abs(al)-12)/20, .35, 1)
        st[4] += t*(-1.55)*(fa*lin)[:, None]*np.cos(be)[None]**2+t*(-.30)*(np.sin(a_)*np.abs(np.sin(a_)))[:, None]*np.cos(be)[None]**2; st[2] += t*(-.45)*(fa*lin)[:, None]*np.cos(be)[None]**2; st[5] += t*(.105*fb+.022*np.sin(be)*np.abs(np.sin(be)))[None]; st[1] += t*(-.30*fb-.06*np.sin(be)*np.abs(np.sin(be)))[None]; damp[2] *= 1+.8*t; damp[8] *= 1+.75*t
    if cn90 != 1. or cm90 or cl90: big = np.clip((np.maximum(np.abs(al)[:, None], np.abs(a['be'])[None])-30)/15, 0, 1); st[5] *= 1+(cn90-1)*big; st[1] *= 1+(cn90-1)*big; st[4] += cm90*big; st[3] += cl90*big*np.sin(np.radians(a['be']))[None]
    w_ = {'along': 0., 'avg': .5, 'across': 1.}[prop]; psx = a['psx'][0]*(1-w_)+a['psx'][1]*w_*propx
    sc = np.ones(6) if aero_scale is None else np.array(aero_scale, float); r = CGREF-c; mvr = r*1e-3*np.array([-1, 1, -1])      # 공력 기준점 -> 지금 무게중심
    mf = MF.fit(); fx = (footx or MM.FEET['x']); fy = footy or MM.FEET['y']; feet = np.array([MM.frd((x, s*fy, MM.FEET['z']), c) for x in fx for s in (1, -1)])
    strike = np.array([MM.frd(q, c) for q in ((182, 1000, 78), (182, -1000, 78), (-94.75, 0, 43.1-127), (975, 252, 274), (975, -252, 274), (lx[0]-228, yb, 99), (lx[0]-228, -yb, 99), (lx[1]+228, yb, 99), (lx[1]+228, -yb, 99), (lx[0], yb+228, 99), (lx[0], -yb-228, 99), (900, 0, 25), (-63, 0, 20))]); f3 = MM.frd((-94.75, 0, 43.1), c)
    leg = np.array([3.61e3, 16.0e-3, 8., .2, 25e-3, 400e3]); Kf = 60/(2*np.pi*550);      # 앞 모터 AT3520 KV550: 31 mOhm + 변속기·선 5 mOhm [추정], 무부하 1.1 A @10 V -> 23 V 1.5 A [추정] (T-Motor 표, props_alt.py 가 표 한 점과 비교)
    fp = np.array([f3[0], f3[1], f3[2], 1.1e-4, Kf, .036, 1.5, .254, .0053])
    T, W = mf['전기W_표']; sl = np.array(slope, float); n = np.array([-np.tan(np.radians(sl[0])), -np.tan(np.radians(sl[1])), -1.]); n /= np.linalg.norm(n)
    return Plant(float(m), I, np.linalg.inv(I), float(rho), a['ref']['S_m2'], a['ref']['c_m'], a['ref']['b_m'], al, a['be'], st, a['de'], ele, rud, a['da'], a['ail'], damp, psx, np.array([.11, .03, .025]), np.concatenate([sc, mvr]), mp, np.array(mt), sp, mf['kT']*kt, mf['kQ']*kt*qt, mf['Kt'], mf['R'], mf['I0'], float(jr), .2286, .2565, fp, prop_table(), feet, leg, float(mu), n, strike, np.concatenate([[0.], W]), np.concatenate([[0.], T]), np.array([Rb, soc, 5.0, vfull/25.2]), np.array(opt, float))
@jit
def rotm(q):
    w, x, y, z = q[0], q[1], q[2], q[3]; R = np.empty((3, 3)); R[0, 0] = 1-2*(y*y+z*z); R[0, 1] = 2*(x*y-w*z); R[0, 2] = 2*(x*z+w*y); R[1, 0] = 2*(x*y+w*z); R[1, 1] = 1-2*(x*x+z*z); R[1, 2] = 2*(y*z-w*x); R[2, 0] = 2*(x*z-w*y); R[2, 1] = 2*(y*z+w*x); R[2, 2] = 1-2*(x*x+y*y); return R
@nb.njit(inline='always')
def mv(R, x): return np.array([R[0, 0]*x[0]+R[0, 1]*x[1]+R[0, 2]*x[2], R[1, 0]*x[0]+R[1, 1]*x[1]+R[1, 2]*x[2], R[2, 0]*x[0]+R[2, 1]*x[1]+R[2, 2]*x[2]])
@nb.njit(inline='always')
def tv(R, x): return np.array([R[0, 0]*x[0]+R[1, 0]*x[1]+R[2, 0]*x[2], R[0, 1]*x[0]+R[1, 1]*x[1]+R[2, 1]*x[2], R[0, 2]*x[0]+R[1, 2]*x[1]+R[2, 2]*x[2]])
@nb.njit(inline='always')
def d3(a, b): return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]
@jit
def cross(a, b): return np.array([a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]])
@jit
def loc(g, x):
    n = len(g)
    if x <= g[0]: return 0, 0.
    if x >= g[n-1]: return n-2, 1.
    i = np.searchsorted(g, x, side='right')-1; return i, (x-g[i])/(g[i+1]-g[i])
@nb.njit(inline='always')
def aero(P, v, w, sf, stopped):
    """v = 몸축 공기 속도, w = 각속도, sf = (에일러론, 러더베이터 오, 왼) 도. stopped = 멈춘 리프트 프롭 몫 0~1."""
    F = np.zeros(3); M = np.zeros(3); V2 = v[0]**2+v[1]**2+v[2]**2; V = np.sqrt(V2); D = P.qd
    M[0] -= D[0]*abs(w[0])*w[0]; M[1] -= D[1]*abs(w[1])*w[1]; M[2] -= D[2]*abs(w[2])*w[2]      # 제자리 돌 때 저항 (넓이 적분, 추정)
    if V < .05: return F, M
    full = P.al[-1] > 179.; back = v[0] < 0 and not full; al = np.degrees(np.arctan2(v[2], v[0] if full else abs(v[0])))      # 3판부터 표가 받음각 ±180 까지 (뒤바람), 옛 표만 뒤집어 씀
    be = np.degrees(np.arcsin(max(-1., min(1., v[1]/V)))); i, fa = loc(P.al, al); j, fb = loc(P.be, be); C = np.zeros(6)
    for k in range(6): s = P.st[k]; C[k] = ((1-fa)*((1-fb)*s[i, j]+fb*s[i, j+1])+fa*((1-fb)*s[i+1, j]+fb*s[i+1, j+1]))*P.scale[k]
    cb2 = 1-(v[1]/V)**2
    if back:      # 뒤에서 오는 바람: 앞뒤 힘 부호 바꿈, 압력 중심 3/4 시위 (추정). 조종면 효과 0
        C[0] = -C[0]; C[4] += C[2]*.5*(1-abs(al)/90)
    else:
        ed = max(-25., min(25., (sf[1]+sf[2])/2)); rd = max(-25., min(25., (sf[2]-sf[1])/2))
        for T, g, d in ((P.ele, P.de, ed), (P.rud, P.de, rd), (P.ail, P.da, sf[0])):
            j, fb = loc(g, d)
            for k in range(6): s = T[k]; C[k] += ((1-fa)*((1-fb)*s[i, j]+fb*s[i, j+1])+fa*((1-fb)*s[i+1, j]+fb*s[i+1, j+1]))*cb2
    if stopped > 0:
        for k, kk in ((0, 0), (1, 2), (2, 4)): C[kk] += stopped*((1-fa)*P.psx[k, i]+fa*P.psx[k, i+1])*(-1. if (back and kk == 0) else 1.)
    q = .5*P.rho*V2; S = P.Sref; F[0] = C[0]*q*S; F[1] = C[1]*q*S; F[2] = C[2]*q*S; M[0] += C[3]*q*S*P.bref; M[1] += C[4]*q*S*P.cref; M[2] += C[5]*q*S*P.bref
    g = .25*P.rho*V*S; d = (1-fa)*P.damp[:, i]+fa*P.damp[:, i+1]; ph, qh, rh = w[0]*P.bref, w[1]*P.cref, w[2]*P.bref      # q S C (pb/2V) = .25 rho V S C p b
    F[0] += g*d[0]*qh; F[2] += g*d[1]*qh; F[1] += g*(d[3]*ph+d[6]*rh); M[0] += g*P.bref*(d[4]*ph+d[7]*rh); M[1] += g*P.cref*d[2]*qh; M[2] += g*P.bref*(d[5]*ph+d[8]*rh)
    r = P.scale[6:9]; return F, M+cross(r, F)
@jit
def rotor_(kT, kQ, rho, Rr, B, om, ux, uy, climb, on):
    """추력, 토크, 원판 면 안 힘 (x, y), 구름 모멘트 크기 계수. climb = 추력 방향으로 가는 속도. 모두 숫자 (빠르게)."""
    if on < .5: return kT*rho/1.225*om*om, kQ*rho/1.225*om*om, 0., 0., 0.
    A = np.pi*Rr*Rr; vt = max(om*Rr, 8.); k0 = 1.225*A*Rr*Rr; CT0 = kT/k0; lh = np.sqrt(CT0/2); th = CT0/B+lh/2; CQp = kQ/(k0*Rr)-lh*CT0; q = rho*A*(om*Rr)**2
    U = np.sqrt(ux*ux+uy*uy); mu = min(U/vt, .6); lc = max(-.5*lh, min(1.2*lh, climb/vt)); li = lh; tc = th*(1+1.5*mu*mu)
    for _ in range(12):
        l = lc+li; CT = max(B*(tc-l/2), 1e-5); ln = .5*li+.5*CT/(2*np.sqrt(mu*mu+l*l)+1e-9)
        if abs(ln-li) < 1e-7: li = ln; break
        li = ln
    l = lc+li; CT = max(B*(tc-l/2), 0.); CQ = CQp*(1+4.6*mu*mu)+l*CT; T = CT*q; Q = max(CQ, .3*CQp)*q*Rr; hc = (B*th*1.5*l+2*CQp)*mu*q; e = 1/max(U, 1e-6); Mr = B*mu*(th-l/4)*q*Rr*.5      # .5 = 날개 휨이 줄이는 몫 (추정)
    return T, Q, -hc*ux*e, -hc*uy*e, Mr
@jit
def motor_(kT, kQ, rho, Rr, B, om, x, y, z, tx, ty, tz, sp, vx, vy, vz, p, q, r, loss, ge, on, hag):
    vx += q*z-r*y; vy += r*x-p*z; vz += p*y-q*x; c = vx*tx+vy*ty+vz*tz; ix, iy, iz = vx-c*tx, vy-c*ty, vz-c*tz; T, Q, hx, hy, Mr = rotor_(kT, kQ, rho, Rr, B, om, ix, iy, c, on); U = np.sqrt(ix*ix+iy*iy+iz*iz)+1e-6
    if ge > 0 and hag < 2.: h = max(hag, .15); T *= 1/max(1-(Rr/(4*h))**2*np.exp(-(U/7.)**2), .85)      # 땅 효과 Cheeseman-Bennett (1955), 옆바람이면 줄어듦 (추정)
    T2 = T*(1-loss*max(0., 1-U/12.)); fx, fy, fz = T2*tx+hx, T2*ty+hy, T2*tz; s = -sp*Mr/U      # 앞으로 가는 깃 쪽이 더 뜸 (반시계 = 오른쪽 깃이 앞으로 -> 왼쪽으로 구름)
    return fx, fy, fz, y*fz-z*fy-sp*Q*tx+s*ix, z*fx-x*fz-sp*Q*ty+s*iy, x*fy-y*fx-sp*Q*tz, Q, T
def rotor(P, om, ux, uy, climb, sp, on): return rotor_(P.kT, P.kQ, P.rho, P.rT, P.rL, om, ux, uy, climb, on)
@jit
def ocv(s):      # 6S LiPo 열린 전압 (쓴 몫 s), 보통 곡선 (추정)
    return 6*np.interp(s, np.array([0., .1, .3, .5, .7, .8, .9, 1.]), np.array([4.2, 4.05, 3.92, 3.82, 3.74, 3.69, 3.6, 3.3]))
@jit
def contact(P, y, R, FN, comp):
    F = np.zeros(3); M = np.zeros(3); n = P.slope; d = np.array([R[0, 2], R[1, 2], R[2, 2]]); dn = -(n[0]*d[0]+n[1]*d[1]+n[2]*d[2]); hit = False
    for i in range(4):
        FN[i] = 0.; comp[i] = 0.
        r = P.feet[i]; p = y[0:3]+mv(R, r); h = d3(n, p)
        if h >= 0 or dn < .3: continue
        s = -h/dn; k, pre, ring, ms, st, kb = P.leg; rc = np.array([r[0], r[1], r[2]-s]); vp = y[3:6]+mv(R, cross(y[10:13], rc)); vn = d3(n, vp); sd = -vn/dn; vt = vp+sd*(-d); vt = vt-d3(n, vt)*n; vm = np.sqrt(d3(vt, vt)+4e-4); g = n-P.mu*vt/vm; ax = -d3(g, d); la = g+ax*d; ax = max(ax, .2); ra = np.sqrt(d3(la, la))/ax; sm = min(s, st)
        b = 1+2*max(.05575-sm, 0)/(.05625+sm); Fa = k*(pre+sm); up = (Fa+ring)/max(1-ms*ra*b, .1); dw = max(Fa-ring, 0)/(1+ms*ra*b); S = (dw+(up-dw)*.5*(1+np.tanh(sd/.03)))*min(s/3e-4, 1.)+max(s-st, 0.)*kb; N = S/ax; f = N*g; F += f; M += cross(rc, tv(R, f)); FN[i] = N; comp[i] = s; hit = True
    return F, M, hit
def motorT(P, y, R, va, i, hag): r, t, w = P.mp[i], P.mt[i], y[10:13]; o = motor_(P.kT, P.kQ, P.rho, P.rT, P.rL, y[13+i], *r, *t, P.mdir[i], *va, *w, P.opt[0], P.opt[1], P.opt[3], hag); return np.array(o[:3]), np.array(o[3:6]), o[6], o[7]
@nb.njit(cache=True, error_model='numpy')
def deriv(P, y, duty, dfr, srv, wind, Vb, fail, ext, FN, comp):
    """fail[5] = 1 이면 그 모터 정지 (전기 끊김). ext[6] = 바깥 힘·모멘트 (몸축)."""
    dy = np.zeros(22); q = y[6:10]; R = rotm(q); w = y[10:13]; va = tv(R, y[3:6]-wind); srt = 0.
    for i in range(4): srt += .25*max(0., 1-y[13+i]/60.)
    F, M = aero(P, va, w, y[18:21], srt); F = F+ext[:3]; M = M+ext[3:6]; Hz = np.zeros(3); mp, mt = P.mp, P.mt; o0, o1, o2, o3 = P.opt[0], P.opt[1], P.opt[2], P.opt[3]; sl = P.slope; h0 = sl[0]*y[0]+sl[1]*y[1]+sl[2]*y[2]; hx, hy, hz = tv(R, sl)
    for i in range(4):
        r0, r1, r2 = mp[i, 0], mp[i, 1], mp[i, 2]; hag = h0+hx*r0+hy*r1+hz*r2; om = y[13+i]; a0, a1, a2, a3, a4, a5, Q, T = motor_(P.kT, P.kQ, P.rho, P.rT, P.rL, om, r0, r1, r2, mt[i, 0], mt[i, 1], mt[i, 2], P.mdir[i], va[0], va[1], va[2], w[0], w[1], w[2], o0, o1, o3, hag); F[0] += a0; F[1] += a1; F[2] += a2; M[0] += a3; M[1] += a4; M[2] += a5; I = (duty[i]*Vb-om*P.Kt)/P.R
        if I < 0 and o2 < .5: I = 0.
        if fail[i] > .5: I = 0.
        d = (P.Kt*(I-(P.I0 if om > 1 else 0.))-Q)/P.Jr
        if om <= 0 and d < 0: d = 0.
        dy[13+i] = d; jr = P.mdir[i]*P.Jr
        for k in range(3): Hz[k] += jr*om*mt[i, k]; M[k] -= jr*d*mt[i, k]
    x = P.fp; n = y[17]/(2*np.pi); u = va[0]
    if fail[4] > .5 or (dfr <= 0 and y[17] < 60): T = -.5*P.rho*x[8]*abs(u)*u*(1. if y[17] < 60 else .3); Q = 0.; dn_ = -y[17]*4.; Tr = 0.
    else:
        J = max(u, 0.)/max(n*x[7], 1e-3) if n > 1 else 0.; J = min(J, 1.5); CT = np.interp(J, P.ftab[0], P.ftab[1]); CP = np.interp(J, P.ftab[0], P.ftab[2]); T = CT*P.rho*n*n*x[7]**4; Q = CP*P.rho*n*n*x[7]**5/(2*np.pi); I = max((dfr*Vb-y[17]*x[4])/x[5], 0.); dn_ = (x[4]*(I-(x[6] if y[17] > 1 else 0.))-Q)/x[3]; Tr = Q
    if y[17] <= 0 and dn_ < 0: dn_ = 0.
    dy[17] = dn_; F[0] += T; fx = np.array([T, 0., 0.]); M += cross(x[:3], fx); M[0] -= Tr; Hz[0] += x[3]*y[17]      # 앞 프롭: 뒤에서 보아 시계 방향 -> 기체는 왼쪽으로 구름
    M -= cross(w, Hz); Fw = mv(R, F); FN[:] = 0.; comp[:] = 0.
    if y[2] > -1.2-abs(P.slope[0]*y[0])*1.2-abs(P.slope[1]*y[1])*1.2: Fc, Mc, hit = contact(P, y, R, FN, comp); Fw = Fw+Fc; M = M+Mc
    dy[0:3] = y[3:6]; dy[3:6] = Fw/P.m; dy[5] += 9.80665; dy[10:13] = mv(P.Iinv, M-cross(w, mv(P.I, w))); a, b, c, e = q; o = w
    dy[6] = .5*(-b*o[0]-c*o[1]-e*o[2]); dy[7] = .5*(a*o[0]+c*o[2]-e*o[1]); dy[8] = .5*(a*o[1]-b*o[2]+e*o[0]); dy[9] = .5*(a*o[2]+b*o[1]-c*o[0])
    for k in range(3): r = (srv[k]-y[18+k])/.03; dy[18+k] = max(-300., min(300., r))      # 서보: 1차 지연 0.03 s, 최고 300 도/s (KST X08 표 0.09~0.12 s/60도 = 500~670 도/s 에 연결 부하 여유, 추정)
    return dy
@jit
def power(P, y, dfr, Vb, fail):
    W = 0.
    for i in range(4):
        if fail[i] < .5: W += np.interp(P.kT*P.rho/1.225*y[13+i]**2, P.pT, P.pc)
    if dfr > 0 and fail[4] < .5: I = max((dfr*Vb-y[17]*P.fp[4])/P.fp[5], 0.); W += dfr*Vb*I*1.05
    return W+8.      # 8 W = 전장·서보 (추정)
@jit
def step(P, y, dt, duty, dfr, srv, wind, Vb, fail, ext, FN, comp):
    k1 = deriv(P, y, duty, dfr, srv, wind, Vb, fail, ext, FN, comp); a = np.zeros(4); b = np.zeros(4)
    k2 = deriv(P, y+.5*dt*k1, duty, dfr, srv, wind, Vb, fail, ext, a, b); k3 = deriv(P, y+.5*dt*k2, duty, dfr, srv, wind, Vb, fail, ext, a, b); k4 = deriv(P, y+dt*k3, duty, dfr, srv, wind, Vb, fail, ext, a, b)
    z = y+dt/6*(k1+2*k2+2*k3+k4); z[6:10] /= np.sqrt(z[6]**2+z[7]**2+z[8]**2+z[9]**2); z[13:18] = np.maximum(z[13:18], 0.); return z
def y0(pos=(0, 0, -20.), vel=(0, 0, 0), eul=(0, 0, 0), om=(0, 0, 0), lift=0., front=0.):
    y = np.zeros(22); y[0:3] = pos; y[3:6] = vel; p, t, s = np.radians(eul)/2; c, S = np.cos, np.sin
    y[6:10] = [c(p)*c(t)*c(s)+S(p)*S(t)*S(s), S(p)*c(t)*c(s)-c(p)*S(t)*S(s), c(p)*S(t)*c(s)+S(p)*c(t)*S(s), c(p)*c(t)*S(s)-S(p)*S(t)*c(s)]; y[10:13] = om; y[13:17] = lift; y[17] = front; return y
