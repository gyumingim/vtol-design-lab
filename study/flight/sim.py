"""닫힌 고리 비행 모의: plant.py + ArduPilot QuadPlane **구조를 흉내 낸** 단순 제어기 (ArduPilot 코드가 아님) + 센서 오차·지연 + 바람 (로그 높이 분포 + Dryden MIL-F-8785C 낮은 고도식 + 1-cos).
흉내 낸 것: 자리 P -> 속도 PI -> 기울기 -> 각속도 P -> 각속도 PID -> 섞기 (구름·피치 먼저, 요는 남은 만큼), 천이 = 앞 모터로 속도를 낸 뒤 리프트를 5 s 에 걸쳐 줄임, 느려지면 리프트 도움 (Q_ASSIST), 착지 6 m 아래 0.5 m/s, 바람개비 돌기 (Q_WVANE).
모드: 0 호버, 1 가기 천이, 2 순항, 3 오기 천이, 4 착지, 5 끔."""
from plant import *
Ctl = collections.namedtuple('Ctl', 'g m I B Ainv A3 der Vs th0 kT')
GN = dict(kph=.7, kvh=1.5, kih=.35, kpz=1.0, kvz=3.0, kiz=1.0, kat=3.2, kya=1.0, krp=7.0, kirp=4.0, krd=.0, kyr=2.2, kiyr=.8, ratem=1.8, yawm=.8, lean=30., wv=1.5, dutym=.8, kaf=2.2, krf=6.0, kif=4.0, vc=19.17, vas=14.0, tramp=5.0, thb=0., acch=2.5, lpf=30., yhead=.12, land=.5, desc=1.5, kvt=.12, kit=.05, bdec=2.0, fkr=10.0, fka=3.0, ktz=0., dutyy=.8)
GK = list(GN); GI = {k: i for i, k in enumerate(GK)}
K_kph, K_kvh, K_kih, K_kpz, K_kvz, K_kiz, K_kat, K_kya, K_krp, K_kirp, K_krd, K_kyr, K_kiyr, K_ratem, K_yawm, K_lean, K_wv, K_dutym, K_kaf, K_krf, K_kif, K_vc, K_vas, K_tramp, K_thb, K_acch, K_lpf, K_yhead, K_land, K_desc, K_kvt, K_kit, K_bdec, K_fkr, K_fka, K_ktz, K_dutyy = range(37)
def ctl(P, aero, gains=None):
    """P = 제어기가 아는 (명목) 기체."""
    g = np.array([{**GN, **(gains or {})}[k] for k in GK], float); M = np.zeros((4, 4))
    for i in range(4): f = P.mt[i]; m = np.cross(P.mp[i], f)-P.mdir[i]*P.kQ/P.kT*f; M[:, i] = [-f[2], *m]
    d = json.loads(AERO.read_text(encoding='utf8'))['linear_alpha3']; Vs = float(np.mean(aero['stall']['실속kmh'][1:2]))/3.6*np.sqrt(P.m/6.938); al0 = _trim(P)
    A3 = np.zeros((4, 4, 3))
    for k in range(4): s = [i for i in range(4) if i != k]; A3[k][s] = np.linalg.inv(M[:3][:, s])
    return Ctl(g, P.m, P.I.copy(), M, np.linalg.inv(M), A3, np.array([d['Cl_ail'], d['Cm_ele'], d['Cn_rud']]), Vs, al0, P.kT)
def _trim(P, V=19.17):
    from scipy.optimize import fsolve
    def f(x): a = np.radians(x[0]); F, M = aero(P, V*np.array([np.cos(a), 0, np.sin(a)]), np.zeros(3), np.array([0., x[1], x[1]]), 1.); return [-F[2]*np.cos(a)+F[0]*np.sin(a)+11*np.sin(a)-P.m*G, M[1]+.16]
    return float(np.radians(fsolve(f, [4., -2.])[0]))
@jit
def wrap(a): return (a+np.pi) % (2*np.pi)-np.pi
@jit
def eul(R): return np.arctan2(R[2, 1], R[2, 2]), -np.arcsin(max(-1., min(1., R[2, 0]))), np.arctan2(R[1, 0], R[0, 0])
@jit
def rot2(ph, th, ps):
    a, b, c, d, e, f = np.cos(ph), np.sin(ph), np.cos(th), np.sin(th), np.cos(ps), np.sin(ps); return np.array([[c*e, b*d*e-a*f, a*d*e+b*f], [c*f, b*d*f+a*e, a*d*f-b*e], [-d, b*c, a*c]])
@jit
def tmax(P, V, d):
    a = P.R*P.kQ/P.Kt; b = P.Kt; c = P.R*P.I0-d*V; w = (-b+np.sqrt(max(b*b-4*a*c, 0.)))/(2*a); return P.kT*w*w
@jit
def run(P, C, y, seed, Tend, tr, wind, gust, bias, noise, delay, sdelay, prog, fl, log, every, est):
    """tr = [N, E, 높이 m, 기수 rad, 바람개비 0/1, 기수 고정 0/1]
    wind = [6 m 바람 N, E, 난류 기준 바람 W20 m/s (0 = 난류 없음), 높이 분포 1/0]; gust = [크기, N, E, 아래, 시작 s, 길이 s]
    bias = [기울기 x, y rad, 속도 N, E, D m/s]; noise = [자이로 rad/s, 자세 rad, 속도 m/s, 대기속도 m/s] ; delay, sdelay = 2.5 ms 칸 수
    prog = [시작 모드, 호버 시간, 순항 시간, 착지까지 호버 시간, 도움 켬 0/1, 착지 1/0]
    fl = [고장 모터 (-1 없음, 4 = 앞), 조건 종류 (0 시각, 1 대기속도 이상 (모드 1), 2 순항 뒤 시각), 값, 알아챔 지연 s (<0 = 모름), 방법 (0 호버 유지, 1 고정익으로)]
    est[12] = 추정기 오차: 0-1 자리 치우침 N, E m / 2 높이 치우침 m (+ = 실제보다 높게 봄) / 3 자리 떠돌이 m/√s / 4 높이 떠돌이 m/√s / 5 자리 튐 m / 6 높이 튐 m / 7 튀는 때 s (<0 없음, 1 s 로 사라짐) / 8 속도 튐 m/s (0.5 s 로 사라짐) / 9-11 자이로 치우침 rad/s
    돌려줌: y, S (요약), TD (착지 기록). S[40..43] = 채점 구간 앞 절반·뒤 절반의 피치 흔들림 폭, 구름 흔들림 폭 (도)"""
    np.random.seed(seed); g = C.g; h = .0025; n = int(Tend/h); S = np.zeros(48); pw = np.zeros(3); mm = np.array([1e9, -1e9]*4); tmid = .5*(tr[5]+Tend); eo = bool(np.any(est[:7] != 0) or np.any(est[8:] != 0)); TD = np.zeros(60); buf = np.zeros((128, 14)); cb = np.zeros((128, 8)); FN, comp = np.zeros(4), np.zeros(4); iv = np.zeros(3); ir = np.zeros(3); wf = np.zeros(3); wd = np.zeros(5); fail = np.zeros(5); ext = np.zeros(6)
    mode = int(prog[0]); tm = 0.; Vb = ocv(P.bat[1])*P.bat[3]; tgt = tr[:4].copy(); thI = C.th0; spI = .0; dfr = 0.; duty = np.zeros(4); srv = np.zeros(3); lr = 0; ramp = 1. if mode != 2 else 0.; tf = -1.; tdc = 0.; hit = False; psr = tgt[3]; wmin = 1e9; phr = 0.; t_no = 0.; det = False; iv[2] = 0.; lastF = np.zeros(3); hv = 0.; sat = False; hold = False; w20 = wind[2]; ay = 0.; Vf = max(rotm(y[6:10])[:, 0].copy()@(y[3:6]-np.array([wind[0], wind[1], 0.])), 0.)
    W0 = np.array([wind[0], wind[1], 0.]); Wm = np.sqrt(W0@W0); ud = W0/Wm if Wm > .01 else np.array([1., 0., 0.]); ld = np.array([-ud[1], ud[0], 0.]); st = np.zeros(8); hmin_t = 1e9; S[11] = 1e9; S[18] = 1e9; S[20] = 1e9
    for i in range(128): buf[i, 0:3] = y[0:3]; buf[i, 3:6] = y[3:6]; buf[i, 6:10] = y[6:10]; buf[i, 10:13] = y[10:13]; buf[i, 13] = 0.
    if mode == 2: spI = .75
    for k in range(n):
        t = k*h; R = rotm(y[6:10]); ph, th, ps = eul(R); hag = max(-y[2], .05)
        # ---- 바람
        sh = np.log(max(hag, .1)/.0457+1e-9)/np.log(6.096/.0457) if wind[3] > 0 else 1.; w = W0*max(sh, .1)
        if w20 > 0:
            hf = max(10., min(1000., hag*3.281)); q = .177+.000823*hf; Lu = hf/q**1.2/3.281; Lw = hf/3.281; sw = .1*w20; su = sw/q**.4; Va = max(np.sqrt((y[3]-w[0])**2+(y[4]-w[1])**2+y[5]**2), .5*w20, 1.); a = Va/Lu; wd[0] += -a*wd[0]*h+su*np.sqrt(2*a*h)*np.random.standard_normal()
            for j, (L, s) in enumerate(((Lu, su), (Lw, sw))): a = Va/L; x1, x2 = wd[1+2*j], wd[2+2*j]; wd[1+2*j] = x1+h*x2; wd[2+2*j] = x2+h*(-a*a*x1-2*a*x2)+np.sqrt(h)*np.random.standard_normal()*a**1.5*s
            a1, a2 = Va/Lu, Va/Lw; w = w+ud*wd[0]+ld*(wd[1]+1.7320508/a1*wd[2]); w[2] += wd[3]+1.7320508/a2*wd[4]
        if gust[0] != 0 and gust[4] <= t < gust[4]+gust[5]: w = w+gust[1:4]*gust[0]*.5*(1-np.cos(2*np.pi*(t-gust[4])/gust[5]))
        va = tv(R, y[3:6]-w); V = np.sqrt(d3(va, va)); alp = np.arctan2(va[2], va[0]) if V > 1 else 0.
        # ---- 재기 (치우침 + 잡음 + 지연)
        b = buf[k % 128]; b[0:3] = y[0:3]; b[3:6] = y[3:6]+bias[2:5]+noise[2]*np.random.standard_normal(3); b[6:10] = y[6:10]; b[10:13] = y[10:13]+noise[0]*np.random.standard_normal(3); b[13] = max(va[0]+noise[3]*np.random.standard_normal(), 0.)
        if eo:
            for j in range(2): pw[j] += est[3]*np.sqrt(h)*np.random.standard_normal() if est[3] > 0 else 0.
            pw[2] += est[4]*np.sqrt(h)*np.random.standard_normal() if est[4] > 0 else 0.; q1 = np.exp(-(t-est[7])) if est[7] >= 0 and t >= est[7] else 0.; b[0] += est[0]+pw[0]+q1*est[5]; b[1] += est[1]+pw[1]; b[2] -= est[2]+pw[2]+q1*est[6]; b[3] += q1*q1*est[8]; b[10:13] += est[9:12]
        e = buf[(k-delay) % 128] if k >= delay else buf[0]
        Rm = rotm(e[6:10]); a, c = bias[0]+noise[1]*np.random.standard_normal(), bias[1]+noise[1]*np.random.standard_normal(); Rm = Rm@np.array([[1., 0., c], [0., 1., -a], [-c, a, 1.]]); wf += (e[10:13]-wf)*min(h*2*np.pi*g[K_lpf], 1.); Vf += (e[13]-Vf)*h/.3; pe, ve, Vm = e[0:3], e[3:6], Vf; phm, thm, psm = eul(Rm)
        # ---- 고장
        if fl[0] >= 0 and tf < 0 and ((fl[1] == 0 and t >= fl[2]) or (fl[1] == 1 and mode == 1 and V >= fl[2]) or (fl[1] == 2 and mode == 2 and tm >= fl[2])): tf = t; fail[int(fl[0])] = 1.; hv = -y[2]; S[30] = t; S[31] = hv; S[32] = V
        if tf >= 0 and not det and fl[3] >= 0 and t >= tf+fl[3]:
            det = True
            if fl[0] < 4 and (mode == 1 and fl[4] == 1): mode = 2; tm = 0.; ramp = 0.; tgt[2] = -y[2]; spI = 1.
        kf = int(fl[0]) if (det and fl[0] < 4) else -1
        # ---- 모드
        tm += h
        if mode == 0 and prog[1] >= 0 and tm >= prog[1]:
            mode = 4 if prog[2] < 0 else 1; tm = 0.; psr = psm
            if mode == 1: hv = tgt[2]
        elif mode == 1:
            if ramp >= 1. and Vm < 1.2*C.Vs: tm = 0.
            else: ramp = max(0., ramp-h/g[K_tramp])
            if ramp <= 0: mode = 2; tm = 0.
        elif mode == 2 and prog[2] >= 0 and tm >= prog[2]: mode = 3; tm = 0.; ramp = 1.; iv[:] = 0.; hold = False
        elif mode == 3 and hold and tm >= prog[3] and prog[5] > 0: mode = 4; tm = 0.
        if mode == 2 and fail[4] > .5 and prog[4] > 0 and (Vm < g[K_vas] or -pe[2] < 30.) and t > tf+1.: mode = 3; tm = 0.; ramp = 1.; iv[:] = 0.; hold = False; tgt[2] = -y[2]
        # ---- 바깥 고리
        Rh = np.array([np.cos(psm), np.sin(psm)]); lat = np.array([-np.sin(psm), np.cos(psm)]); T = 0.; Lc = np.zeros(3); wc = np.zeros(3); assist = mode == 2 and prog[4] > 0 and Vm < g[K_vas] and kf < 0 and fail[4] < .5
        vtol = mode in (0, 1, 3, 4) or assist
        if vtol:
            if mode == 4: vz = g[K_desc] if pe[2] < -6. else g[K_land]
            else: vz = max(-2., min(2., g[K_kpz]*(-tgt[2]-pe[2])))
            ez = vz-ve[2]; iz = iv[2]+g[K_kiz]*ez*h
            if not (sat and (iz-iv[2]) < 0): iv[2] = max(-6., min(6., iz))
            az = max(-6., min(8.8, g[K_kvz]*ez+iv[2])); fz = C.m*(9.80665-az)
            if mode == 0 or mode == 4 or (mode == 3 and hold): vh = g[K_kph]*(tgt[0:2]-pe[0:2]); vl = np.sqrt(vh@vh); vh = vh*min(1., 4./max(vl, 1e-6))
            else: vh = np.zeros(2)
            eh = vh-ve[0:2]; ah = g[K_kvh]*eh+iv[0:2]; am = np.sqrt(ah@ah); lim = 9.80665*np.tan(np.radians(g[K_lean]))
            if mode in (0, 4) or hold: 
                if am < lim and not hit: iv[0:2] += g[K_kih]*eh*h
            if mode == 3 and not hold: ah = eh*.8; am = np.sqrt(ah@ah); lim = g[K_bdec]
            if am > lim: ah = ah*lim/am
            fa, fl_ = ah@Rh, ah@lat
            cz = 0.
            if g[K_ktz] > 0 and Vm > 10. and (mode == 1 or (mode == 3 and not hold)): cz = max(-.15, min(0., g[K_ktz]*(max(-2.5, min(2.5, .5*(tgt[2]+pe[2])))+ve[2])/Vm))      # 위로 솟으면 기수를 내림
            if mode == 1 or mode == 2: thc = C.th0+g[K_thb]+cz; phc = fl_/9.80665 if Vm < 9 else max(-.35, min(.35, 1.2*wrap(psr-psm))); phc = max(-.35, min(.35, phc))
            else:
                lt = np.radians(g[K_lean]) if hold or mode != 3 else np.radians(np.interp(Vm, np.array([5., 9., 14., 20.]), np.array([25., 14., 6., 4.]))); D = max(9.80665-az, 4.) if not (mode == 3 and not hold) else 9.80665; thc = max(-lt, min(lt, -np.arctan(fa/D)))+cz
                phc = np.arctan(fl_/D*np.cos(thc))
            if mode == 3 and not hold and np.sqrt(ve[0]**2+ve[1]**2) < 2.: hold = True; tgt[0:2] = pe[0:2]; psr = psm; tm = 0.; iv[0:2] = 0.
            if tdc > .1 or kf >= 0: thc = 0.; phc = 0.; psr = psm if kf >= 0 else psr      # 모터 하나 잃으면 자리·기수 버리고 수평만
            if tr[4] > 0 and mode in (0, 4) or (tr[4] > 0 and hold): lean = phc if abs(phc) > .02 else 0.; bk = max(thc-.03, 0.)*(1. if phc >= 0 else -1.); psr = wrap(psr+max(-.6, min(.6, g[K_wv]*(lean+bk)))*h) if tdc <= 0 else psr
            Rd = rot2(phc, thc, psm); zd = Rm.T@Rd[:, 2]; sn = np.sqrt(zd[0]**2+zd[1]**2); an = np.arctan2(sn, zd[2]); f_ = an/max(sn, 1e-6); ka = g[K_kat] if kf < 0 else g[K_fka]; wc[0] = -zd[1]*f_*ka; wc[1] = zd[0]*f_*ka; wc[2] = max(-g[K_yawm], min(g[K_yawm], g[K_kya]*wrap(psr-psm))); T = fz/max(Rm[2, 2], .6)
            if tdc > .1: wc[2] = 0.
            T *= 1. if mode != 2 else .6
            T = T*(ramp if mode == 1 else 1.)
        if mode == 1 and ramp >= 1.: dfr = min(1., dfr+h/1.0); spI = .8
        elif mode == 1: ev = g[K_vc]-Vm; spI = max(0., min(1., spI+g[K_kit]*ev*h)); dfr = max(0., min(1., spI+g[K_kvt]*ev))
        elif mode == 2:
            hc = max(-2.5, min(2.5, .5*(tgt[2]+pe[2]))); hd = -ve[2]; Vr = max(Vm, 10.); thI = max(-.15, min(.25, thI+.25*(hc-hd)/Vr*h)); lv = max(0., (1.12*C.Vs-Vm)*.06); thc = max(-.35, min(.30, thI+hc/Vr+.5*(hc-hd)/Vr-lv)); phc = max(-.5, min(.5, 1.2*wrap(psr-psm)))
            if fail[4] > .5: thc = max(-.35, min(.2, C.th0-.17+.08*(Vm-1.25*C.Vs))); dfr = 0.
            else: ev = g[K_vc]-Vm; spI = max(0., min(1., spI+g[K_kit]*ev*h)); dfr = max(0., min(1., spI+g[K_kvt]*ev))
            wc[0] = g[K_kaf]*(phc-phm); wc[1] = g[K_kaf]*(thc-thm)*np.cos(phm)+9.80665/Vr*np.tan(phm)*np.sin(phm); wc[2] = 9.80665/Vr*np.tan(phm)*np.cos(phm)
        else: dfr = 0.
        for j in range(2): wc[j] = max(-g[K_ratem], min(g[K_ratem], wc[j]))
        er = wc-wf; fw = mode == 2 and not assist; kp = np.array([g[K_krp], g[K_krp], g[K_kyr]]) if not fw else np.array([g[K_krf], g[K_krf], 3.]); ki = np.array([g[K_kirp], g[K_kirp], g[K_kiyr]]) if not fw else np.array([g[K_kif], g[K_kif], 0.])
        if not (sat and not fw): ir += ki*er*h
        if tdc > .1: ir *= (1-h*3)
        ir = np.minimum(np.maximum(ir, -6.), 6.); 
        if kf >= 0 and not fw: kp = np.array([g[K_fkr], g[K_fkr], 0.]); ir[:] = 0.
        acc = kp*er+ir; Mc = C.I@acc; Mc = Mc+cross(wf, C.I@wf)*(1. if kf >= 0 else .0)
        # ---- 조종면
        qS = .5*1.225*max(Vm, 8.)**2*P.Sref; ws = 1. if fw else max(0., min(1., (Vm-8)/7)); ail = ws*Mc[0]/(qS*P.bref*C.der[0]); ele = ws*Mc[1]/(qS*P.cref*C.der[1]); rud = ws*Mc[2]/(qS*P.bref*C.der[2]); rud = max(-15., min(15., rud)); ele = max(-20., min(20., ele)); sc = np.array([max(-20., min(20., ail)), max(-25., min(25., ele-rud)), max(-25., min(25., ele+rud))])
        # ---- 모터 섞기
        dc = np.zeros(4); dl_ = g[K_dutym] if kf < 0 else .98; Tm = tmax(P, Vb, dl_); sat = False; dy_ = max(g[K_dutyy], dl_); Ty = tmax(P, Vb, dy_) if dy_ > dl_ else Tm      # Ty = 요 몫까지 더했을 때의 상한
        if vtol and mode != 5 and kf < 0:
            wm = 1-.6*ws; Tn = .02*Tm; b0 = C.Ainv[:, 0]*T; rp = (C.Ainv[:, 1]*Mc[0]+C.Ainv[:, 2]*Mc[1])*wm; yw = C.Ainv[:, 3]*Mc[2]*wm; r = rp.max()-rp.min()
            if r > .98*Tm: rp *= .98*Tm/r; sat = True
            x = b0+rp
            if Ty > Tm and x.max() > Tm: x -= x.max()-Tm; sat = True
            room = max(min(Ty-x.max(), x.min()-Tn), g[K_yhead]*Tm); ym = np.abs(yw).max(); 
            if ym > room: yw *= room/ym; sat = True; ay += h
            x = x+yw; up = x.max()-Ty
            if up > 0: x -= up; sat = True
            dn = Tn-x.min()
            if dn > 0: x += dn
            x = np.minimum(np.maximum(x, Tn), Ty); T_ = x
        elif kf >= 0 and mode in (0, 3, 4, 1):      # 3개로: 요 버림, 기울기 먼저
            A = C.A3[kf]; x = A[:, 0]*T; rp = A[:, 1]*Mc[0]+A[:, 2]*Mc[1]; s = 1.
            for j in range(4):
                if j != kf and x[j]+rp[j] > Tm: s = min(s, max(0., (Tm-x[j])/max(rp[j], 1e-9)))
            T_ = np.minimum(np.maximum(x+rp, 0.), Tm); T_[kf] = 0.
        else: T_ = np.zeros(4)
        for j in range(4): o = np.sqrt(T_[j]/P.kT); dc[j] = min(dy_ if kf < 0 else dl_, (P.Kt*o+P.R*(P.kQ*o*o/P.Kt+P.I0))/Vb) if T_[j] > 0 else 0.
        if mode == 5: dc[:] = 0.; dfr = 0.; sc[:] = 0.
        q_ = cb[k % 128]; q_[0:4] = dc; q_[4] = dfr; q_[5:8] = sc; duty = dc; e2 = cb[(k-sdelay) % 128] if k >= sdelay else cb[0]; srv = e2[5:8].copy()
        # ---- 적분
        lo = 1e9; vd = 0.
        for j in range(4): lo = min(lo, d3(P.slope, y[0:3]+mv(R, P.feet[j])))
        near = lo < .03; ns = (10 if near else 1)*int(P.opt[4])
        for j in range(ns):
            y = step(P, y, h/ns, duty, dfr, srv, w, Vb, fail, ext, FN, comp)
            if near:
                sF = FN.sum()
                if sF > 0 or hit:
                    if not hit:
                        hit = True; vn = -(P.slope@y[3:6]); vt = y[3:6]+vn*P.slope; Rq = rotm(y[6:10]); cx = -(P.slope@Rq[:, 2]); vb = Rq.T@vt; TD[0] = t; TD[1] = vn; TD[2] = np.sqrt(vt@vt); TD[3] = np.degrees(np.arccos(min(1., cx))); TD[4] = vb[0]; TD[5] = vb[1]; nb_ = Rq.T@P.slope; TD[6] = np.degrees(np.arctan2(-nb_[0], -nb_[2])); TD[7] = np.degrees(np.arctan2(nb_[1], -nb_[2])); TD[8:11] = np.degrees(y[10:13]); TD[11] = duty.sum(); TD[12] = np.sqrt(w@w); TD[13] = np.sqrt((y[0]-tgt[0])**2+(y[1]-tgt[1])**2)
                    if sF > TD[14]: TD[14] = sF; TD[15:19] = FN; Fc, Mc_, z_ = contact(P, y, rotm(y[6:10]), FN, comp); TD[19:22] = rotm(y[6:10]).T@Fc; TD[22] = t-TD[0]
                    fm = FN.max()
                    if fm > TD[23]: TD[23] = fm; TD[24:28] = FN; Fc, Mc_, z_ = contact(P, y, rotm(y[6:10]), FN, comp); TD[28:31] = rotm(y[6:10]).T@Fc
                    TD[31] = max(TD[31], comp.max()); R2 = rotm(y[6:10]); TD[32] = max(TD[32], np.degrees(np.arccos(max(-1., min(1., -(P.slope@R2[:, 2]))))))
                    for m in range(4): TD[33+m] = max(TD[33+m], FN[m]); TD[37+m] = max(TD[37+m], comp[m])
                    for m in range(len(P.strike)):
                        if d3(P.slope, y[0:3]+mv(R2, P.strike[m])) < 0: TD[41] = float(int(TD[41]) | (1 << m))
        I_ = power(P, y, dfr, Vb, fail)/Vb; soc = P.bat[1]+y[21]/P.bat[2]; Vb += (ocv(min(soc, 1.))*P.bat[3]-I_*P.bat[0]-Vb)*.2; y[21] += I_*h/3600; S[25] = max(S[25], I_); S[26] = Vb
        if hit:
            if FN.sum() > 5: tdc += h
            if mode == 4 and tdc > .6 and np.sqrt(y[3:6]@y[3:6]) < .15: mode = 5; TD[42] = t
            if mode == 5 and t > TD[42]+1.5: S[0] = max(S[0], 0.); S[29] = 1; S[1] = t; break
            if t > TD[0]+12: S[1] = t; break
        # ---- 요약
        tilt = np.degrees(np.arccos(max(-1., min(1., R[2, 2])))); S[1] = t
        if not hit:
            S[2] = max(S[2], tilt)
            if tilt > 75 or (-y[2] > 400): S[0] = 1; S[27] = t; break
        if not near and mode != 5:
            lowest = 1e9
            for m in range(len(P.strike)): lowest = min(lowest, d3(P.slope, y[0:3]+mv(R, P.strike[m])))
            if lowest < 0: S[0] = 2; S[27] = t; S[33] = y[5]; break
        if hit and TD[32] > 60: S[0] = 3; S[27] = t; break
        if t >= tr[5] and not hit:      # 채점 구간 (tr[5] 부터)
            d = np.sqrt((y[0]-tgt[0])**2+(y[1]-tgt[1])**2) if (mode in (0, 4) or hold) else 0.; S[3] = max(S[3], d); S[4] = max(S[4], abs(y[2]+tgt[2]) if mode in (0, 1, 2) else 0.); S[5] = max(S[5], tilt); S[6] = max(S[6], abs(np.degrees(wrap(ps-psr)))); S[7] += h; dm = duty.max()/max(g[K_dutym], g[K_dutyy])
            if dm > .95 and vtol: S[8] += h
            if sat: S[9] += h
            S[10] += tilt*tilt*h; S[24] += dm*h; j = 4 if t >= tmid else 0; a1, a2 = np.degrees(th), np.degrees(ph); mm[j] = min(mm[j], a1); mm[j+1] = max(mm[j+1], a1); mm[j+2] = min(mm[j+2], a2); mm[j+3] = max(mm[j+3], a2)
        if mode in (1, 2, 3) and not hold:
            S[11] = min(S[11], -y[2]-tgt[2]); S[12] = max(S[12], -y[2]-tgt[2])
            if V > .9*C.Vs: S[13] = max(S[13], np.degrees(alp))
            if vtol: S[14] = max(S[14], duty.max()/g[K_dutym]); S[19] += h if duty.max()/g[K_dutym] > .9 else 0.
            if ramp < 1 and mode == 1 and S[15] == 0: S[15] = V
            if mode == 1: S[16] += h
            if mode == 3: S[17] += h
            if mode == 2: S[18] = min(S[18], V); S[21] = max(S[21], abs(srv[1]), abs(srv[2])); S[22] += dfr*h; S[23] += h; S[34] = max(S[34], np.degrees(alp))
        if assist: S[28] += h
        if tf >= 0: S[20] = min(S[20], -y[2]); S[35] = max(S[35], np.abs(y[12])); S[36] = max(S[36], tilt)
        if k % every == 0 and k//every < len(log):
            L = log[k//every]; L[0] = t; L[1:4] = y[0:3]; L[4:7] = y[3:6]; L[7] = np.degrees(ph); L[8] = np.degrees(th); L[9] = np.degrees(ps); L[10:13] = np.degrees(y[10:13]); L[13] = V; L[14] = np.degrees(alp); L[15:19] = duty; L[19] = dfr; L[20:23] = y[18:21]; L[23] = Vb; L[24] = I_; L[25] = mode; L[26] = FN.sum(); L[27:30] = w; L[30] = sat; L[31] = np.degrees(psr); S[37] = k//every
    for j in range(2): S[40+j] = max(mm[4*j+1]-mm[4*j], 0.); S[42+j] = max(mm[4*j+3]-mm[4*j+2], 0.)
    S[38] = mode; S[39] = ay; return y, S, TD
LOGC = 't N E D vN vE vD roll pitch yaw p q r Va alpha d0 d1 d2 d3 dfr ail rudR rudL Vb I mode FN wN wE wD sat yawref'.split()
_AC = {}
def nominal(gains=None, **k):
    key = json.dumps([k, gains], sort_keys=True, default=str)
    if key not in _AC: a = load_aero(); P = build(aero=a, **k); _AC[key] = (P, ctl(P, a, gains), a)
    return _AC[key]
SENS0 = (np.zeros(5), np.zeros(4)); SENS = np.array([np.radians(.4), np.radians(.15), .05, .3])      # 잡음 (추정)
def gains():
    f = H/'gains.json'; return json.loads(f.read_text(encoding='utf8'))['gains'] if f.exists() else None
def fly(P, C, start='hover', h=10., yaw=0., T=30., wind=(0, 0, 0, 0), gust=(0, 0, 0, 0, 0, 1), bias=None, noise=None, delay=8, sdelay=4, prog=(0, -1, -1, 2, 1, 1), fl=(-1, 0, 0, 0, 0), seed=0, wv=0, score=0., every=0, target=None, y=None, est=None):
    if y is None:
        if start == 'hover': y = y0(pos=(0, 0, -h), eul=(0, 0, yaw), lift=420.)
        else: V = 19.17; y = y0(pos=(0, 0, -h), vel=(V*np.cos(np.radians(yaw))+wind[0], V*np.sin(np.radians(yaw))+wind[1], 0), eul=(0, np.degrees(C.th0), yaw), front=1000.); y[19:21] = -2
    log = np.zeros((int(T/.0025/every)+2 if every else 1, 32)); tr = np.array([*(target or (0., 0.)), h, np.radians(yaw), wv, score], float)
    y, S, TD = run(P, C, y, seed, T, tr, np.array(wind, float), np.array(gust, float), np.zeros(5) if bias is None else np.array(bias, float), np.zeros(4) if noise is None else np.array(noise, float), int(delay), int(sdelay), np.array(prog, float), np.array(fl, float), log, every or 10**9, np.zeros(12) if est is None else np.array(est, float))
    return y, S, TD, log[:int(S[37])+1] if every else None
