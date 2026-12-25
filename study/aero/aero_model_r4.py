"""4판 후보 (12-25, 비행 시험은 아직 3판을 씀). aero_model.py 3판과 다른 점 두 가지: (1) 꼬리 판 실속을 부드럽게 (SMOOTH), (2) 옆미끄럼 피치·롤 보정을 25~150도 RANS 로 다시 맞춤 (SIDE).
아래는 3판 설명 그대로.
전 기체 공력 모델 (부품 쌓기, 준정상). 날개 = UIUC 실험 극곡선 + 비선형 양력선 (Weissinger), 꼬리 = 판별 NACA0010 + 내리흐름, 나머지 = 실제 치수 x 문헌 항력계수.
몸축: x 앞, y 오른쪽, z 아래. 힘 계수 = 힘/(q S), 모멘트 = q S b / q S c, 기준점 = 무게중심. 각속도 rad/s.
조종 (도): ail + = 오른쪽 굴림 (오른쪽 에일러론 위, 왼쪽 아래), ele + = 두 러더베이터 뒷전 아래 (머리 숙임), rud + = 코 왼쪽 (오른쪽 판 뒷전 위, 왼쪽 판 뒷전 아래, AVL 부호와 같음).
리프트 프롭이 도는 천이 (바람 섞임) 는 안 들어감 (정지한 프롭). 앞 프롭 바람도 안 들어감."""
from aerolib import *; import functools, aerosandbox as asb
CG = np.array([M0['xcg'], 0, M0['zcg']]); S_, C_, B_ = W['S'], W['c'], W['b']
def frd(x, y, z): return np.array([-(x-CG[0]), y, -(z-CG[2])])
AL2 = np.arange(-180., 180.5, .5)      # 뒤바람까지
@functools.lru_cache(None)
def wing_table(surf, Re):      # surf 0 매끈 ~ 1 띠. (받음각, cl, cd, cm)
    def g(clean):
        P = polar_exp(clean); ks = [200000, 300000, 400000]; T = []
        for k in ks:
            q = P[k]; q = q[:np.argmax(q[:, 1])+1] if clean else q; e = extend90(q[:, 0], q[:, 1], q[:, 2], 0, 1.8); T.append(np.array([np.interp(AL2, e[:, 0], e[:, j]) for j in (1, 2)]))
        r = np.clip(Re, 2e5, 4e5); return np.array([[np.interp(np.log(r), np.log(ks), [t[j][i] for t in T]) for i in range(len(AL2))] for j in (0, 1)])*np.array([[1.], [(min(Re, 2e5)/2e5)**-.4]])
    a, b = g(True), g(False); t = (1-surf)*a+surf*b
    x = np.radians(AL2); sn = np.sin(x); c90 = float(np.interp(90., AL2, t[1])); cnr = c90/1.98*np.sign(sn)/(.222+.283/np.maximum(np.abs(sn), 1e-4)); rv = np.abs(AL2) > 90; cam = .25*np.cos(x)**2; cnr = cnr+cam; t = np.where(rv, np.array([cnr*np.cos(x), np.abs((cnr-cam)*sn)+.05]), t)      # 뒤에서 부는 바람: 평판 식 (Lindenburg 꼴) + 휜 날개 몫 0.25 와 항력 0.05 (RANS 180도 한 점에 맞춤)
    r = asb.Airfoil(name='sd', coordinates=FOIL).get_aero_from_neuralfoil(alpha=np.arange(-6, 14.1, .5), Re=Re, model_size='large'); cm = np.interp(AL2, np.arange(-6, 14.1, .5), r['CM'])-.008      # UIUC 가 잰 Cm (-0.096) 에 맞춤 (NeuralFoil -0.088)
    cn = t[0]*np.cos(np.radians(AL2))+t[1]*np.sin(np.radians(AL2)); st = np.clip((np.abs(AL2-4)-9)/10, 0, 1); cm = cm*(1-st)-st*(cn-np.where(rv, cam, 0.))*.25*np.abs(AL2)/90-np.where(rv, .05*cam, 0.)      # 실속 뒤 압력 중심 1/4 -> 1/2 시위 (평판)
    return t[0], t[1], cm
def tail_table(Re, d):      # 2.5도 격자 사이를 이음 (반올림 계단 없애기)
    d = float(np.clip(d, -30, 30)); i = np.floor(d/2.5)*2.5; f = (d-i)/2.5; A = _tail(Re, float(i))
    if f < 1e-9: return A
    B = _tail(Re, float(i+2.5)); return tuple(p*(1-f)+q*f for p, q in zip(A, B))
@functools.lru_cache(None)
def _tail(Re, d):      # NACA0010, 뒷전 플랩 d 도 (30 %), 2D. 10 % 에서 난류로 (힌지 틈·층 자국): 매끈하면 Re 18만에서 0도 근처 기울기가 두 배였다가 2~6도에서 20 % 낮아짐 (XFOIL) -> 불확실성에 넣음
    al = np.arange(-14, 14.1, .5); cs = [asb.ControlSurface(symmetric=True, deflection=float(d), hinge_point=RV['h'])] if d else []; r = asb.Airfoil('naca0010').get_aero_from_neuralfoil(alpha=al, Re=Re, control_surfaces=cs, model_size='large', xtr_upper=.1, xtr_lower=.1); cl, cd, cm = (np.array(r[k]) for k in ('CL', 'CD', 'CM'))
    i0, i1 = int(np.argmin(cl)), int(np.argmax(cl)); cm9 = 1.17      # 판 한 장 (34 x 14 cm) 90도: 1.11+0.02(a/b+b/a) = 1.17, 잰 값과 7 % 안 (Ortiz 외 2015 Energies 8:2438)
    x = np.radians(AL2); st = np.minimum(1, np.maximum(0, np.where(AL2 > al[i1], (AL2-al[i1])/16, np.where(AL2 < al[i0], (al[i0]-AL2)/16, 0.)))); fp = np.radians(.35*d); sn = np.sin(x+fp); cnp = cm9/1.98*np.sign(sn)/(.222+.283/np.maximum(np.abs(sn), 1e-4))      # 평판 법선력 (DNV-RP-C205 / Lindenburg 꼴, 90도 값만 가로세로비로 줄임)
   
    c0 = np.interp(AL2, al, cl); d0 = np.interp(AL2, al, cd); m0 = np.interp(AL2, al, cm); cl2 = cnp*np.cos(x); cd2 = np.abs(cnp*np.sin(x))+.02
    return c0*(1-st)+cl2*st, d0*(1-st)+cd2*st, m0*(1-st)-st*cnp*.25*np.abs(AL2)/90
def cf_turb(Re): return .455/np.log10(max(Re, 1e4))**2.58
# ---- 원통·덩어리: (이름, 중심 x y z, 축 방향, 길이, 지름, 옆바람 Cd, 축 방향 항력넓이 m2, 무리)
def bluff(cfg):
    E = []; m = 1e-3
    def cyl(n, a, b, d, cd, grp, ax=0., sh=1.): a, b = np.array(a)*m, np.array(b)*m; L = np.linalg.norm(b-a); E.append(dict(n=n, r=frd(*((a+b)/2)), e=np.array([-(b-a)[0], (b-a)[1], -(b-a)[2]])/L, A=L*d*m*sh, cd=cd, ax=ax, grp=grp))
    k = cfg
    for s in (1, -1):
        for i, x in enumerate((121., 284.)):      # 다리 틀 (12-25 곧은 다리): 옆바람 Cd 는 Hoerner 유한 원통, 뒤 틀은 앞 틀 그늘 (간격 8 지름)
            sh = 1. if i == 0 else k['legshade']; f = k['legfair']; q = [f'다리 틀 {"앞뒤"[i]}']; g = '다리'
            cyl('가로대 노출', (x, s*46.5, -14), (x, s*86.3, -14), 20, 1.05*f, g, sh=sh); cyl('모서리 08 가로', (x, s*86.3, -14), (x, s*111, -14), 26, 1.0*f, g, sh=sh); cyl('모서리 08 세로', (x, s*121.5, -70), (x, s*121.5, 17.5), 20.8, .95*f, g, sh=sh)
            cyl('다리 관', (x, s*121.5, -109.8), (x, s*121.5, -70), 14, 1.05*f, g, sh=sh); cyl('발캡', (x, s*121.5, -125.8), (x, s*121.5, -109.8), 17, .8, g, sh=sh)
        for x in (-194.775, 600.225):
            cyl('리프트 모터', (x, s*352.5, 63.5), (x, s*352.5, 97.4), 55.6, k['motcd'], '리프트 모터', ax=.0556**2*.785*.9); cyl('모터 받침', (x-20, s*352.5, 51), (x+20, s*352.5, 51), 12, 1., '리프트 모터', ax=.0004*k['motcd']/.65)
        cyl('붐', (-224.8, s*352.5, 51), (131, s*352.5, 51), 25, 1.1, '붐·관절·허브', ax=np.pi*.025*.356*.0052*1.1+.785*.025**2*.35); cyl('붐', (315, s*352.5, 51), (645.2, s*352.5, 51), 25, 1.1, '붐·관절·허브', ax=np.pi*.025*.33*.0052*1.1+.785*.025**2*.15)
        for x in (10, 408): cyl('접이 관절', (x-17, s*352.5, 51), (x+17, s*352.5, 51), 40, 1., '붐·관절·허브', ax=.785*(.040**2-.025**2)*.8*k['joint'])
        cyl('허브 (날개 밑)', (131, s*357, 45), (315, s*357, 45), 32, 1.1, '붐·관절·허브', ax=.043*.036*.35*k['joint']); cyl('리프트 ESC', (195, s*348.5, 22), (253, s*348.5, 22), 11, 1.1, '붐·관절·허브', ax=.025*.0113*2*.8)
    for x, i in ((120., 0), (285., 1)): cyl('다리 받침 07', (x, -46.5, -13.6), (x, 46.5, -13.6), 27, .75*k['legfair'], '다리', sh=1. if i == 0 else k['legshade'])
    cyl('꼬리관', (612, 0, 46.5), (805, 0, 46.5), 22, 1.1, '몸통·꼬리관', ax=np.pi*.022*.19*.0055); cyl('꼬리 블록', (800, 0, 50), (935, 0, 50), 60, 1.1, '몸통·꼬리관', ax=.05*.045*.15)
    # 몸통 단면 (앞 -83.8 ~ 630): 옆바람 = 폭 (위에서) / 높이 (옆에서). 축 방향은 아래 fus()
    R = np.array(PG['rings']); xs = np.linspace(-63.75, 612, 13)
    for a, b in zip(xs[:-1], xs[1:]):
        w = 2*np.interp((a+b)/2, R[:, 0], R[:, 2]); h = np.interp((a+b)/2, R[:, 0], R[:, 4]-R[:, 3]); zc = np.interp((a+b)/2, R[:, 0], (R[:, 4]+R[:, 3])/2); E.append(dict(n='몸통', r=frd((a+b)/2*m, 0, zc*m), e=np.array([1., 0, 0]), box=(w*m*(b-a)*m, h*m*(b-a)*m), cd=1.05, ax=0., grp='몸통·꼬리관'))
    return E
def fus_ax(V, k=1.0):      # 몸통 축 방향 항력넓이: 젖은 넓이 마찰 x 모양 + 뚜껑 틈·나사 (10 %) + 앞 식힘 구멍 (추정)
    R = np.array(PG['rings']); x = R[:, 0]/1e3; a, b = R[:, 2]/1e3, (R[:, 4]-R[:, 3])/2e3; per = np.pi*(3*(a+b)-np.sqrt((3*a+b)*(a+3*b))); Sw = float(np.trapezoid(per, x)); L = x[-1]-x[0]+.02; f = L/(2*np.sqrt(R[:, 1].max()/1e6/np.pi)); return (Sw*cf_turb(V*L/NU)*(1+60/f**3+f/400)*1.10+.0008)*k
BASE = dict(surf=.5, legfair=1., legshade=.65, motcd=.65, joint=1., propang=.5, propA=.0035, propA0=.0003, propN=.0128*1.15, misc=.0010, propCN=.3, fus=1., tailinc=0., kt=None, kd=None, kb=1., clb=0., wash=1., n=60)
CAL = json.loads((RES/'cal.json').read_text(encoding='utf8')) if (RES/'cal.json').exists() else {}
for _k, _v in dict(kt=.715, ka=.47, ks=.8, kd=3.2, clb=0.).items(): CAL.setdefault(_k, _v)
def tau(d, h, surf='sd'):      # 플랩 효과 (도 -> 받음각 도), NeuralFoil 점성, 받음각 4 도 근처
    a = np.array([2., 4., 6.]); f = asb.Airfoil(name='sd', coordinates=FOIL); q = f.get_aero_from_neuralfoil(alpha=a, Re=2.7e5, control_surfaces=[asb.ControlSurface(deflection=float(d), hinge_point=h)], model_size='large'); q0 = f.get_aero_from_neuralfoil(alpha=a, Re=2.7e5, model_size='large')
    return float((q['CL']-q0['CL']).mean()/.1097), float((q['CD']-q0['CD']).mean()), float((q['CM']-q0['CM']).mean())
AT = np.arange(-25., 25.1, 5.); ATT = np.array([tau(d, AIL['h']) if d else (0., 0., 0.) for d in AT])
_L = {}
SMOOTH = 3.      # 도. 판마다 실속각이 자리에 따라 다른 것 (유입·옆 흐름) 을 둘레 평균으로 흉내. 3판은 판 하나가 2도 사이에 한꺼번에 실속해 양력이 .97 -> .64 로 뚝 떨어짐
_D = np.linspace(-2., 2., 9); _G = np.exp(-_D**2/2); _G /= _G.sum()
def soft(x, y):      # 실속 근처부터만 (|받음각| 6도 아래는 그대로)
    w = float(np.clip((abs(x)-6)/4, 0, 1)); y0 = np.interp(x, AL2, y); return y0 if w == 0 or SMOOTH == 0 else y0*(1-w)+w*float(_G@np.interp(x+_D*SMOOTH, AL2, y))
SIDE = ((0, 10, 25, 45, 60, 90, 120, 150, 180), (0, 0, -.018, -.025, -.023, -.012, -.010, 0, 0), (0, 0, .055, .042, .025, .044, .065, .060, 0))      # psi, 롤, 피치: 받음각 0 전 기체 RANS (SA, 53만 마디) - 보정 없는 모델. 잔떨림을 줄여 손으로 고른 값이라 이 점들은 확인이 아님. 피치는 대부분 몸통 몫 (모델 몸통은 옆바람에 피치가 0)
PLATE = ((0, 10, 20, 28, 35, 42, 50, 60, 75, 90), (0, .42, .76, .95, 1.02, .95, 1.0, 1.07, 1.14, 1.17))      # 가로세로비 작은 평판 법선력 CN(바람과 판 사이 각). 90도 = Ortiz 2015, 20~42도 = 기체 RANS (psi 60·120·150) 에 맞춤. 낮은 가로세로비 판이 35도 근처에서 꼭대기인 것은 Torres-Mueller 와 같은 경향
def total(alpha, beta=0., V=19.17, om=(0, 0, 0), ail=0., ele=0., rud=0., parts=False, cfg=None, warm=None):
    """한 상태 -> dict(CX CY CZ (몸축) Cl Cm Cn, CL CD (바람축), parts)."""
    k = {**BASE, **{q: CAL[q] for q in ('kt', 'kd', 'clb', 'ka', 'ks')}, **(cfg or {})}; a, b = np.radians(alpha), np.radians(beta); U = V*np.array([np.cos(a)*np.cos(b), np.sin(b), np.sin(a)*np.cos(b)]); om = np.array(om, float); q0 = .5*RHO*V*V; P = {}
    def add(g, F, r, M=0.): f = P.setdefault(g, np.zeros(6)); f[:3] += F; f[3:] += np.cross(r, F)+M
    # 날개
    w = k.get('W', W); key = (k['n'], k['wash'], w.get('ct', w['c']))
    if key not in _L: _L[key] = LLT(w['b'], lambda y: w['c']+(w.get('ct', w['c'])-w['c'])*max(0, (y-w['yk'])/(w['b']/2-w['yk'])), lambda y: w['inc']+w['wash']*k['wash']*max(0, (y-w['yk'])/(w['b']/2-w['yk'])), k['n'])
    L = _L[key]; y = L.y; xq = w['xle']+.25*w['c']; r = np.stack([np.full_like(y, -(xq-CG[0])), y, np.full_like(y, -(w['z']+.006-CG[2]))], 1); u = U+np.cross(om, r); us = np.hypot(u[:, 0], u[:, 2]); uq = om[1]*W['c']/2; al = np.degrees(np.arctan2(u[:, 2]+uq*np.cos(a), u[:, 0]))      # 피치 돌 때 3/4 시위에서 본 각 (휨 효과)
    TB = wing_table(k['surf'], float(np.round(np.clip(V*w['c']/NU, 1.2e5, 4e5), -4))); hit = (np.abs(y) > AIL['y0']) & (np.abs(y) < AIL['y1']); de = np.where(hit, -np.sign(y)*ail, 0.); da = np.interp(de, AT, ATT[:, 0]); dcd = np.interp(de, AT, ATT[:, 1]); dcm = np.interp(de, AT, ATT[:, 2])
    tw = L.tw; av = al+tw; amax = np.abs(al).max(); bl = np.clip((np.abs(np.median(al)-1)-19)/9, 0, 1); f = lambda t: (lambda x: np.interp(x, AL2, TB[t])); vr = us/V
    cl = cd = cm = None
    if bl < 1:
        # 이웃 흔들림 막기: 실속 뒤는 cl 을 y 로 조금 고르게
        def clf(ae, y): return f(0)(ae+da)*vr
        s = L.solve(0., clf, da=al, x0=warm, it=250, rel=.35); ai = s['ai']/np.maximum(vr, .2); ae = av+da-ai; cl, cd, cm = f(0)(ae), f(1)(ae)+dcd, f(2)(ae)+dcm*np.clip(1-(np.abs(ae-4)-9)/10, .25, 1); ph = np.radians(np.degrees(np.arctan2(u[:, 2], u[:, 0]))-s['aT']/np.maximum(vr, .2))      # 힘 방향 = 양력선 자리 유효 바람 방향
        c1 = (cl*np.sin(ph)-cd*np.cos(ph), -cl*np.cos(ph)-cd*np.sin(ph)); cir = s['g']
    else: cir = None
    if bl > 0:      # 깊은 실속: 양력선 없이 유한 날개 평판 (90도 Cd 1.29 = Viterna AR 9.8)
        ae = (av+da*.6+180)%360-180; k9 = 1.29/1.8; w0 = np.clip((np.abs(ae)-15)/10, 0, 1); cl2, cd2, cm2 = f(0)(ae)*((1-w0)+w0*k9), f(1)(ae)*((1-w0)+w0*k9)+dcd, f(2)(ae)*((1-w0)+w0*k9); ph = np.radians(al); c2 = (cl2*np.sin(ph)-cd2*np.cos(ph), -cl2*np.cos(ph)-cd2*np.sin(ph))
        if cl is None: cx, cz, cmm = *c2, cm2
        else: cx, cz, cmm = c1[0]*(1-bl)+c2[0]*bl, c1[1]*(1-bl)+c2[1]*bl, cm*(1-bl)+cm2*bl
    else: cx, cz, cmm = *c1, cm
    dA = L.c*L.dy; qs = .5*RHO*us**2; F = np.stack([cx*qs*dA, 0*y, cz*qs*dA], 1); f6 = P.setdefault('날개', np.zeros(6)); f6[:3] += F.sum(0); f6[3:] += np.cross(r, F).sum(0); f6[4] += (cmm*qs*dA*L.c).sum()-np.pi/8*om[1]*W['c']/V*np.cos(a)**2*q0*S_*C_; f6[3] += k['clb']*np.sin(b)*np.cos(b)*np.cos(a)*abs(np.cos(a))*q0*S_*B_
    CLw = -(f6[2]*np.cos(a)-f6[0]*np.sin(a))/(q0*S_)
    # 꼬리: 판마다 띠 8개
    g = np.radians(T['G']); eps = (1. if abs(alpha) <= 60 else max(0., (90-abs(alpha))/30))*k['kd']*CLw/(1+(max(0, abs(alpha)-8)/18)**2); ue = U.copy(); er = np.radians(eps)      # 내리흐름 (도), 실속 뒤 줄어듦
    ue = np.array([U[0]*np.cos(er)+U[2]*np.sin(er), U[1], U[2]*np.cos(er)-U[0]*np.sin(er)]); ns = 8; sm = (np.arange(ns)+.5)/ns*T['s']; ds = T['s']/ns; Re = float(np.round(np.clip(V*T['c']/NU, 6e4, 5e5), -4)); ARt = 4.86
    lift = lambda x, t: soft(x, t[0]); t0 = tail_table(Re, 0.)
    for q in sm:
        has = q > T['s0']; st = {}
        for sd in (1, -1):
            rr = frd(T['xte']-.75*T['c'], sd*q*np.cos(g), T['z']+q*np.sin(g)); r3 = frd(T['xte']-.25*T['c'], sd*q*np.cos(g), T['z']+q*np.sin(g)); nu_ = np.array([0, -sd*np.sin(g), -np.cos(g)]); v = ue+np.cross(om, rr); vn = -v@nu_; vq = -(ue+np.cross(om, r3))@nu_; st[sd] = (rr, nu_, v, vn, np.degrees(np.arctan2(vq, v[0]))+k['tailinc'])
        ms, ma = (st[1][4]+st[-1][4])/2, (st[1][4]-st[-1][4])/2      # 좌우 같은 몫 / 반대 몫 (V 판끼리 서로 줄이는 정도가 다름, AVL 에 맞춤)
        for sd in (1, -1):
            rr, nu_, v, vn, an = st[sd]; dl = (ele-sd*rud) if has else 0.; t = tail_table(Re, dl); vx = v[0]; vt = np.hypot(vx, vn); lin = np.clip((abs(an)-12)/20, 0, 1); mix = lambda s_, a_: (s_*k['kt']+sd*a_*k['ka'])*(1-lin)+(s_+sd*a_)*lin
            ai = mix(ms, ma*(k['ks']*(1-lin)+lin)); c0 = lift(ai, t0)
            if dl: d_ = lift(ai, t)-c0; fr = ((ele*k['kt']-sd*rud*k['ka'])/dl)*(1-lin)+lin; c0 = c0+d_*fr
            cd_ = np.interp(ai, AL2, t[1])+(1-lin)*c0**2/(np.pi*ARt*.9)+.002; cm_ = np.interp(ai, AL2, t[2]); Q = .5*RHO*vt**2*T['c']*ds*.97; ea = (np.array([vx, 0, 0])-vn*nu_)/max(vt, 1e-9); th = np.arctan2(vn, vx); el = np.cos(th)*nu_+np.sin(th)*np.array([1., 0, 0])
            F = Q*(c0*el-cd_*ea)
            if lin > 0 and k.get('tail3d', 1):      # 떨어진 흐름: 판에 비스듬히 (날개 길이 방향 속도까지) 부는 바람. 법선력 = 전체 동압 x CN(바람과 판 사이 각). 옛 식은 수직 성분 제곱만 써서 옆바람 90도 (판과 42도) 에서 0.6배 (RANS 로 찾음)
                Vt = np.linalg.norm(v); sn = np.sin(np.arcsin(np.clip(vn/Vt, -1, 1))+np.radians(.35*dl)); cn3 = k.get('tailCN', 1.17)/1.17*np.sign(sn)*np.interp(np.degrees(np.arcsin(min(abs(sn), 1.))), PLATE[0], PLATE[1]); F3 = .5*RHO*Vt**2*T['c']*ds*(cn3*nu_-.02*np.sign(vx)*np.array([1., 0, 0])); w3 = lin; F = F*(1-w3)+F3*w3
            add('꼬리', F, rr, np.cross(nu_, np.array([1., 0, 0]))*(-cm_)*Q*T['c'])
    # 원통·몸통
    key = ('E',)+tuple(k[z] for z in ('legfair', 'legshade', 'motcd', 'joint'))
    if key not in _L: _L[key] = bluff(k)
    for e in _L[key]:
        v = U+np.cross(om, e['r']); s = np.linalg.norm(v)
        if 'box' in e: F = -.5*RHO*e['cd']*np.array([0, e['box'][1]*abs(v[1])*v[1], e['box'][0]*abs(v[2])*v[2]])*.75
        else: vp = v@e['e']; vn = v-vp*e['e']; F = -.5*RHO*(e['A']*e['cd']*np.linalg.norm(vn)*vn+e['ax']*(1.4 if v[0] < 0 else 1.)*abs(vp)*vp*e['e'])
        add(e['grp'], F, e['r'])
    F = np.array([-q0*np.cos(a)*abs(np.cos(a))*fus_ax(V, k['fus'])*(1.4 if np.cos(a) < 0 else 1.), 0, 0]); add('몸통·꼬리관', F, frd(.25, 0, .043))
    cb, nb = CAL.get('cma_body', .2)*k['kb'], CAL.get('cnb_body', -.01)*k['kb']; add('몸통·꼬리관', np.zeros(3), np.zeros(3), np.array([0, cb*np.sin(a)*np.cos(a)*np.cos(b)**2*q0*S_*C_, nb*np.sin(b)*np.cos(b)*np.cos(a)*abs(np.cos(a))*q0*S_*B_]))
    ux, uy = U[0]/V, U[1]/V; hu = float(np.hypot(ux, uy)); psi_ = float(np.degrees(np.arctan2(abs(uy), ux)))      # 옆바람 보정: psi (바람 방향) 에 따라 RANS - 모델 차이를 이음. 받음각이 크면 cos 로 줄임 (확인 안 됨)
    if abs(uy) > 1e-9 and k.get('side', 1.): z = k.get('side', 1.)*hu**2*q0*S_; add('옆바람 보정 (RANS)', np.zeros(3), np.zeros(3), z*np.array([np.sign(uy)*np.interp(psi_, SIDE[0], SIDE[1])*B_, np.interp(psi_, SIDE[0], SIDE[2])*C_, 0]))
    for sd in (1, -1):      # 멈춘 리프트 프롭 (propang 0 = 날이 앞뒤로 나란히, 1 = 가로로)
        for x in (-.194775, .600225):
            rr = frd(x, sd*.3525, .102); v = U+np.cross(om, rr); s = np.linalg.norm(v); pa = k['propang']; Ax, Ay = k['propA']*pa+k['propA0']*(1-pa), k['propA']*(1-pa)+k['propA0']*pa; add('멈춘 프롭', -.5*RHO*s*np.array([Ax*v[0], Ay*v[1], k['propN']*v[2]]), rr)
    rr = frd(-.095, 0, .0431); v = U+np.cross(om, rr); add('앞 프롭 (옆힘만)', -.5*RHO*V*k['propCN']*.0507*np.array([0, v[1], v[2]]), rr)      # 프롭 원판 법선력 기울기 0.3/rad (Raymer/aero_np 와 같은 값, 추정)
    add('기타 (피토·틈·혼·간섭)', np.array([-q0*k['misc']*np.cos(a)*abs(np.cos(b)), 0, 0]), frd(.25, 0, .07))
    if k.get('extra'): k['extra'](add, U, om, V, k)
    t = sum(P.values()); nd = np.array([S_, S_, S_, S_*B_, S_*C_, S_*B_])*q0; c = t/nd; o = dict(zip(('CX', 'CY', 'CZ', 'Cl', 'Cm', 'Cn'), map(float, c))); wa = lambda c: (float(-c[2]*np.cos(a)+c[0]*np.sin(a)), float(-(c[0]*np.cos(a)*np.cos(b)+c[1]*np.sin(b)+c[2]*np.sin(a)*np.cos(b)))); o['CL'], o['CD'] = wa(c); o['eps'] = float(eps); o['g'] = cir
    if parts: o['mom'] = {n: (v[3:]/nd[3:]).tolist() for n, v in P.items()}; o['parts'] = {n: dict(zip(('CL', 'CD', 'Cm'), (*wa(v/nd), float(v[4]/nd[4])))) for n, v in P.items()}
    if cir is not None and parts: o['cl_strip'] = cl.tolist(); o['y'] = y.tolist()
    return o
def fd(alpha, V=19.17, cfg=None, **base):      # 안정 미계수 (rad 당, 무차원 각속도 pb/2V, qc/2V, rb/2V)
    d = {}; f = lambda **k: total(k.pop('alpha', alpha), V=V, cfg=cfg, **{**base, **k})
    a = f(alpha=alpha+.5); b = f(alpha=alpha-.5); d.update({n+'a': (a[n]-b[n])/np.radians(1) for n in ('CL', 'CD', 'Cm')}); a, b = f(beta=1.), f(beta=-1.); d.update({n+'b': (a[n]-b[n])/np.radians(2) for n in ('CY', 'Cl', 'Cn')})
    p, q = .02*2*V/B_, .01*2*V/C_
    for n, om, h, out in (('p', (p, 0, 0), .02, ('CY', 'Cl', 'Cn')), ('r', (0, 0, p), .02, ('CY', 'Cl', 'Cn')), ('q', (0, q, 0), .01, ('CL', 'Cm'))): a, b = f(om=om), f(om=tuple(-v for v in om)); d.update({m+n: (a[m]-b[m])/2/h for m in out})
    for n, out in (('ail', ('CY', 'Cl', 'Cn')), ('rud', ('CY', 'Cl', 'Cn')), ('ele', ('CL', 'Cm'))): a, b = f(**{n: 5.}), f(**{n: -5.}); d.update({m+'_'+n: (a[m]-b[m])/10 for m in out})
    return {k: float(v) for k, v in d.items()}
