"""형상 최적화 모델 (계산, 실측 아님). 공력 = 날개는 aerolib 양력선 + UIUC 풍동 SD7062, 날개 아닌 항력은 aero_model_r4 를 지금 기체에서 부위별로 읽어 씀.
무게 = 실제 부품표 (inputs/mass_items.json) 에서 길이·둘레·넓이 비례. 단위 m, kg, N (자리는 페이지 mm). python shape.py -> 맞춤 확인 (results/calib.json)"""
import sys, os, json, pathlib, functools, numpy as np
H = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(H.parent/'aero')); (H/'results').mkdir(exist_ok=True); (H/'fig').mkdir(exist_ok=True)
import aerolib as al
al.DL = pathlib.Path(os.environ.get('UIUC_DL', H.parents[2]/'vtol-design-lab-aero/study/aero/_dl'))      # UIUC 자료 (git 밖)
import aero_model_r4 as am
RHO, NU, G = al.RHO, al.NU, al.G; C0, B0, S0, YK, XSP = .204, 2., .408, .40875, 182.56
# ------------------------------------------------------------ 날개 단면 (풍동): r4 와 같은 식 + Re 10만 줄 더함 (시위를 줄일 때 필요)
A2 = np.arange(-30, 60.1, .5)
@functools.lru_cache(None)
def foil(surf, k):
    def g(clean):
        q = al.polar_exp(clean)[k]; q = q[np.argsort(q[:, 0])]; q = q[:np.argmax(q[:, 1])+1] if clean else q; e = al.extend90(q[:, 0], q[:, 1], q[:, 2], 0, 1.8); return np.array([np.interp(A2, e[:, 0], e[:, j]) for j in (1, 2)])
    return (1-surf)*g(True)+surf*g(False)
KS = (100000, 200000, 300000, 400000)
def strips(surf, Re):      # 자리마다 레이놀즈 수가 다름 -> 자리마다 표
    x = np.interp(np.log(np.clip(Re, 1e5, 4e5)), np.log(KS), range(4)); i = np.minimum(x.astype(int), 2); f = (x-i)[:, None]; T = np.array([foil(surf, k) for k in KS]); return T[i, 0]*(1-f)+T[i+1, 0]*f, T[i, 1]*(1-f)+T[i+1, 1]*f
def cof(b, c, lam): return lambda y: c*(1-(1-lam)*max(0, (y-YK)/(b/2-YK)))
VS = (14.5, 18., 23.); AR_ = np.arange(-3., 18.1, .75); SF = (0., .5, 1.)
def wing(b, c, lam=1.):
    """받음각 (뿌리 시위) 을 훑어 CL, 단면 저항, 유도 저항. 비틀림은 지금과 같이 y .409 부터 끝까지 -2도."""
    L = al.LLT(b, cof(b, c, lam), lambda y: -2*max(0, (y-YK)/(b/2-YK)), 60); O = np.zeros((len(VS), len(SF), len(AR_), 3)); k = np.arange(60)
    for iv, V in enumerate(VS):
        for s, sf in enumerate(SF):
            T, D = strips(sf, V*L.c/NU); g = None
            def look(M, ae): z = np.clip((ae+30)/.5, 0, len(A2)-1.001); i = z.astype(int); f = z-i; return M[k, i]*(1-f)+M[k, i+1]*f
            for j, a in enumerate(AR_):
                r = L.solve(a, lambda ae, y: look(T, ae), x0=g, it=300, rel=.35); g = r['g']; O[iv, s, j] = r['CL'], float((look(D, r['ae'])*r['w']).sum()), r['CDi']
    return dict(b=b, c=c, lam=lam, S=L.S, O=O, mac=float((L.c**2*L.dy).sum()/L.S))
# ------------------------------------------------------------ 날개 아닌 것: r4 부위별 (항력넓이, 양력넓이, 피치 모멘트 부피), 지금 무게중심 기준
AB = np.arange(-6., 14.1, 1.); GR = ('다리', '리프트 모터', '붐·관절·허브', '몸통·꼬리관', '멈춘 프롭', '앞 프롭 (옆힘만)', '기타 (피토·틈·혼·간섭)')
def others():
    f = H/'results/others.json'
    if f.exists(): q = json.loads(f.read_text(encoding='utf8')); return np.array(q['T']), np.array(q['joint'])
    g = lambda V, cfg=None: np.array([[[(lambda p: (p['CD']*S0, p['CL']*S0, p['Cm']*S0*C0))(r['parts'][n]) for n in GR] for r in [am.total(a, V=V, parts=True, cfg=cfg)]][0] for a in AB])
    T = np.array([g(V) for V in VS]); J = g(18., dict(joint=1.5))[:, 2, 0]-T[1][:, 2, 0]; f.write_text(json.dumps(dict(T=T.tolist(), joint=(J/.5).tolist())), encoding='utf8'); return T, J/.5
OT, OJ = others()
NOM = dict(surf=.5, leg=1., mot=1., joint=1., prop=1., fus=1., misc=1., ind=1., clm=1., wm=1., eta=.55, hov=1., bat=1.)
# ------------------------------------------------------------ 무게
IT = json.loads((H.parent/'flight/inputs/mass_items.json').read_text(encoding='utf8'))['items']; NOSE = 63.75
import re
TUBE = lambda D, d, L: np.pi/4*(D*D-d*d)*L*1.55e-3      # g, L mm
OUT = {(12, 10): 85.0, (14, 12): 122.1, (16, 14): 166.2, (18, 16): 217.0}      # 바깥 관 -> 이음 Al 봉 2개 무게 (봉 지름 = 관 속지름, 200 mm)
INN = {'지금': (0, 1., 14.), '+Ø14/10×240': (27.3, 2.03/1.64, 10.), '속관 Ø18/10': (60.3, 2.04/1.64, 10.)}      # 가운데 스파 보강: 더하는 g, 착지 안전율 배 (spar_options.json 곧은 착지), 속관 안지름
def lin(r): return .259*r+.245*r*r      # g/mm: 0.5 mm 벽 둘레 + 5 % 자이로이드 넓이 (r = 시위/204). 나머지 = 시위와 무관 (관 둘레·주머니)
def mass(g):
    """g: b c lam At(꼬리 넓이) dl(꼬리 뒤로 mm) dboom(뒤 붐 늘림 mm) out inn wm legcut dy(붐 간격 +mm). -> 부품 목록 (이름, g, 코끝 x, y m)"""
    h = g['b']*500; r = g['c']/C0; rk = lambda y: cof(g['b'], g['c'], g['lam'])(y/1000)/C0; M = []; yo = np.linspace(369.3, h, 201); ym = (yo[1:]+yo[:-1])/2; dy = np.diff(yo); ro = np.array([rk(v) for v in ym])
    W = [q for q in IT if re.match(r'출력 (날개 [345] ×2|에일러론 ×2)', q['n'])]; w0 = sum(q['m'] for q in W)/2/(1000-369.3); x0 = sum(q['m']*q['x'] for q in W)/sum(q['m'] for q in W); k = w0-lin(1.); dens = lin(ro)+k; mo = dens*dy
    ex = 1+(g.get('wm', 1.)-1); base = w0*(1000-369.3); mout = mo.sum(); scale = (base+(mout-base)*ex)/mout if mout else 1; xs = XSP+NOSE; tr = g.get('dboom', 0.); at = g['At']/.0952; cb = max(ro.min(), .3)
    M.append(('날개 바깥 출력', 2*mout*scale, xs+(x0-xs)*float((mo*ro).sum()/mout), float((mo*ym).sum()/mout)/1e3))
    for q in IT:
        n, m, x, y = q['n'], q['m'], q['x'], 0.
        if q in W: continue
        w = re.match(r'출력 날개 ([12]) ×2', n)
        if w: L = {1: 152.5, 2: 175.8}[int(w[1])]; m = m+2*L*(lin(r)-lin(1.)); x = xs+(x-xs)*r; y = {1: .117, 2: .281}[int(w[1])]
        elif '날개 바깥 스파' in n: L = 496/591.25*(h-408.75); m = 2*TUBE(*g['out'], L); y = (408.75+L/2)/1e3
        elif '알루미늄 봉' in n: m = OUT[g['out']]; y = .405
        elif '에일러론 서보' in n: y = .586*h/1000
        elif '무게추' in n: m = g.get('bal', 150.); y = .3525
        elif '안쪽 스파 Ø20' in n: y = .2
        elif '속 보강관 Ø18' in n: m += INN[g['inn']][0]; y = .12
        elif re.search('V 꼬리 고정판|러더베이터|V 판 카본관|힌지 봉', n): m *= at; x += g['dl']; y = .13
        elif '꼬리관 Ø22' in n: m *= (428+g['dl'])/428; x += g['dl']/2
        elif re.search('V 꼬리|V 판|꼬리 서보', n) and '연장' not in n: x += g['dl']
        elif '붐 카본관' in n: m += .2338*tr; x += tr/2*.3; y = .3525
        elif '출력 붐 허브' in n: m *= .4+.6*r; x = xs+(x-xs)*r; y = .3525
        elif re.search(r'리프트 (모터|프롭)|모터 받침 \(붐', n): x += tr if '뒤' in n else 0; y = .3525
        elif re.search('붐|관절|모터선|리프트 ESC', n): y = .3525
        elif '다리' in n and '틀' in n and '카본관' in n: m -= 2*2*TUBE(14, 12, g.get('legcut', 0.))/2
        if y == .3525 and g.get('dy'): y += g['dy']/1e3
        M.append((n, m, x, y))
    return M
def tot(M): m = np.array([q[1] for q in M]); x = np.array([q[2] for q in M]); return float(m.sum())/1e3, float((m*x).sum()/m.sum())
# ------------------------------------------------------------ 안정
AW0 = 4.754; helm = lambda A: 2*np.pi*A/(2+np.sqrt(A*A+4))
def stab(g):
    S = g['S']; A = g['b']**2/S; aw = AW0*helm(A)/helm(B0/C0); de = .267*(aw/A)/(AW0/(B0/C0)); xt = 990+g['dl']-105.; at = .5603*(g['At']*np.cos(np.radians(g['Gam'])))/(.0952*np.cos(np.radians(42)))*S0/S*(1-de); mean = S/g['b']
    xw = XSP+.0738*mean*1e3; xn = (aw*xw+at*xt)/(aw+at)-6.7*(S0*5.165)/(S*(aw+at)); lt = (xt-(xn-.144*g['mac']*1e3))/1e3
    return dict(NP=xn+NOSE, lt=lt, Vh=g['At']*np.cos(np.radians(g['Gam']))*.6823/.6823*lt/(S*g['mac']), Vv=g['At']*np.sin(np.radians(g['Gam']))*lt/(S*g['b']))
def cnb(g, s): return .105*s['Vv']/.0540-.0093*(S0*B0)/(g['S']*g['b'])
def tail(g, rule):      # 'A' 지금 부피비 / 'B' 지금 꼬리 그대로 / ('A', kh, kv) 배율
    g = dict(g, At=.0952, Gam=42.); 
    if rule == 'B': return g
    kh, kv = (rule[1], rule[2]) if isinstance(rule, tuple) else (1., 1.); s0 = BASEV
    for _ in range(12): s = stab(g); h = g['At']*np.cos(np.radians(g['Gam']))*kh*s0['Vh']/s['Vh']; v = g['At']*np.sin(np.radians(g['Gam']))*kv*s0['Vv']/s['Vv']; g.update(At=float(np.hypot(h, v)), Gam=float(np.degrees(np.arctan2(v, h))))
    return g
_b = dict(b=B0, c=C0, lam=1., S=S0, mac=C0, dl=0., At=.0952, Gam=42.); BASEV = stab(_b)
# ------------------------------------------------------------ 호버 (제조사 표, 앞뒤 나눠서)
R18 = np.array(json.loads((H.parent/'flight/inputs/mn501s_kv360_p18x61.json').read_text(encoding='utf8'))['rows'], float)
def hoverW(m, xcg, tr=0.): xf, xr = -131., 664.+tr; f = (xr-xcg)/(xr-xf); return sum(2*np.interp(t, R18[:, 2], R18[:, 4]*24.) for t in (f*m*500, (1-f)*m*500))/.95
# ------------------------------------------------------------ 구조
I_ = lambda D, d=0.: np.pi/64*(D**4-d**4)
def spar(g, kg, n=3.8):      # spar_2m.calc 와 같은 하중 (Schrenk, 날개 무게 안 덜어 줌), 테이퍼·속관 더함
    h = g['b']*500; y = np.linspace(0, h, 2001); dy = y[1]; cc = np.array([cof(g['b'], g['c'], g['lam'])(v/1e3) for v in y]); l = .5*(cc/(cc.sum()*dy)+4/np.pi/h*np.sqrt(np.clip(1-(y/h)**2, 0, 1))); l /= l.sum()*dy; q = kg*G*n/2*l
    s1 = np.cumsum(q[::-1])[::-1]*dy; M = np.cumsum(s1[::-1])[::-1]*dy/1e3; m = lambda v: float(np.interp(v, y, M)); D, d = g['out']; di = INN[g['inn']][2]; Iin = I_(20, 18)+(I_(17.75, 14) if g['inn'] != '속관 Ø18/10' else I_(17.75, 10)); yo = 408.75+496/591.25*(h-408.75)
    EI = np.where(y < 250, 70e3*Iin, np.where(y < 405, 70e3*I_(20, 18), np.where(y < yo, 70e3*I_(D, d), 3000*9000.*cc/C0*(cc/C0)**2))); k_ = M*1e3/EI; th = np.cumsum(k_)*dy; w = np.cumsum(th)*dy
    return dict(안쪽=max(m(52.5)*1e4/Iin, m(250)*1e4/I_(20, 18)), 바깥=m(409)*1e3*D/2/I_(D, d), 처짐=float(w[-1]), 뿌리Nm=m(52.5))
def outboard(M, y0=.045): return sum(q[1]/2*max(0, q[3]-y0) for q in M)
# ------------------------------------------------------------ 순항
def aero_at(g, m, xcg, V, p, dCdA=0.):
    """수평 비행 저항 (N). p = NOM 꼴. 꼬리 힘은 무게중심에 대한 모멘트 균형."""
    O = g['O']; q = .5*RHO*V*V; W = m*G; S = g['S']; s = p['surf']; wq = np.array([(s-.5)*(s-1)*2, s*(1-s)*4, s*(s-.5)*2]); t = np.interp(V, VS, range(3)); i = min(int(t), 1); T = np.tensordot(wq, O[i]*(1-t+i)+O[i+1]*(t-i), 1)
    j = int(np.argmax(T[:, 0]))+1; CLt, A = T[:j, 0], AR_[:j]; inc = g.get('inc', 2.); Oth = OT[i]*(1-t+i)+OT[i+1]*(t-i); fac = np.array([p['leg']*g.get('legk', 1.), p['mot'], 1., p['fus'], p['prop']*g.get('propk', 1.), 1., p['misc']])
    xw = XSP+.0738*S/g['b']*1e3+NOSE; lw = (xcg-xw)/1e3; xt = 990+g['dl']-105.+NOSE; lt = (xt-xcg)/1e3; Lt = 0.; D = q*S*.13; cz = np.cos(np.radians(g['Gam']))
    for _ in range(6):
        CL = (W-Lt)/(q*S); a = float(np.interp(CL, CLt, A)) if CL < CLt[-1] else np.nan
        if a != a: return np.nan, np.nan, np.nan
        ab = a-inc; o = np.array([[np.interp(ab, AB, Oth[:, k, n]) for n in range(3)] for k in range(len(GR))])*fac[:, None]; dj = (p['joint']-1)*np.interp(ab, AB, OJ)
        cda = o[:, 0].sum()+dj+dCdA+g.get('dboom', 0.)*1e-3*np.pi*.025*2*.0055; Lo = o[:, 1].sum()*q; Mo = o[:, 2].sum()*q
        Mw = q*S*g['mac']*(-.0966)+(W-Lt-Lo)*lw; Lt_ = (Mw+Mo+D*.0143)/lt; Lt = .5*Lt+.5*Lt_; ct = (Lt)/(q*g['At']*cz)
        cdt = .0118+.073*ct*ct+.012*abs(ct); cw = np.interp((W-Lt-Lo)/(q*S), CLt, T[:j, 1]), np.interp((W-Lt-Lo)/(q*S), CLt, T[:j, 2])*p['ind']; D = q*(S*(cw[0]+cw[1])+cda+g['At']*cdt)
    return D, ab, Lt
def stall(g, m, xcg, p):
    s = p['surf']; wq = np.array([(s-.5)*(s-1)*2, s*(1-s)*4, s*(s-.5)*2]); CL = float((np.tensordot(wq, g['O'][0], 1)[:, 0]).max())*p['clm']*KCL; xw = XSP+.0738*S_b(g)+NOSE; xt = 885+g['dl']+NOSE
    Lt = CL*((xcg-xw))/(xt-xcg)+(-.0966)*g['mac']*1e3/(xt-xcg); return float(np.sqrt(2*m*G/(RHO*g['S']*(CL+Lt)))*3.6), CL+Lt
S_b = lambda g: g['S']/g['b']*1e3
KCL = 1.
def mission(g, m, xcg, p, Vfix=None, wind=0.):
    Ph = hoverW(m, xcg, g.get('dboom', 0.))*p['hov']; Vs, clm = stall(g, m, xcg, p); E = 5.*22.2*.8*p['bat']; aux = 0.
    def one(V): D, ab, Lt = aero_at(g, m, xcg, V, p); return D, D*V/p['eta'], ab
    if Vfix: V = Vfix/3.6
    else:
        vv = np.arange(1.2*Vs/3.6, 27, .4); r = [one(v)[1]/(v-wind) for v in vv]; V = float(vv[int(np.nanargmin(r))])
    D, P, ab = one(V); Eh = (Ph*(1.1*30+15+15+45)+P*15)/3600; t = (E-Eh)/P*3600
    return dict(V=V*3.6, D=D, P=P, ab=ab, LD=m*G/D, Vs=Vs, CLmax=clm, Ph=Ph, 호버분=E/Ph*60, 순항분=t/60, km=t*(V-wind)/1e3, 임무분=(t+105)/60, 호버몫=Eh/E)
PAY = 324.; XPAY = 202.5+NOSE
def build(b, c, lam=1., rule='A', out=(14, 12), inn='지금', W=None, **k):
    w = W or wing_c(b, c, lam); g = {**w, **k}; g['dl'] = k.get('dl', 0.); g['out'] = out; g['inn'] = inn; te = XSP+.8238*c*1e3; g['dboom'] = max(0., te+10-371.6)+k.get('dboomx', 0.); g['dl'] += g['dboom']; g = tail(g, rule); s = stab(g); tgt = s['NP']-.144*g['mac']*1e3-SMB
    lo = mass(dict(g, bal=0.)); m0, x0 = tot(lo); bal = max(0., m0*1e3*(x0-tgt)/(tgt+150)); g['bal'] = bal; M = mass(g); m, x = tot(M); g.update(M=M, m=m, xcg=x, mp=m+PAY/1e3, xp=(m*x+PAY/1e3*XPAY)/(m+PAY/1e3), st=s, Cnb=cnb(g, s)); return g
SMB = 0.
@functools.lru_cache(None)
def wing_c(b, c, lam): return cached(b, c, lam)
def cached(b, c, lam):
    f = H/f'results/_w/{b:.3f}_{c:.3f}_{lam:.2f}.npz'
    if f.exists(): z = np.load(f); return dict(b=b, c=c, lam=lam, S=float(z['S']), mac=float(z['mac']), O=z['O'])
    f.parent.mkdir(exist_ok=True); w = wing(b, c, lam); np.savez(f, S=w['S'], mac=w['mac'], O=w['O']); return w
# 맞춤 상수 (지금 기체): 무게추 150 g 이 되게, 실속 양력이 r4 (1.302) 와 같게
g0 = build(B0, C0); _t = tot(mass(dict(g0, bal=150.)))[1]; SMB = g0['st']['NP']-.144*204-_t; g0 = build(B0, C0); KCL = 1.; _c = stall(g0, 6.938, 279.8, NOM)[1]; KCL = 1+(1.302-_c)/_c*1.0
for _ in range(4): KCL *= 1.302/stall(g0, 6.938, 279.8, NOM)[1]
if __name__ == '__main__':
    import time; from datetime import datetime
    R = dict(made=datetime.now().isoformat(timespec='seconds')); print('KCL', KCL, 'SMB', SMB, 'bal', g0['bal'], 'm', g0['m'], g0['xcg'], g0['st'], 'Cnb', g0['Cnb'])
    D = aero_at(g0, 6.938, 279.8, 69/3.6, NOM)[0]; Ph = hoverW(g0['m'], g0['xcg'])
    R['지금'] = {k: dict(모델=float(a), 알려진값=v, 차이pct=100*(a/v-1)) for k, a, v in (('무게 kg', g0['m'], 6.948), ('저항 69 km/h N', D, 12.13), ('L/D', 6.938*G/D, 5.55), ('순항 W', D*69/3.6/.55, 423), ('호버 분', 5*22.2*.8/Ph*60, 5.69), ('실속 km/h', stall(g0, 6.938, 279.8, NOM)[0], 52.06), ('중립점 mm', g0['st']['NP'], 309.24), ('Vh', g0['st']['Vh'], .580), ('Vv', g0['st']['Vv'], .0533))}
    [print(k, {a: round(b, 4) for a, b in v.items()}) for k, v in R['지금'].items()]
    b4 = {55: 9.936, 60: 10.397, 65: 11.275, 72: 12.854, 80: 15.072, 90: 18.384}; R['속도별 저항'] = {v: [aero_at(g0, 6.938, 279.8, v/3.6, NOM)[0], q] for v, q in b4.items()}; print({v: [round(q[0], 2), q[1], f'{100*(q[0]/q[1]-1):.1f}%'] for v, q in R['속도별 저항'].items()})
    (H/'results/calib.json').write_text(json.dumps(R, ensure_ascii=False, indent=1), encoding='utf8')
    t = time.time(); [aero_at(g0, 6.938, 279.8, 18, NOM) for _ in range(50)]; print('ms', (time.time()-t)*20); print(mission(g0, g0['mp'], g0['xp'], NOM)); print(mission(g0, g0['mp'], g0['xp'], NOM, 69)); print(spar(g0, 6.45), spar(g0, g0['mp']))
