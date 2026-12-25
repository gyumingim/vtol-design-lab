"""8단계: 익형만 바꾼 전 기체 비교 (SD7062 지금 / SG6043 / SD7037). 단면 = UIUC 풍동 (매끈·거친 띠), 날개 = 양력선, 꼬리·다리·몸통은 그대로. 무게·시위·붙임각 같음. 끼움 치수는 make_v3 가 뽑은 실제 날개 STL 과 비교.
python s8_foil_ac.py -> results/s8_foil_ac.json"""
from s4_baseline import *; import aero_model as am
def P(n, v): p = uiuc(n+'.DRG', v); return {k: q[np.argsort(q[:, 0])] for k, q in p.items()}
def mid(A, B, w):      # 두 레이놀즈 수 사이를 같은 받음각에서 이음 (양쪽 다 잰 범위만)
    a = np.arange(max(A[0, 0], B[0, 0]), min(A[-1, 0], B[-1, 0])+.01, .5); return np.column_stack([a]+[np.interp(a, A[:, 0], A[:, j])*(1-w)+np.interp(a, B[:, 0], B[:, j])*w for j in (1, 2)])
g, gt, d, dt = P('SG6043', 3), P('SG6043T', 3), P('SD7037B', 1), P('SD7037BT', 3)
gt[200000] = mid(gt[100000], gt[300000], np.log(2)/np.log(3)); gt[400000] = mid(gt[300000], gt[500000], np.log(4/3)/np.log(5/3)); d[400000] = d[300000]; dt[400000] = dt[300000]
PE = {'SD7062 (지금)': (polar_exp(True), polar_exp(False), FOIL), 'SG6043': (g, gt, asb.Airfoil('sg6043').coordinates), 'SD7037': (d, dt, asb.Airfoil('sd7037').coordinates)}
def use(n): c, r, X = PE[n]; am.polar_exp = lambda clean=True: c if clean else r; am.FOIL = np.array(X); am.wing_table.cache_clear(); am._L.clear(); am.ATT[:] = [am.tau(x, AIL['h']) if x else (0., 0., 0.) for x in am.AT]
def th(X):
    X = np.array(X); i = int(np.argmin(X[:, 0])); u, l = X[:i+1][::-1], X[i:]; f = lambda x: float((np.interp(x, u[:, 0], u[:, 1])-np.interp(x, l[:, 0], l[:, 1]))*W['c']*1e3); xs = np.linspace(.01, .99, 197); j = int(np.argmax([f(x) for x in xs])); x_ = lambda mm: (mm-146.625)/204; return dict(최대_mm=f(xs[j]), 최대자리_시위=float(xs[j]), 스파자리_mm=f(x_(182.56)), 서보앞_mm=f(x_(240.37)), 서보뒤_mm=f(x_(265.37)))
FIT = {n: th(v[2]) for n, v in PE.items()}
for n, t in FIT.items(): t.update(안쪽스파구멍20_4_남는벽_한쪽=(t['스파자리_mm']-20.4)/2, 바깥스파구멍14_4_남는벽_한쪽=(t['스파자리_mm']-14.4)/2, 가장두꺼운곳으로옮겨도_안쪽=(t['최대_mm']-20.4)/2, 서보13_남는두께_뒤끝=t['서보뒤_mm']-13.0); print(n, {k: round(v, 2) for k, v in t.items()})
if __name__ == '__main__':
    R = []; MC = {}; q = .5*RHO*(69/3.6)**2*S_; U = np.random.default_rng(8).uniform; DR = [dict(surf=U(0, 1), legfair=U(.7, 1.2), motcd=U(.5, .95), joint=U(.6, 1.5), propang=U(0, 1), propA=U(.0017, .0054), misc=U(.0005, .0025), fus=U(.85, 1.4), kt=CAL['kt']*U(.85, 1.12), kd=CAL['kd']*U(.75, 1.2), kb=U(.7, 1.8), ka=CAL['ka']*U(.8, 1.1)) for _ in range(40)]
    for n in PE:
        use(n)
        for sn, sf in (('매끈', 0.), ('가운데', .5), ('거침', 1.)):
            c = dict(surf=sf); s = summary(c); t = trim(69/3.6, c); D = t['CD']*q; R.append(dict(익형=n, 겉면=sn, 실속kmh=s['실속kmh'], CLmax=s['CLmax'], 실속받음각=s['실속받음각'], 저항N=D, 전기W=D*69/3.6/ETA, 받음각=t['a'], 승강타=t['ele'], 정적여유pct=s['정적여유pct'], 풀림=t['ok'])); print({k: (round(float(v), 2) if not isinstance(v, (str, bool)) else v) for k, v in R[-1].items()}, flush=True)
        MC[n] = [(lambda s, t: (s['실속kmh'], t['CD']*q, s['정적여유pct']))(summary(c), trim(69/3.6, c)) for c in DR]
    A = np.array(MC['SD7062 (지금)']); V = {}
    for n in ('SG6043', 'SD7037'): B = np.array(MC[n])-A; V[n] = {k: [float(x) for x in np.percentile(B[:, i], (5, 50, 95))] for i, k in enumerate(('실속차이_kmh', '저항차이_N', '정적여유차이_pct'))}; print(n, '- 지금', {k: np.round(v, 2).tolist() for k, v in V[n].items()})
    save('s8_foil_ac.json', dict(stamp(방법='단면 UIUC 풍동 + 양력선 (aero_model 3판 식), 무게 6.938 kg·시위 204·붙임각 2/0 도 같음. SG6043 거침 Re 20만·40만과 SD7037 Re 40만은 이웃 레이놀즈 수로 채움. Cm 은 NeuralFoil -0.008', 스파='안쪽 Ø20 (구멍 20.4), 바깥 Ø14 (14.4), 중심 x 182.56 = 시위 17.6 %. 서보 주머니 13 mm, x 240~265'), 끼움=FIT, 표=R, 차이_5_50_95=V, 몬테카를로='같은 추정값 40벌을 세 익형에 똑같이 넣고 뺀 차이. 단면 풍동값 자체의 오차와 Cm 오차는 안 들어감'))
