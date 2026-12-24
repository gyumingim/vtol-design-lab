"""앞 프롭 대안: 같은 저항을 이기는 데 드는 듀티·전기·최고 속도. 프롭 = UIUC 풍동 (inputs/props_alt, https://m-selig.ae.illinois.edu/props/propDB.html), 모터 = AT3520 KV550 (31 mOhm, 무부하 1.1 A @10 V, T-Motor 표). python props_alt.py -> results/props_alt.json"""
import pin, re, datetime; from sim import *; from scipy.optimize import brentq; from cruise import trim
KE = 60/(2*np.pi*550); RM = .036; I0 = 1.5      # 31 mOhm + 변속기·선 5 mOhm [추정], 무부하 전류는 23 V 로 늘려 [추정]
def tab(n):      # 회전수가 가장 높은 두 묶음 + 정지 값
    rd = lambda f: np.array([[float(v) for v in l.split()] for l in f.read_text().splitlines()[1:] if l.strip()]); fs = [f for f in sorted((H/'inputs/props_alt').glob(n+'_*.txt')) if 'static' not in f.name]; q = [(rd(f), int(re.search(r'_(\d{4})\.txt', f.name)[1])) for f in fs]; q.sort(key=lambda z: -z[1]); s = rd(next((H/'inputs/props_alt').glob(n+'_static*.txt')))
    top = q[0][1]; A = np.concatenate([a for a, r in q if r > top-1200]); A = A[np.argsort(A[:, 0])]; J = np.unique(np.round(A[:, 0], 2)); f = lambda c: np.array([A[np.abs(A[:, 0]-j) < .03, c].mean() for j in J]); return np.r_[0, J], np.r_[s[-1, 1], f(1)], np.r_[s[-1, 2], f(2)], top
def base(): t = prop_table(); return t[0], t[1], t[2], 6531
def need(P, V): t = trim(P, V); n = t['앞프롭rpm']/60; return float(np.interp(V/(n*.254), P.ftab[0], P.ftab[1])*P.rho*n*n*.254**4), t
def at(tb, D, V, T, Vb=23.):
    J, CT, CP, _ = tb; f = lambda n: np.interp(V/(n*D), J, CT)*1.225*n*n*D**4-T; n = brentq(f, max(V/(J[-1]*D), 20), 400); Q = np.interp(V/(n*D), J, CP)*1.225*n*n*D**5/2/np.pi; I = Q/KE+I0; du = (n*2*np.pi*KE+I*RM)/Vb; return dict(rpm=round(n*60), J=round(V/n/D, 2), 듀티=round(float(du), 3), 모터A=round(float(I), 1), 전기W=round(float(du*Vb*I*1.05)), 효율=round(float(T*V/(Q*2*np.pi*n)), 3))
def full(tb, D, V, Vb=23.):
    J, CT, CP, _ = tb; f = lambda n: (n*2*np.pi*KE+(np.interp(V/(n*D), J, CP)*1.225*n*n*D**5/2/np.pi/KE+I0)*RM)-Vb; n = brentq(f, 20, 400); I = np.interp(V/(n*D), J, CP)*1.225*n*n*D**5/2/np.pi/KE+I0; return float(np.interp(V/(n*D), J, CT)*1.225*n*n*D**4), float(I), n*60
if __name__ == '__main__':
    P = plant = build(aero=load_aero()); R = {}; NM = {'APC E 10x7 (지금)': (base(), 10), 'APC Sport 10x7': (tab('apcsp_10x7'), 10), 'APC Sport 10x8': (tab('apcsp_10x8'), 10), 'APC Sport 10x9': (tab('apcsp_10x9'), 10), 'APC Sport 10x10': (tab('apcsp_10x10'), 10), 'Aeronaut 접이 10x8': (tab('ancf_10x8'), 10), 'APC E 11x7': (tab('apce_11x7'), 11), 'APC E 11x8': (tab('apce_11x8'), 11)}; Vs = np.arange(60, 121, 2)/3.6; Ts = [need(P, v)[0] for v in Vs]
    for n, (tb, d) in NM.items():
        D = d*.0254; g = [a for v, a in zip(Vs, [full(tb, D, v) for v in Vs])]; ok = [v*3.6 for v, a, t in zip(Vs, g, Ts) if a[0] >= t and a[1] <= 50]; lo = 168.85-d*12.7
        R[n] = dict(순항70=at(tb, D, 70/3.6, float(np.interp(70/3.6, Vs, Ts))), 최고kmh_23V=round(max(ok)), 최고kmh_21V6=round(max([v*3.6 for v, t in zip(Vs, Ts) if full(tb, D, v, 21.6)[0] >= t])), 최대추력50kmh_N=round(full(tb, D, 50/3.6)[0], 1), 그때A=round(full(tb, D, 50/3.6)[1], 1), 정지추력N=round(full(tb, D, .5)[0], 1), 정지A=round(full(tb, D, .5)[1], 1), 땅여유mm=round(lo, 1), 다리다눌림=round(lo-25, 1), 풍동최고rpm=tb[3]); print(n, R[n], flush=True)
    q = dict(표='13x6.5, 40 %: 22.49 V, 4.96 A, 111.6 W, 4834 rpm, 0.162 N·m, 912 g', 계산듀티=round((4834*2*np.pi/60*KE+(.162/KE+I0)*RM)/22.49, 3)); print(q)
    (H/'results/props_alt.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 공력=load_aero()['sha'], 모터확인=q, 필요추력N={f'{v*3.6:.0f}': round(t, 2) for v, t in zip(Vs, Ts)}, 결과=R), ensure_ascii=False, indent=1), encoding='utf8')
