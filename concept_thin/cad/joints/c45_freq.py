"""C45 를 비트는 떨림 (왼쪽 반과 오른쪽 반이 거꾸로 앞뒤로 도는 떨림) 의 Hz 어림. ../../flutter.py 의 날개·붐 보 모델 (반대칭) 에 옆판 돌림과 C45 스프링을 더함.
꼬리는 C45 가운데에 달려 이 떨림에 안 들어감. 입력 범위는 가정: 껍질 비틀림 .35~2.0 배, 뿌리 핀 800~2600 (안쪽으로 단단하면 8000), C45 스프링 반쪽 4,900~15,300 N·m/rad (c45_crack 의 풀 다 떨어짐 / 다 붙음), 옆판에 실려 같이 도는 몸통 짐 0~1.
모드마다 C45 가 받는 비틀림에 든 몫 = 구름 가속 (y) 과 옆판에 바로 거는 발 비틀림 두 가지로. python ../runjob.py 14 c45_freq.py -> out/c45_freq.json"""
import sys, json, time, pathlib, numpy as np; HERE = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parents[1])); import flutter as L; from scipy.linalg import eigh
def modes(p, hold=False):
    s = L.wingsys(p, '반대칭'); S, B, E, i = s['S'], s['B'], s['E'], s['ith']; K, M = S.K.copy(), S.M.copy(); kc = p['C45']; K[i, i] += kc
    core = (np.abs(L.PT[:, 2]) <= .0321) & (L.PT[:, 1] < .34); M[i, i] += p['짐몫']*(L.PT[core, 0]/2*((L.PT[core, 1]-L.X0)**2+.02**2)).sum()+1e-4
    T = np.eye(S.n); T[3, :] = 0; T[3, 1] = .0315; drop = {B.ex+4, 0, 3}|({1} if hold else set())|({i} if hold else set()); kp = [k for k in range(S.n) if k not in drop]; T = T[:, kp]; k_, m_ = T.T@K@T, T.T@M@T; w2, Q = eigh((k_+k_.T)/2, m_+1e-9*np.eye(len(m_))); f = np.sqrt(np.clip(w2, 0, None))/2/np.pi
    r = kc*(E[i]@T@Q) if not hold else p['핀스프링']*(-E[8]@T@Q); y = np.zeros(S.n); y[[3*k for k in range(B.N)]] = B.y if hasattr(B, 'y') else YN; y[[3*k+1 for k in range(B.N)]] = 1; y[3*(6)+1] = 1; a = Q.T@T.T@M@y; b = Q.T@T.T@E[i]; ok = f > .5
    g = lambda q: np.where(ok, r*q/np.where(ok, w2, 1), 0); wb, tb = B.rows(L.BY); fm = np.abs((wb+(L.p_['xf']/1e3-L.X0)*tb+E[s['i1']])@T@Q); return f, g(a), g(b), fm
YN = np.array([0, .0315, .115, .17, .23, .30, L.BY, .45, .51, .56, .616, .70, .78, .86, .96, 1.])
R = dict(L.WR, 비틀림배수=(.35, 2.), 핀스프링=(800, 2600), C45=(4900, 15300), 짐몫=(0., 1.)); L.F.LOG |= {'C45'}; O = {}; q3 = lambda v: [round(float(a), 1) for a in np.quantile(v, (0, .05, .5, .95, 1))]
def run(n, **fix):
    A = []
    for p in L.F.lhs(R, n):
        p = dict(p, **fix); f, a, b, fm = modes(p); row = []
        for g in (a, b): h = np.abs(g[:8]); j = int(h.argmax()); row += [f[j], h[j]/h.sum(), float(np.average(f[:8], weights=h))]
        A.append(row)
    A = np.array(A); return {'구름 때 가장 큰 모드 Hz': q3(A[:, 0]), '그 몫': q3(A[:, 1]), '발 비틀림 때 가장 큰 모드 Hz': q3(A[:, 3]), '그 몫 ': q3(A[:, 4]), '몫으로 평균 Hz (구름, 발)': [q3(A[:, 2]), q3(A[:, 5])]}
if __name__ == '__main__':
    m = {k: (np.sqrt(v[0]*v[1]) if k in L.F.LOG else sum(v)/2) for k, v in R.items()}; m['비틀림배수'] = 1.; f, a, b, fm = modes(m); O['가운데 값'] = [dict(Hz=round(float(x), 1), 구름=round(float(u), 3), 발=round(float(v), 3), 앞모터=round(float(w), 2)) for x, u, v, w in zip(f[:9], a, b, fm)]; print(*O['가운데 값'], sep='\n')
    O['범위 (5개 = 최소, 5 %, 가운데, 95 %, 최대)'] = run(400); O['껍질 2배, 핀 8000 (단단한 끝)'] = run(60, 비틀림배수=2., 핀스프링=8000.); O['껍질 0.35배'] = run(60, 비틀림배수=.35); O['범위'] = {k: list(v) for k, v in R.items()}
    for t in (.35, .5, 1., 1.5, 2.): f, a, b, fm = modes(dict(m, 비틀림배수=t), hold=True); O[f'날개 하나 물림, 껍질 {t}'] = [(round(float(x), 1), round(float(w), 2)) for x, w in zip(f[:5], fm)]
    O['만든 시각'] = time.strftime('%F %T'); [print(k, v) for k, v in O.items()]; (HERE/'out/c45_freq.json').write_text(json.dumps(O, ensure_ascii=False, indent=1), encoding='utf8')
