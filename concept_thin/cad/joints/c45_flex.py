"""C45 가 받는 비틀림을 떨림 Hz 하나로 가정하지 않고 바로 풂: 착지 발 힘 (axleg.fall, 단단한 몸) 을 옆판과 몸통 구름에 걸고, 날개·붐·핀·C45 가 휘는 반대칭 보 모델 (c45_freq.modes) 의 모드마다 시간 풀이.
검산: 모든 스프링을 아주 단단하게 하면 단단한 몸의 자르기 값 (glass.cut) 과 같아야 함. 견줌: 같은 하중을 스프링 하나 (12, 20 Hz) 로 본 값.
python ../runjob.py 14 c45_flex.py [표본 수] -> out/c45_flex.json. 땅 마찰 .4, 3.6 km/h, 3도까지, 부싱 .15, 감쇠 3 %. 앞뒤로 미끄러지는 날개 관성과 발 힘이 휘는 몸에서 줄어드는 것은 안 넣음"""
import sys, json, time, pathlib, os, numpy as np; HERE = pathlib.Path(__file__).resolve().parent; sys.path[:0] = [str(HERE.parents[1]), str(HERE)]; os.chdir(HERE.parents[1])
import hoop, glass, axleg, c45_freq as Q, flutter as L; from scipy.linalg import eigh
p = L.p_; q = p['hoop']; S_ = .041; P0 = np.array([.207, 0., .073]); pt = L.PT.copy(); md = np.abs(pt[:, 2]) < 1e-9; pt = np.r_[pt[~md], pt[md]*[.5, 1, 1, 1]+[0, 0, .0315, 0], pt[md]*[.5, 1, 1, 1]-[0, 0, .0315, 0]]; none = np.zeros(len(pt), bool); LD = []
MU = float(os.environ.get('MU', .4))
for fpk in (.8, 1.2):
    cs = hoop.grid(1., hoop.T3, mus=(0., MU)); o = axleg.fall(q, pt, cs, T=.16, fpk=fpk, mub=.15); V = 0
    for i in (0, 1): f = q['foot'][i][1]/1e3; v = (o['F'][:, :, 2*i]-o['F'][:, :, 2*i+1])*(f-S_)/(2*S_); V = V+(q['bar_z'][i]/1e3-P0[2])*v[..., 0]-(q['bar_x'][i]/1e3-P0[0])*v[..., 2]
    G = [glass.cut(o, none, fs, P0)[0][:, :, 1] for fs in ((0, 2), (1, 3))]; Tc = [glass.cut(o, pt[:, 2]*sg > 0, fs, P0)[0][:, :, 1] for sg, fs in ((1, (0, 2)), (-1, (1, 3)))]
    LD.append(dict(dt=o['dt'], tau=-(G[0]-G[1])/2-V, roll=glass.cut(o, none, (0, 1, 2, 3), o['c'])[0][:, :, 0]/2, rigid=-(Tc[0]-Tc[1])/2-V, one=Tc[0]+V, cs=cs))
def solve(par, d, stiff=1., ze=.03, full=False):
    s = L.wingsys(par, '반대칭'); S, B, E, i = s['S'], s['B'], s['E'], s['ith']; K, M = S.K*stiff, S.M.copy(); kc = par['C45']*stiff; K[i, i] += kc; core = (np.abs(L.PT[:, 2]) <= .0321) & (L.PT[:, 1] < .34)
    M[i, i] += par['짐몫']*(L.PT[core, 0]/2*((L.PT[core, 1]-L.X0)**2+.02**2)).sum()+1e-4; T = np.eye(S.n); T[3, :] = 0; T[3, 1] = .0315; T = T[:, [k for k in range(S.n) if k not in (B.ex+4, 0, 3)]]; k_, m_ = T.T@K@T, T.T@M@T
    w2, U = eigh((k_+k_.T)/2, m_+1e-9*np.eye(len(m_))); ga = U.T@T.T@E[1]; gb = U.T@T.T@E[i]; r = np.zeros_like(d['tau']); dt = d['dt']; w = np.sqrt(np.clip(w2, 0, None))
    for k in range(len(w)):
        if w[k] < 3: continue
        a = ga[k]*d['roll']+gb[k]*d['tau']; wd = w[k]*np.sqrt(1-ze*ze); lam = -ze*w[k]+1j*wd; e = np.exp(lam*dt); z = np.zeros(a.shape[1], complex); y = np.zeros_like(a)      # y'' + .. = a: 힘이 칸 안에서 곧게 변할 때 정확한 식
        c0 = (e-1)/lam; c1 = (e-1-lam*dt)/(lam*lam*dt)
        for t in range(1, len(a)): z = e*z+c0*a[t-1]+c1*(a[t]-a[t-1]); y[t] = z.imag/wd
        r += kc*gb[k]*y
    return (r, w/2/np.pi) if full else np.abs(r).max()
if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 60; R = Q.R; m = {k: (np.sqrt(v[0]*v[1]) if k in L.F.LOG else sum(v)/2) for k, v in R.items()}; m['비틀림배수'] = 1.; O = {}
    d = LD[0]; big, f = solve(dict(m, 짐몫=0.), d, stiff=1e3, full=True); O['검산: 천 배 단단 / 단단한 몸 (짐몫 0)'] = [round(float(np.abs(big).max()), 1), round(float(np.abs(d['rigid']).max()), 1), round(float(np.abs(d['one']).max()), 1)]; O['검산: 짐몫 1'] = round(float(solve(dict(m, 짐몫=1.), d, stiff=1e3)), 1)
    O['발 비틀림만 (관성 빼기 전)'] = [round(float(np.abs(x['tau']).max()), 1) for x in LD]; O['스프링 하나'] = {h: [round(float(np.abs(glass.sdof(x['rigid'], float(h), x['dt'])).max()), 1) for x in LD] for h in (8, 12, 20)}
    O['가운데 값'] = {z: [round(float(solve(dict(m, 짐몫=z), x)), 1) for x in LD] for z in (0., .5, 1.)}; print(O, flush=True)
    O['감쇠별 (짐몫 .5)'] = {z: round(float(solve(dict(m, 짐몫=.5), d, ze=z)), 1) for z in (.01, .03, .05, .1, .2)}; r, f = solve(dict(m, 짐몫=.5), d, full=True); O['가운데 값 Hz'] = [round(float(x), 1) for x in f[:9]]; O['마찰 0 / .4'] = [round(float(np.abs(r[:, [c['mu'] == u for c in d['cs']]]).max()), 1) for u in (0., MU)]
    A = [(max(solve(a, x) for x in LD), a) for a in L.F.lhs(R, n)]; v = np.array([a[0] for a in A]); O['범위 (최소, 5 %, 가운데, 95 %, 최대) N·m'] = [round(float(x), 1) for x in np.quantile(v, (0, .05, .5, .95, 1))]
    O['같이 움직이는 정도'] = {k: round(float(np.corrcoef([a[1][k] for a in A], v)[0, 1]), 2) for k in R}; w = max(A, key=lambda a: a[0]); O['가장 큰 때의 입력'] = {k: round(float(x), 3) for k, x in w[1].items()}
    r, f = solve(w[1], LD[0], full=True); j = np.unravel_index(np.abs(r).argmax(), r.shape); O['가장 큰 때'] = dict(t_ms=round(j[0]*LD[0]['dt']*1e3), case={k: LD[0]['cs'][j[1]][k] for k in ('pitch', 'roll', 'mu', 'vx', 'vy', 'ks')}, Hz=[round(float(x), 1) for x in f[:9]])
    lp = lambda x, h: dict(x, tau=glass.sdof(x['tau'], h, x['dt'], .15)); O['안장에 무른 받침 (발 힘이 N Hz, 감쇠 15 % 로 걸러짐), 가운데 값 짐몫 .5'] = {h: round(float(solve(dict(m, 짐몫=.5), lp(d, float(h)))), 1) for h in (15, 25, 40, 80)}; top = sorted(A, key=lambda a: -a[0])[:3]; O['가장 센 세 입력의 몸통 모드 Hz'] = [[round(float(x), 1) for x in solve(a[1], d, full=True)[1][1:9]] for a in top]; O['마찰'] = MU
    O['만든 시각'] = time.strftime('%F %T'); [print(k, x) for k, x in O.items()]; (HERE/f'out/c45_flex{"" if MU == .4 else MU}.json').write_text(json.dumps(O, ensure_ascii=False, indent=1, default=float), encoding='utf8')
