"""12-25 착지 충격을 다리로 줄이는 셈: 행정·예압을 바꾼 스프링 4개 + 단단한 기체 (drop_tilt.py 와 같은 식, 걸음만 1e-4 s). 기체가 휘면 조금 줄어드는 몫은 안 넣음 (나쁜 쪽).
예압 = 처음 힘 / 다 눌린 힘. 기준: 7.2 km/h (2 m/s) 수평, 짐 포함, 마찰이 가장 작을 때 (힘을 가장 적게 먹음) 꼭 다 눌리게 다 눌린 힘 F1 을 고름. 다리는 행정이 는 만큼 길어짐 (다 눌렸을 때 높이는 지금과 같음).
python tools/leg_stroke.py [결과 json]. 계산값, 실물 시험 전."""
import fea_core as C, fea_global as FG, legs2 as L2, numpy as np, math, json, sys, datetime
f, _ = FG.model(); M = FG.masses(f); G0 = C.G0; S0 = L2.SUS['st']
def curve(S, F0, F1, mg, ms, ring, n=61):      # 발 하나: 눌림 mm -> 누를 때·펴질 때 힘. 관이 물린 길이는 지금 (56 + s) 과 같게 (모서리를 늘린 만큼 아래로)
    s = np.linspace(0, S, n); a = L2.UG-L2.SUS['ub']+0*s-s+(S-S0)*0; a = (55.75+(S-S0)*1.)-s; L = 56.25+s; b = 1+2*a/L; Fa = F0+(F1-F0)*s/S; up = 1-ms*mg*b; return s, (Fa+ring)/np.maximum(up, .02), np.maximum(Fa-ring, 0)/(1+ms*mg*b)
def sim(v, S, F0, F1, pay=C.PAY, mg=0., ms=.1, ring=2., pitch=0., roll=0., d=1, kb=400., T=.6, dt=1e-4):
    m = np.array([q[2] for q in M]+[pay]); r = np.array([q[1] for q in M]+[(202.5, 0, -22.)], float); W = m.sum(); c = (m[:, None]*r).sum(0)/W; e = (r-c)/1e3; Iy = (m*(e[:, 0]**2+e[:, 2]**2)).sum(); Ix = (m*(e[:, 1]**2+e[:, 2]**2)).sum()
    P = np.array([((L2.LEG[k]['foot']-c[0])/1e3, s*L2.FY/1e3, (L2.ZG-(S-S0)-c[2])/1e3) for k in ('front', 'rear') for s in (1, -1)]); X, Fu, Fd = curve(S, F0, F1, mg, ms, ring); th, ph = math.radians(pitch), math.radians(roll); z = -(P[:, 0]*th+P[:, 1]*ph+P[:, 2]).min(); zd = -v; td = pd = 0.; gm = foot = st = 0.; Q = 0.; Mh = 0.; z0 = z; top = 0.
    for i in range(int(T/dt)):
        s = -(z+P[:, 0]*th+P[:, 1]*ph+P[:, 2])*1e3; sd = -(zd+P[:, 0]*td+P[:, 1]*pd)*1e3; x = np.clip(s, 0, None); n = np.interp(x, X, Fu); u = np.interp(x, X, Fd); N = np.where(s > 0, (u+(n-u)*.5*(1+np.tanh(sd/30)))*np.minimum(x/.3, 1)+np.maximum(x-S, 0)*kb, 0); F = N.sum()
        gm = max(gm, F/W/G0); foot = max(foot, N.max()); st = max(st, x.max()); Mh = max(Mh, float((N*mg*(111.75+(S-S0)-x)).max())/1e3); zd += (F/W-G0)*dt; td += ((N*P[:, 0]).sum()-d*mg*(N*P[:, 2]).sum())/Iy*dt; pd += (N*P[:, 1]).sum()/Ix*dt; z += zd*dt; th += td*dt; ph += pd*dt
        if F == 0 and zd > 0 and i > 100: top = max(top, zd**2/2/G0*1e3); break
    return dict(g=round(gm, 1), 발N=round(foot), 눌림=round(st, 1), 바닥=bool(st > S+.05), 가로대모멘트Nm=round(Mh, 1), 튐mm=round(top))
def limit(S, F0, F1, **k):
    a, b = .3, 4.
    for _ in range(10):
        c = (a+b)/2
        if sim(c, S, F0, F1, **k)['바닥']: b = c
        else: a = c
    return round(a*3.6, 1)
def fit(S, p, v=2.):
    a, b = 20., 600.
    for _ in range(12):
        c = (a+b)/2
        if sim(v, S, p*c, c)['바닥']: a = c
        else: b = c
    return b
def row(S, F0, F1):
    W = sum(q[2] for q in M); Wp = W+C.PAY; k = (F1-F0)/S; sag = max(0, Wp*G0/4-F0)/k; g = lambda v, **q: sim(v/3.6, S, F0, F1, **q); r = dict(행정=S, F0=round(F0), F1=round(F1), 상수=round(k, 2), 처짐mm=round(sag, 1))
    r['7.2 곧게 마찰작음'] = g(7.2); r['7.2 빈 기체, O링 8'] = g(7.2, pay=0., ring=8., ms=.2); r['7.2 끌림 0.4'] = g(7.2, mg=.4, ms=.2, ring=8.); r['5 곧게'] = g(5., ring=8., ms=.2, pay=0.); r['5 끌림 0.7'] = g(5., mg=.7, ms=.25, ring=8., pay=0.); r['5 앞뒤5 옆5 (한 발 먼저)'] = g(5., pitch=5., roll=5.); r['7.2 앞뒤3 옆3 (한 발 먼저)'] = g(7.2, pitch=3., roll=3.); r['7.7 곧게'] = g(7.7)
    r['바닥까지 km/h'] = {'수평': limit(S, F0, F1), '3+3도': limit(S, F0, F1, pitch=3., roll=3.), '5+5도': limit(S, F0, F1, pitch=5., roll=5.)}; return r
if __name__ == '__main__':
    print('무게 kg', round(sum(q[2] for q in M), 3), '+ 짐', C.PAY); R = {}
    def go(n, *a): R[n] = r = row(*a); print(n, {k: v for k, v in r.items() if not isinstance(v, dict)}, r['바닥까지 km/h']); [print('     ', k, v) for k, v in r.items() if isinstance(v, dict) and 'g' in v]; sys.stdout.flush()
    go('지금 (RS 121-214 하나, 25)', 25., 57.8, 148.)
    for S in (40., 50., 60.): go(f'같은 스프링 두 개 직렬, 행정 {S:.0f}', S, 1.805*(82.1-S), 148.2)
    for S in (30., 40., 50., 60.):
        for p in (0., .25, .4): F1 = fit(S, p); go(f'행정 {S:.0f} 예압 {p*100:.0f}%', S, p*F1, F1)
    if len(sys.argv) > 1: json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻=__doc__, 경우=R), open(sys.argv[1], 'w', encoding='utf8'), ensure_ascii=False, indent=1)
