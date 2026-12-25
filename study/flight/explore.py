"""탐색 (미리 정한 판정에 안 들어감). a = 뒤바람에서 4도가 기체를 잃은 까닭, b = 기수가 바람에서 0/30/60/90도 어긋난 채 시작 + 바람개비 돌기, c = 옆미끄럼 15~45도 Cm ±.05. python explore.py a|b|c -> results2/explore_*.json"""
from tests2 import *; from tests import _B
SX, SC = 8_000_000, 9_000_000
def tw(i, u, t, over=None, g=None, every=0):      # T2hi 와 같은 씨앗·오차. over = 기체 인자 바꿈, g = 이득 바꿈
    e = terr(rg('T2e', 180, float(u), i)); kw = dict(tilt=t, cn90=CN[CHI], cm90=.05, cl90=.015, terr=e); kw.update(over or {}); P = build(aero=_B.setdefault('a', load_aero()), **kw); C = ctl(plant_(tilt=t), _B['a'], {**G2()[NEW if t == TN else '0도'], **(g or {})})
    return fly(P, C, h=10., T=60., score=5., wind=wnd(float(u), 180), seed=sd('T2', 180, float(u), i), noise=SENS, every=every)
def ja(a): n, i, u, t, o, g = a; y, S, TD, _ = tw(i, u, t, o, g); return [n, int(u*KM+.5), int(S[0] != 0), int(okh(S)), float(S[5]), float(S[6])]
def A():
    Z8 = [0.]*8; V = {'4도 그대로 (T2hi)': (4., {}, {}), '0도 그대로 (T2hi)': (0., {}, {}), '4도, 기체에 각도 오차 없음': (4., dict(terr=Z8), {}), '4도, 요 상한 80 %': (4., {}, dict(dutyy=.8)), '4도, 요 적분 .8': (4., {}, dict(kiyr=.8)), '4도, 요 계수 가운데': (4., dict(cn90=1.), {}), '4도, Cm·Cl 안 더함': (4., dict(cm90=0., cl90=0.), {}), '4도, 최대 요 속도 반': (4., {}, dict(yawm=.4))}
    J = [(n, i, u, *v) for n, v in V.items() for u in (8., 10.) for i in range(20)]
    with mp.Pool(2) as p: r = p.map(ja, J, chunksize=4)
    R = {n: {k: dict(잃음=f"{sum(x[2] for x in q)}/20", 합격=f"{sum(x[3] for x in q)}/20", 최대기수어긋남중앙=round(float(np.median([x[5] for x in q])))) for k in (29, 36) for q in [[x for x in r if x[0] == n and x[1] == k]]} for n in V}
    L = {}
    for k, (n, i, u, *_) in enumerate(J):
        if n.startswith('4도 그대로') and r[k][2]:
            for tt in (4., 0.):
                y, S, TD, G = tw(i, u, tt, every=4); G = G[:int(np.argmax(G[:, 0]))+1]; T = G[-1, 0]; b = (G[:, 9]+180) % 360-180; w0 = G[G[:, 0] > (T-8 if S[0] else 1e9)][::40]
                L[f'{u*KM:.0f} km/h #{i} {tt:g}도'] = dict(결과=float(S[0]), 끝t=round(float(T), 2), 최대기수어긋남=round(float(np.abs(b).max())), 자취_t_기수_구름_피치_요속도_듀티4=[[round(float(v), 2) for v in (w[0], (w[9]+180) % 360-180, w[7], w[8], w[12], *w[15:19])] for w in w0])
    sv('explore_a', dict(뜻='탐색. T2hi 와 같은 씨앗 (뒤바람 180도, 요 계수 위 끝, 기수 목표 0). 합격 기준도 같음', 결과=R, 잃은것자취=L))
def jb(a):
    t, off, u, i = a; s0 = SX+int(1000*off+100*u)*50+i; e = terr(np.random.default_rng(s0)); s = 1. if i % 2 else -1.; P = build(aero=_B.setdefault('a', load_aero()), tilt=t, terr=e); y, S, TD, L = fly(P, ctl2(t), h=10., T=60., score=0., wv=1, yaw=s*off, wind=wnd(u, 0), seed=s0, noise=SENS, every=20); m = int(np.argmax(L[:, 0])); L = L[:m+1]; b = np.abs((L[:, 9]+180) % 360-180); far = np.where(b > 20)[0]; d = np.hypot(L[:, 1], L[:, 2])
    return [t, off, u, int(S[0] != 0), float(L[min(far[-1]+1, m), 0]) if len(far) else 0., float(b.max()), float(d.max()), float(np.abs(L[:, 7]).max()), float(S[8]/max(S[7], 1e-9)), int(len(far) > 0 and far[-1] >= m-1)]
def B():
    J = [(t, o, u, i) for t in (0., 4.) for o in (0., 30., 60., 90.) for u in (5., 7.7, 10.) for i in range(40)]
    with mp.Pool(2) as p: r = np.array(p.map(jb, J, chunksize=5))
    R = {}
    for t in (0., 4.):
        for o in (0., 30., 60., 90.):
            for u in (5., 7.7, 10.): q = r[(r[:, 0] == t) & (r[:, 1] == o) & (r[:, 2] == u)]; R[f'{t:g}도, 어긋남 {o:.0f}도, {u*KM:.0f} km/h'] = dict(잃음=f'{int(q[:, 3].sum())}/40', 자리2m안=f'{int(((q[:, 6] <= 2) & (q[:, 3] == 0)).sum())}/40', 바람쪽20도안에_머물기까지s=pct(q[:, 4]), 끝까지못돌아옴=int(q[:, 9].sum()), 최대어긋남도=pct(q[:, 5]), 최대자리m=pct(q[:, 6]), 최대구름도=pct(q[:, 7]), 포화몫=pct(q[:, 8]))
    sv('explore_b', dict(뜻='탐색. 10 m 호버에서 바람이 처음부터 다 불고 난류, 바람개비 돌기 켬, 60 s, 40번 (좌우 반씩). 이륙·땅 위는 안 봄. 요 계수 가운데', 씨앗x=SX, 결과=R))
_M = {}
def acm(d):      # 옆미끄럼 15~45도, 앞에서 오는 바람 (받음각 90도 안) 칸의 Cm 에만 d 더함
    if d not in _M: a = dict(_B.setdefault('a', load_aero())); st = a['st'].copy(); b = np.abs(a['be']); st[4][np.ix_(np.abs(a['al']) < 90, (b >= 15) & (b <= 45))] += d; a['st'] = st; _M[d] = a
    return _M[d]
def jc(a):
    k, t, d, ang, u, i = a; s0 = SC+zlib.crc32(repr((k, ang, u, i)).encode()) % 900_000; r = np.random.default_rng(s0); P = build(aero=acm(d), tilt=t, terr=terr(r))
    y, S, TD, _ = fly(P, ctl2(t), h=10., T=60., score=5., wind=wnd(u, ang), seed=s0+1, noise=SENS, **(dict(wv=1, yaw=float(r.normal(0, 10))) if k == 'nose' else {})); return [k, t, d, ang, u, int(S[0] != 0), int(okh(S)), int(S[0] == 0 and S[3] <= 2 and S[5] <= 30), float(S[5])]
def C():
    D = (0., -.05, .05); UF, UN, AF = (3.5, 5., 6., 7., 8.), (7.7, 10., 12., 15.4), (30, 60, 90, 120); J = [('fix', t, d, a, u, i) for a in AF for u in UF for i in range(20) for t in (0., 4.) for d in D]+[('nose', t, d, 0, u, i) for u in UN for i in range(20) for t in (0., 4.) for d in D]
    with mp.Pool(2) as p: r = p.map(jc, J, chunksize=6)
    R = {}
    for t in (0., 4.):
        for d in D:
            g = lambda k, a, u: [x for x in r if x[:5] == [k, t, d, a, u]]; q = {}
            for a in AF:
                L = 0.; go = True
                for u in UF: z = g('fix', a, u); go = go and sum(x[6] for x in z) >= 18 and not any(x[5] for x in z); L = u if go else L
                q[a] = dict(버팀kmh=round(L*KM), 합격_잃음={round(u*KM): [sum(x[6] for x in g('fix', a, u)), sum(x[5] for x in g('fix', a, u))] for u in UF})
            P = build(aero=acm(d), tilt=t); R[f'{t:g}도, Cm {d:+}'] = dict(기수고정난류=q, 바람쪽기수_합격_잃음={round(u*KM): [sum(x[7] for x in g('nose', 0, u)), sum(x[5] for x in g('nose', 0, u))] for u in UN}, 정적kmh={a: round(TR.limit(P, a+180, vmax=16.)[0]*KM, 1) for a in (0, 15, 30, 45, 60, 90, 120)})
    sv('explore_c', dict(뜻='탐색, 새 씨앗. 옆미끄럼 15~45도 (받음각 90도 안) 칸의 Cm 에만 0/−.05/+.05 더함. 셋 다 같은 씨앗. 각 20번, 요 계수 가운데', 씨앗c=SC, 결과=R))
if __name__ == '__main__': t0 = time.time(); {'a': A, 'b': B, 'c': C}[sys.argv[1]](); print('explore', sys.argv[1], 'DONE', round(time.time()-t0), 's', flush=True)
