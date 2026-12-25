"""탐색 (미리 정한 판정에 안 들어감). a = 뒤바람에서 4도가 기체를 잃은 까닭, b = 기수가 바람에서 0/30/60/90도 어긋난 채 시작 + 바람개비 돌기, c = 옆미끄럼 15~45도 Cm (4판 후보, +.09). python explore.py a|b|c -> results2/explore_*.json"""
from tests2 import *; from tests import _B
SX, SC = 8_000_000, 9_000_000
def tw(i, u, t, over=None, g=None, every=0):      # T2hi 와 같은 씨앗·오차. over = 기체 인자 바꿈, g = 이득 바꿈
    e = terr(rg('T2e', 180, float(u), i)); kw = dict(tilt=t, cn90=CN[CHI], cm90=.05, cl90=.015, terr=e); kw.update(over or {}); P = build(aero=_B.setdefault('a', load_aero()), **kw); C = ctl(plant_(tilt=t), _B['a'], {**G2()[NEW if t == TN else '0도'], **(g or {})})
    return fly(P, C, h=10., T=60., score=5., wind=wnd(float(u), 180), seed=sd('T2', 180, float(u), i), noise=SENS, every=every)
def ja(a): n, i, u, t, o, g = a; y, S, TD, _ = tw(i, u, t, o, g); return [n, int(u*KM+.5), int(S[0] != 0), int(okh(S)), float(S[5]), float(S[6])]
def A():
    Z8 = [0.]*8; V = {'4도 그대로 (T2hi)': (4., {}, {}), '0도 그대로 (T2hi)': (0., {}, {}), '4도, 기체에 각도 오차 없음': (4., dict(terr=Z8), {}), '4도, 요 상한 80 %': (4., {}, dict(dutyy=.8)), '4도, 요 적분 .8': (4., {}, dict(kiyr=.8)), '4도, 요 계수 가운데': (4., dict(cn90=1.), {}), '4도, Cm·Cl 안 더함': (4., dict(cm90=0., cl90=0.), {}), '4도, 최대 요 속도 반': (4., {}, dict(yawm=.4))}
    J = [(n, i, u, *v) for n, v in V.items() for u in (8., 10.) for i in range(20)]
    with mp.Pool(pin.NW) as p: r = p.map(ja, J, chunksize=4)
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
    with mp.Pool(pin.NW) as p: r = np.array(p.map(jb, J, chunksize=5))
    R = {}
    for t in (0., 4.):
        for o in (0., 30., 60., 90.):
            for u in (5., 7.7, 10.): q = r[(r[:, 0] == t) & (r[:, 1] == o) & (r[:, 2] == u)]; R[f'{t:g}도, 어긋남 {o:.0f}도, {u*KM:.0f} km/h'] = dict(잃음=f'{int(q[:, 3].sum())}/40', 자리2m안=f'{int(((q[:, 6] <= 2) & (q[:, 3] == 0)).sum())}/40', 바람쪽20도안에_머물기까지s=pct(q[:, 4]), 끝까지못돌아옴=int(q[:, 9].sum()), 최대어긋남도=pct(q[:, 5]), 최대자리m=pct(q[:, 6]), 최대구름도=pct(q[:, 7]), 포화몫=pct(q[:, 8]))
    sv('explore_b', dict(뜻='탐색. 10 m 호버에서 바람이 처음부터 다 불고 난류, 바람개비 돌기 켬, 60 s, 40번 (좌우 반씩). 이륙·땅 위는 안 봄. 요 계수 가운데', 씨앗x=SX, 결과=R))
R4 = H.parent/'aero/aero_db_r4_candidate.json'; AV = ('3판', '4판 후보', '3판 + Cm .09'); _M = {}
def avar(n):      # 제어기는 늘 3판으로 맞춘 그대로, 기체만 바뀜
    if n not in _M:
        a = dict(_B.setdefault('a', load_aero()))
        if n == '4판 후보': import plant as PL; o = PL.AERO; PL.AERO = R4; a = load_aero(); PL.AERO = o
        if n == '3판 + Cm .09': st = a['st'].copy(); b = np.abs(a['be']); st[4][np.ix_(np.abs(a['al']) < 90, (b >= 15) & (b <= 30))] += .09; a['st'] = st
        _M[n] = a
    return _M[n]
def jc(a):
    k, t, v, ang, u, i = a; s0 = SC+zlib.crc32(repr((k, ang, u, i)).encode()) % 900_000; r = np.random.default_rng(s0); e = terr(r)
    if k == 'trans':      # 옆바람 천이: 기수 고정, 가고 오는 천이
        pay = (0., .32)[i % 2]; m = mission(i, r, pay, tilt=t); pl = dict(m['plant'], terr=e); y, S, TD, L = fly(build(aero=avar(v), **pl), ctl2(t, pay), h=30., T=130., prog=(0, 3, 15, 3, 1, 1), wind=wnd(u, ang), seed=s0+1, noise=SENS, every=20); L = L[:int(np.argmax(L[:, 0]))+1]; q = (L[:, 13] > 10) & (L[:, 13] < 21); el = np.abs(L[q, 21]+L[q, 22])/2
        return [k, t, v, ang, u, int(S[0] != 0), int(crit([dict(S=S.tolist(), tag=[0, 0, pay])])[0].all()), int(S[29] == 1), float(S[13]), float(S[11]), float(S[12]), float(S[14]), float(el.max()) if len(el) else 0., float(np.mean(el > 24)) if len(el) else 0.]
    f = {} if k == 'fix' else dict(wv=1, yaw=float(r.normal(0, 10)) if k == 'nose' else ang*(1. if i % 2 else -1.))
    y, S, TD, _ = fly(build(aero=avar(v), tilt=t, terr=e), ctl2(t), h=10., T=60., score=5., wind=wnd(u, ang if k == 'fix' else 0), seed=s0+1, noise=SENS, **f); return [k, t, v, ang, u, int(S[0] != 0), int(okh(S)) if k == 'fix' else int(S[0] == 0 and S[3] <= 2 and S[5] <= 30), 1, float(S[5])]
def C():
    UF, AF = (3.5, 5., 6., 7., 8.), (30, 330, 45, 315, 90); UN, UO, UT = (7.7, 10., 12., 15.4), (5., 7.7, 10.), (2.5, 3.5, 5.); N = 20
    J = [('trans', t, v, a, u, i) for a in (45, 90, 270) for u in UT for i in range(40) for t in (0., 4.) for v in AV]+[('nose', t, v, 0, u, i) for u in UN for i in range(N) for t in (0., 4.) for v in AV]+[('off', t, v, a, u, i) for a in (15, 30, 45) for u in UO for i in range(N) for t in (0., 4.) for v in AV]+[('fix', t, v, a, u, i) for a in AF for u in UF for i in range(N) for t in (0., 4.) for v in AV]
    with mp.Pool(pin.NW) as p: r = p.map(jc, J, chunksize=6)
    R = {}; o = lambda z: f'{sum(x[6] for x in z)}/{len(z)}' + (f' 잃음 {sum(x[5] for x in z)}' if any(x[5] for x in z) else '')
    for t in (0., 4.):
        for v in AV:
            g = lambda k, a, u: [x for x in r if x[:5] == [k, t, v, a, u]]; q = {}
            for a in AF:
                L = 0.; go = True
                for u in UF: z = g('fix', a, u); go = go and sum(x[6] for x in z) >= .9*N and not any(x[5] for x in z); L = u if go else L
                q[a] = dict(버팀kmh=round(L*KM), 합격={round(u*KM): o(g('fix', a, u)) for u in UF})
            P = build(aero=avar(v), tilt=t); R[f'{t:g}도, {v}'] = dict(기수고정난류=q, 바람쪽기수_자리2m={round(u*KM): o(g('nose', 0, u)) for u in UN}, 기수어긋남시작_자리2m={f'{a}도 {u*KM:.0f}': o(g('off', a, u)) for a in (15, 30, 45) for u in UO},
                옆바람천이={f'{a}도 {u*KM:.0f}': dict(합격=o(z), 받음각최대=round(max(x[8] for x in z), 1), 아래m=round(min(x[9] for x in z), 1), 위m=round(max(x[10] for x in z), 1), 리프트몫95=round(float(np.percentile([x[11] for x in z], 95)), 2), 승강타최대_50_95=[round(float(w), 1) for w in np.percentile([x[12] for x in z], (50, 95))], 승강타끝에붙은몫=round(float(np.mean([x[13] for x in z])), 3)) for a in (45, 90, 270) for u in UT for z in [g('trans', a, u)]}, 정적kmh={a: round(TR.limit(P, a+180, vmax=16.)[0]*KM, 1) for a in (0, 15, 30, 45, 60, 90, 120)})
    sv('explore_c', dict(뜻='탐색, 새 씨앗. 기체 공력만 바꿈 (제어기는 3판으로 맞춘 그대로). 3판 / 4판 후보 / 3판의 옆미끄럼 15~30도 (앞바람) Cm +.09. 셋·두 모양 모두 같은 씨앗. 합격 기준 = 기수고정 T2, 바람쪽기수·어긋남 = 자리 2 m·기울기 30도, 천이 = T3', 씨앗c=SC, R4후보=__import__('hashlib').sha1(R4.read_bytes()).hexdigest()[:10], 결과=R), None)
if __name__ == '__main__': t0 = time.time(); {'a': A, 'b': B, 'c': C}[sys.argv[1]](); print('explore', sys.argv[1], 'DONE', round(time.time()-t0), 's', flush=True)
