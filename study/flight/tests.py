"""본 시험 F2~F6, F8, F9 (PREREG.md). python tests.py F2 F3 ... | all  -> results/<ID>.json (+ 낱낱 값 results/raw_<ID>.json).  일꾼 2개."""
import pin, sys, time, datetime, itertools, multiprocessing as mp; from sim import *; import trim as TR
G0 = gains(); SEED = 2_000_000; TUNE_SEED = 20000; PASS = dict(pos=2., tilt=30., yaw=10., sat=.05)
_B = {}
def plant_(**k):
    key = json.dumps(k, sort_keys=True); 
    if 'a' not in _B: _B['a'] = load_aero()
    if key not in _B:
        if len(_B) > 60: a = _B['a']; _B.clear(); _B['a'] = a
        _B[key] = build(aero=_B['a'], **k)
    return _B[key]
def ctl0(**k):
    key = 'c'+json.dumps(k, sort_keys=True)
    if key not in _B: P = plant_(**k); _B[key] = ctl(P, _B['a'], G0)
    return _B[key]
def wil(k, n, z=1.96):
    if n == 0: return [None, None]
    p = k/n; d = 1+z*z/n; c = p+z*z/2/n; e = z*np.sqrt(p*(1-p)/n+z*z/4/n/n); return [round(float((c-e)/d), 4), round(float((c+e)/d), 4)]
def pct(x, q=(5, 50, 95)): return [round(float(v), 3) for v in np.percentile(x, q)] if len(x) else None
def one(j):
    """j = dict(plant, ctl, fly) -> 요약"""
    P, C = plant_(**j.get('plant', {})), ctl0(**j.get('ctl', {})); k = dict(j['fly']); k.setdefault('noise', SENS.tolist()); y, S, TD, L = fly(P, C, **k); return dict(tag=j['tag'], S=S.tolist(), TD=TD.tolist(), y=y.tolist())
def pmap(J, n=2, chunk=8):
    if len(J) < 6: return [one(j) for j in J]
    with mp.Pool(n) as p: return p.map(one, J, chunksize=chunk)
def okh(S): T = max(S[7], 1e-9); return S[0] == 0 and S[3] <= PASS['pos'] and S[5] <= PASS['tilt'] and S[6] <= PASS['yaw'] and S[8]/T <= PASS['sat']
def why(S):
    T = max(S[7], 1e-9); return [n for n, b in (('잃음', S[0] != 0), ('자리', S[3] > PASS['pos']), ('기울기', S[5] > PASS['tilt']), ('기수', S[6] > PASS['yaw']), ('포화', S[8]/T > PASS['sat'])) if b]
def save(n, R, raw=None):
    a = load_aero(); meta = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 공력=dict(sha=a['sha'], 만든시각=a['made'], 판=a['ver']), 이득='gains.json', 씨앗='%d 부터 (고친 뒤 새 씨앗)' % SEED, 제어기고친횟수=1, 스크립트='tests.py '+n); (H/f'results/{n}.json').write_text(json.dumps(dict(meta=meta, **R), ensure_ascii=False, indent=1, default=float), encoding='utf8')
    if raw is not None: (H/f'results/raw_{n}.json').write_text(json.dumps(raw, ensure_ascii=False, default=float), encoding='utf8')
KM = 3.6
def F2():
    U, A = range(0, 17), range(0, 360, 15); J = [dict(tag=[p, wv, a, u], plant=dict(payload=p), fly=dict(h=10., T=25., score=15., wv=wv, wind=(-u*np.cos(np.radians(a)), -u*np.sin(np.radians(a)), 0, 0), seed=SEED+u*100+a)) for p in (0., .32) for wv in (0, 1) for a in A for u in U]      # a = 바람이 불어 오는 방향 (기수에서 오른쪽으로 잰 각)
    r = pmap(J, chunk=17); D = {tuple(q['tag']): q['S'] for q in r}; R = dict(뜻='방향 = 바람이 불어 오는 쪽 (기수 기준 오른쪽 + 도). 버티는 바람 = 그 아래가 모두 합격인 가장 센 바람 (m/s, 1 칸)', 표={})
    for p in (0., .32):
        for wv in (0, 1):
            t = {}
            for a in A:
                L = -1; w = None
                for u in U:
                    if okh(D[(p, wv, a, u)]): L = u
                    else: w = why(D[(p, wv, a, u)]); break
                t[a] = dict(버팀=L, 다음에_걸린것=w)
            v = [q['버팀'] for q in t.values()]; R['표'][f"짐 {int(p*1000)} g, {'바람 쪽으로 돎' if wv else '기수 고정'}"] = dict(가장약한방향=int(min(t, key=lambda a: t[a]['버팀'])), 가장약한값_mps=min(v), 가장약한값_kmh=round(min(v)*KM, 1), 맞바람_mps=t[0]['버팀'], 옆_mps=[t[90]['버팀'], t[270]['버팀']], 방향별=t)
    R['정적균형'] = {f'짐 {int(p*1000)} g': {a: TR.limit(plant_(payload=p), a+180) for a in range(0, 360, 15)} for p in (0., .32)}; save('F2', R, [dict(tag=q['tag'], S=q['S']) for q in r]); print(json.dumps({k: {a: b for a, b in v.items() if a != '방향별'} for k, v in R['표'].items()}, ensure_ascii=False)); print({k: min(v.values()) for k, v in R['정적균형'].items()})
def hov(r):
    n = len(r); S = np.array([q['S'] for q in r]); T = np.maximum(S[:, 7], 1e-9); k = int((S[:, 0] != 0).sum()); ok = sum(okh(s) for s in S); return dict(n=n, 잃음=k, 잃음_95구간=wil(k, n), 모두합격=ok, 합격비율_95구간=wil(ok, n), 최대기울기_5_50_95=pct(S[:, 2]), 자리오차m=pct(S[:, 3]), 기수오차도=pct(S[:, 6]), 포화시간비=pct(S[:, 8]/T, (50, 95)))
def F3():
    R = {}; J = [dict(tag=['1cos', V, Lg, a], fly=dict(h=10., T=14., score=2., gust=(V, -np.cos(np.radians(a)), -np.sin(np.radians(a)), 0, 3., Lg), seed=SEED+int(a))) for V in (3, 5, 8) for Lg in (1., 3.) for a in range(0, 360, 45)]; r = pmap(J); R['1-cos 돌풍 (바람 없는 호버)'] = {f'{V} m/s, {Lg:.0f} s': (lambda q: dict(잃음=sum(x['S'][0] != 0 for x in q), 합격=f'{sum(okh(x["S"]) for x in q)}/8', 최대기울기=round(max(x['S'][2] for x in q), 1), 자리m=round(max(x['S'][3] for x in q), 2), 기수도=round(max(x['S'][6] for x in q), 1)))([x for x in r if x['tag'][1] == V and x['tag'][2] == Lg]) for V in (3, 5, 8) for Lg in (1., 3.)}
    J = [dict(tag=['dry', W, nm], fly=dict(h=10., T=40., score=5., wv=wv, wind=(-W*np.cos(np.radians(a)), -W*np.sin(np.radians(a)), W, 1), seed=SEED+i)) for W in (3.5, 7.7, 15.4) for nm, a, wv in (('맞바람', 0, 0), ('옆바람 기수 고정', 90, 0), ('옆바람 바람 쪽으로 돎', 90, 1)) for i in range(100)]; r2 = pmap(J); R['Dryden 호버 10 m'] = {f'6 m 바람 {W} m/s ({W*KM:.0f} km/h), {nm}': hov([x for x in r2 if x['tag'][1:] == [W, nm]]) for W in (3.5, 7.7, 15.4) for nm in ('맞바람', '옆바람 기수 고정', '옆바람 바람 쪽으로 돎')}
    J = [dict(tag=['cru', W, a], fly=dict(start='cruise', h=60., T=40., score=5., prog=(2, -1, -1, 2, 1, 0), wind=(-W*np.cos(np.radians(a)), -W*np.sin(np.radians(a)), W, 1), seed=SEED+i)) for W in (3.5, 7.7, 15.4) for a in (0, 90) for i in range(100)]; r3 = pmap(J); st = load_aero()['stall']['받음각']
    def cr(q): S = np.array([x['S'] for x in q]); k = int((S[:, 0] != 0).sum()); return dict(n=len(q), 잃음=k, 잃음_95구간=wil(k, len(q)), 최대기울기=pct(S[:, 2]), 높이오차m=pct(S[:, 4]), 받음각최대=pct(S[:, 34]), 실속각넘은비율=round(float((S[:, 34] > st).mean()), 3), 가장느린속도_kmh=pct(S[:, 18]*KM), 리프트도움s=pct(S[:, 28]))
    R['Dryden 순항 60 m'] = {f"6 m 바람 {W} m/s, {'맞바람' if a == 0 else '옆바람'}": cr([x for x in r3 if x['tag'][1:] == [W, a]]) for W in (3.5, 7.7, 15.4) for a in (0, 90)}; save('F3', R, [dict(tag=q['tag'], S=q['S']) for q in r+r2+r3]); print(json.dumps(R, ensure_ascii=False, default=float))
def mission(i, rng, pay, tilt=0.):
    u, d = 5*np.sqrt(rng.uniform()), rng.uniform(0, 2*np.pi); sc = [1+.12*rng.standard_normal(), 1+.2*rng.standard_normal(), 1+.05*rng.standard_normal(), 1+.2*rng.standard_normal(), 1+.2*rng.standard_normal(), 1+.2*rng.standard_normal()]; return dict(tag=[i, pay, u, float(np.degrees(d))], plant=dict(payload=pay, tilt=tilt, dm=6.938*.015*float(np.clip(rng.standard_normal(), -2, 2)), dcg=4*float(np.clip(rng.standard_normal(), -2, 2)), kt=1+.05*float(np.clip(rng.standard_normal(), -2, 2)), aero_scale=[float(max(.4, s)) for s in sc]), ctl=dict(tilt=tilt), fly=dict(h=30., T=130., prog=(0, 3, 15, 3, 1, 1), wind=(u*np.cos(d), u*np.sin(d), u, 1), seed=SEED+i))
def F4():
    rng = np.random.default_rng(SEED); J = [mission(i, rng, (0., .32)[i % 2]) for i in range(500)]; r = pmap(J); A = load_aero(); st = A['stall']['받음각']; Vs = A['stall']['실속kmh'][1]
    def summ(q):
        S = np.array([x['S'] for x in q]); TD = np.array([x['TD'] for x in q]); mV = np.array([Vs*np.sqrt((6.938+.354*(x['tag'][1] > 0))/6.938) for x in q]); c = {'안 잃음': S[:, 0] == 0, '높이 손실 3 m 안': S[:, 11] >= -3, '받음각 < 실속각': S[:, 13] < st, '리프트 여유 10 % 이상': S[:, 14] <= .9, '1.2 Vs 넘어서 리프트 줄이기 시작': S[:, 15]*KM >= 1.195*mV, '끝까지 착지': S[:, 29] == 1}; al = np.all(list(c.values()), 0); n = len(q)
        return dict(n=n, 모두만족=dict(비율=float(al.mean()), 구간=wil(int(al.sum()), n)), 항목별={k: dict(비율=round(float(v.mean()), 3), 구간=wil(int(v.sum()), n)) for k, v in c.items()}, 가장낮은높이차m=pct(S[:, 11]), 가장높은높이차m=pct(S[:, 12]), 받음각최대=pct(S[:, 13]), 리프트모터최대몫=pct(S[:, 14]), 가기천이s=pct(S[:, 16]), 오기천이s=pct(S[:, 17]), 쓴전기Ah=pct([x['y'][21] for x in q]), 닿는속도mps=pct(TD[:, 1]))
    R = {'모두': summ(r), '짐 0': summ(r[0::2]), '짐 320 g': summ(r[1::2])}; J = [dict(tag=[nm, p], plant=dict(payload=p), fly=dict(h=30., T=130., prog=(0, 3, 15, 3, 1, 1), wind=(*w, 0, 1), seed=SEED)) for p in (0., .32) for nm, w in (('바람 0', (0, 0)), ('맞바람 5', (-5, 0)), ('뒤바람 5', (5, 0)), ('옆바람 5', (0, 5)))]; q = pmap(J); R['정해진 점'] = {f"{x['tag'][0]}, 짐 {int(x['tag'][1]*1000)}": dict(잃음=x['S'][0], 높이차=[round(x['S'][11], 2), round(x['S'][12], 2)], 받음각=round(x['S'][13], 1), 모터몫=round(x['S'][14], 2), 줄이기시작kmh=round(x['S'][15]*KM, 1), Ah=round(x['y'][21], 2)) for x in q}; save('F4', R, [dict(tag=x['tag'], S=x['S'], TD=x['TD'][:14]) for x in r]); print(json.dumps(R, ensure_ascii=False, default=float))
def cls5(x, t_ok=10.):
    S, TD, y = x['S'], x['TD'], x['y']; landed = TD[0] > 0
    if S[0] != 0 and not landed: return '잃음'
    if landed and TD[1] <= 2.13 and TD[3] <= 15 and S[0] == 0: return '다스려진 하강'
    if landed: return '땅에 부딪힘 (센 착지)'
    return '떠 있음 (착지는 안 봄)'
def F5():
    J = []; W = {'바람 0': (0, 0, 0, 0), '옆바람 5': (0, 5, 3.5, 1)}
    for wn, w in W.items():
        for m in range(4):
            for d in (.1, .3, .5, -1.):
                J.append(dict(tag=['호버 30 m', wn, m, d], fly=dict(h=30., T=70., prog=(0, 8., -1, 2, 1, 1), fl=(m, 0, 3., d, 0), wind=w, seed=SEED+m)))
                for f in (.5, .8):
                    for st in (0, 1): J.append(dict(tag=[f'가기 천이 {int(f*100)} %'+(' 고정익으로 넘김' if st else ' 호버 유지'), wn, m, d], fly=dict(h=60., T=60., prog=(0, 3., -1 if st == 0 else 60, 2, 0, 1), fl=(m, 1, f*14.465, d, st), wind=w, seed=SEED+m)))
                J.append(dict(tag=['순항', wn, m, d], fly=dict(start='cruise', h=60., T=40., prog=(2, -1, -1, 2, 0, 0), fl=(m, 2, 5., d, 1), wind=w, seed=SEED+m)))
    for j in J:
        if '호버 유지' in j['tag'][0]: j['fly']['prog'] = (0, 3., 60, 2, 0, 1)
    r = pmap(J); R = {}
    for x in r:
        S = x['S']; k = f"{x['tag'][0]}, {x['tag'][1]}"; R.setdefault(k, {}).setdefault('알아챔 '+('모름' if x['tag'][3] < 0 else f"{x['tag'][3]} s"), []).append(dict(모터=['앞오른쪽', '뒤왼쪽', '앞왼쪽', '뒤오른쪽'][x['tag'][2]], 결과=cls5(x), 잃은시각s=round(S[27]-S[30], 2) if S[0] else None, 높이잃음m=round(S[31]-S[20], 1), 요속도최대=round(np.degrees(S[35])), 닿는속도=round(x['TD'][1], 2), 기울기=round(S[36], 1)))
    R['순항에서 모터 잃은 뒤 착지'] = '호버 착지는 "호버 30 m" 줄과 같음 (알아챔 0 이라도 뒤 모터는 못 버팀). 아래 활공 착지 참고'
    save('F5', R, [dict(tag=x['tag'], S=x['S'], TD=x['TD'][:14]) for x in r]); [print(k, {a: [(q['모터'], q['결과'], q['높이잃음m']) for q in b] for a, b in v.items()} if isinstance(v, dict) else v) for k, v in R.items()]
def F6():
    J = [dict(tag=[p, nm], plant=dict(payload=p, soc=.35), fly=dict(start='cruise', h=60., T=120., prog=(2, -1, -1, 3, 1, 1), fl=(4, 2, 5., .5, 0), wind=w, seed=SEED)) for p in (0., .32) for nm, w in (('바람 0', (0, 0, 0, 0)), ('맞바람 5', (-5, 0, 5, 1)), ('뒤바람 5', (5, 0, 5, 1)), ('옆바람 5', (0, 5, 5, 1)))]; r = pmap(J, chunk=2); R = {f"짐 {int(x['tag'][0]*1000)} g, {x['tag'][1]}": dict(잃음=x['S'][0], 착지=bool(x['S'][29]), 활공중가장느린kmh=round(x['S'][18]*KM, 1), 받음각최대=round(x['S'][34], 1), 높이잃음_뒤로m=round(x['S'][31]-x['S'][20], 1) if not x['S'][29] else '착지함', 닿는속도=round(x['TD'][1], 2), 기울기=round(x['TD'][3], 1), 쓴전기몫_합=round(.35+x['y'][21]/5., 2), 모터최대몫=round(x['S'][14], 2)) for x in r}
    J = [dict(tag=[p, v], plant=dict(payload=p), fly=dict(start='cruise', h=40., T=60., prog=(2, -1, -1, 3, 0, 0), fl=(4, 2, 1., .1, 0), seed=SEED)) for p in (0., .32) for v in (0,)]; r2 = pmap(J); R['리프트도 못 쓸 때 활공 착지 (바람 0)'] = {f"짐 {int(x['tag'][0]*1000)}": dict(내려오는속도=round(max(x['TD'][1], x['S'][33]), 2), 앞으로kmh=round(x['S'][18]*KM, 1), 잃음코드=x['S'][0]) for x in r2}; save('F6', R, [dict(tag=x['tag'], S=x['S'], TD=x['TD'][:14]) for x in r+r2]); print(json.dumps(R, ensure_ascii=False, default=float))
def F6R():
    """고친 F6 을 새 조건에서: 무작위 200번 (PREREG 12-25 03:06)"""
    rng = np.random.default_rng(SEED+7); J = []
    for i in range(200):
        j = mission(i, rng, (0., .32)[i % 2]); q = dict(높이=rng.uniform(40, 100), soc=rng.uniform(.2, .5), 알아챔=rng.uniform(.2, 1.), 때=rng.uniform(3, 8)); f = j['fly']; J.append(dict(tag=j['tag']+[q], plant=dict(j['plant'], soc=q['soc']), ctl=j['ctl'], fly=dict(start='cruise', h=q['높이'], T=180., prog=(2, -1, -1, 3, 1, 1), fl=(4, 2, q['때'], q['알아챔'], 0), wind=f['wind'], seed=SEED+7000+i)))
    r = pmap(J); C = {k: [] for k in ('잃음 없음', '땅에 멈춤', '닿는 속도 2.13 이하', '기울기 15도 이하', '전기 80 % 이하')}; v = []
    for x, j in zip(r, J):
        S = x['S']; e = j['plant']['soc']+x['y'][21]/5.; v.append((x['TD'][1], x['TD'][3], e, S[14])); [C[k].append(bool(b)) for k, b in zip(C, (S[0] == 0, S[29], x['TD'][1] <= 2.13, x['TD'][3] <= 15, e <= .8))]
    A = np.array(list(C.values())); n = len(r); k = int(A.all(0).sum()); v = np.array(v); R = dict(n=n, 전부합격=k, 전부합격_95구간=wil(k, n), 항목별={q: int(sum(b)) for q, b in C.items()}, 닿는속도=pct(v[:, 0], (5, 50, 95, 100)), 기울기=pct(v[:, 1], (5, 50, 95, 100)), 전기몫=pct(v[:, 2], (5, 50, 95, 100)), 불합격=[r[i]['tag'] for i in np.where(~A.all(0))[0]][:20])
    save('F6R', R, [dict(tag=x['tag'], S=x['S'], TD=x['TD'][:14]) for x in r]); print(json.dumps(R, ensure_ascii=False, default=float))
def F8():
    J = [dict(tag=[p, s, kt, u], plant=dict(payload=p, soc=s, kt=kt), ctl={}, fly=dict(h=10., T=25., score=10., wind=(0, u, 0, 0), seed=SEED)) for p in (0., .32) for s in (.2, .5, .8, .9) for kt in (1., .9) for u in (0, 5, 8)]; r = pmap(J); R = {}
    for x in r: p, s, kt, u = x['tag']; P = plant_(payload=p, soc=s, kt=kt); S = x['S']; T = S[7]; R[f"짐 {int(p*1000)} g, 쓴 몫 {s}, 추력 {int(kt*100)} %, 옆바람 {u} m/s"] = dict(합격=okh(S), 걸린것=why(S), 전압=round(S[26], 2), 모터평균몫=round(S[24]/T, 2), 추력무게비_80pct=round(4*tmax(P, S[26], .8)/P.m/G, 2), 추력무게비_100pct=round(4*tmax(P, S[26], 1.)/P.m/G, 2))
    save('F8', R, [dict(tag=x['tag'], S=x['S']) for x in r]); [print(k, v) for k, v in R.items()]
def F9():
    J = [dict(tag=[m, d, s, i], fly=dict(start=m, h=10. if m == 'hover' else 60., T=30., score=5., prog=(0, -1, -1, 2, 1, 0) if m == 'hover' else (2, -1, -1, 2, 1, 0), delay=int(d/2.5), sdelay=int(s/2.5), wind=(-3.5, 0, 3.5, 1), seed=SEED+i)) for m in ('hover', 'cruise') for d in (10, 20, 40, 60, 80, 100, 120, 160) for s in (10, 60) for i in range(10)]; r = pmap(J); R = {}
    for m in ('hover', 'cruise'):
        for s in (10, 60):
            for d in (10, 20, 40, 60, 80, 100, 120, 160): S = np.array([x['S'] for x in r if x['tag'][:3] == [m, d, s]]); R[f"{'호버' if m == 'hover' else '순항'}, 지연 {d} ms, 서보 {s} ms"] = dict(잃음=f'{int((S[:, 0] != 0).sum())}/10', 기울기rms=round(float(np.sqrt(S[:, 10]/np.maximum(S[:, 7], .1)).mean()), 2), 기울기최대=round(float(S[:, 2].max()), 1), 합격=int(sum(okh(q) for q in S)) if m == 'hover' else None)
    X = {}
    for d in (10, 20, 40, 60, 80, 100, 120, 160):
        y = y0(pos=(0, 0, -10), eul=(10, 0, 0), lift=420.); _, S, TD, L = fly(plant_(), ctl0(), T=8, y=y, every=1, delay=int(d/2.5)); X[f'{d} ms'] = dict(잃음=S[0], 반대로넘침deg=round(-L[:, 7].min(), 1), 뒤4초_구름각속도rms_dps=round(float(np.sqrt((L[1600:, 10]**2).mean())), 2))
    R['추가 (사후): 구름 10도에서 되돌아오기'] = X
    save('F9', R, [dict(tag=x['tag'], S=x['S']) for x in r]); [print(k, v) for k, v in R.items()]
if __name__ == '__main__':
    for n in (sys.argv[1:] if sys.argv[1] != 'all' else ['F2', 'F3', 'F4', 'F5', 'F6', 'F6R', 'F8', 'F9']): t = time.time(); print('=====', n, flush=True); globals()[n](); print(n, round(time.time()-t), 's', flush=True)
