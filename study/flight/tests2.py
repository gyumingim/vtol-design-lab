"""2차 시험 (PREREG 6절): 기준 0도 와 새 후보 (cand.json) 짝 비교. python tests2.py T1 T2 ... | all -> results2/<ID>.json (+ raw). 일꾼 2개.
판정용 씨앗 6,000,000번대부터. 이득 = gains2.json (모양마다 따로, 맞춤용 3,000,000번대로 맞춤)."""
import pin, sys, zlib; from tests import *; from tests import _B; import landing as LD
S2 = int(os.environ.get('SEED2', 6_000_000)); O = H/'results2'; O.mkdir(exist_ok=True); CF = json.loads((H/'cand.json').read_text(encoding='utf8')); NEW = CF['새이름']; TN = CF['새기울임']; PK = CF['고른기울임']; SH = {'0도': 0., NEW: TN}      # 후보와 요 계수 범위는 cand.json 한 곳
def G2(): return json.loads((H/'gains2.json').read_text(encoding='utf8'))['gains']
_C = {}
def ctl2(t, pay=0.):
    k = (t, pay)
    if k not in _C: P = plant_(tilt=t, payload=pay); _C[k] = ctl(P, _B['a'], G2()[NEW if t == TN else '0도'])
    return _C[k]
def one2(j):
    P = plant_(**j['plant']) if j.get('keep') else build(aero=_B.setdefault('a', load_aero()), **j['plant']); k = dict(j['fly']); k.setdefault('noise', SENS.tolist()); y, S, TD, _ = fly(P, ctl2(j['plant'].get('tilt', 0.), j['plant'].get('payload', 0.)), **k); return dict(tag=j['tag'], S=S.tolist(), TD=TD.tolist(), Ah=float(y[21]))
def pm(J, chunk=8):
    with mp.Pool(pin.NW) as p: return p.map(one2, J, chunksize=chunk)
def sd(*a): return S2+zlib.crc32(repr(a).encode()) % 900_000      # 모양은 안 넣음 = 짝 비교
def rg(*a): return np.random.default_rng(sd(*a))
def terr(r): return r.uniform(-1, 1, 8).tolist()      # 모터마다 바깥·앞뒤 각도 오차 ±1도
def wnd(u, a, w20=None, prof=1): return (-u*np.cos(np.radians(a)), -u*np.sin(np.radians(a)), u if w20 is None else w20, prof)      # a = 불어 오는 방향
def grow(S): return bool((S[41] > 1.2*S[40] and S[41] > 2) or (S[43] > 1.2*S[42] and S[43] > 2))
def sv(n, R, raw=None):
    a = load_aero(); meta = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 공력=dict(sha=a['sha'], 만든시각=a['made'], 판=a['ver']), 이득='gains2.json', 씨앗=S2, 스크립트='tests2.py '+n, 계획='PREREG.md 6·7절'); (O/f'{n}.json').write_text(json.dumps(dict(meta=meta, **R), ensure_ascii=False, indent=1, default=float), encoding='utf8')
    if raw is not None:
        import gzip; (O/f'raw_{n}.json.gz').write_bytes(gzip.compress(json.dumps([dict(tag=x['tag'], S=[round(float(v), 4) for v in x['S']], TD=[round(float(v), 4) for v in x['TD'][:14]]) for x in raw], ensure_ascii=False, default=float).encode(), mtime=0))
    print(n, json.dumps(R, ensure_ascii=False, default=float)[:6000], flush=True)
CN = CF['요계수']; CMID, CLO, CHI = list(CN)      # 이름: 표 가운데 값에 곱하는 배율
D12 = range(0, 360, 30)
def T1():
    """일정한 바람, 기수 고정"""
    U = range(4, 17); J = [dict(tag=[s, c, p, a, u], keep=1, plant=dict(tilt=t, payload=p, cn90=CN[c]), fly=dict(h=10., T=40., score=10., wind=wnd(u, a, 0, 0), seed=sd('T1', a, u))) for s, t in SH.items() for c, p in ((CMID, 0.), (CMID, .32), (CLO, 0.), (CHI, 0.)) for a in D12 for u in U]; r = pm(J, 13); D = {tuple(x['tag']): x['S'] for x in r}; R = {}
    for s, t in SH.items():
        for c, p in ((CMID, 0.), (CMID, .32), (CLO, 0.), (CHI, 0.)):
            q = {}
            for a in D12:
                L, w = 3, None
                for u in U:
                    S = D[(s, c, p, a, u)]; b = why(S)+(['흔들림 커짐'] if grow(S) else [])
                    if b: w = b; break
                    L = u
                q[a] = dict(버팀kmh=round(L*KM), 걸린것=w)
            v = {a: x['버팀kmh'] for a, x in q.items()}; P = plant_(tilt=t, payload=p, cn90=CN[c]); R[f'{s}, 요 계수 {c}, 짐 {int(p*1000)}'] = dict(가장약한kmh=min(v.values()), 그방향=[a for a in v if v[a] == min(v.values())], 방향별=q, 정적kmh={a: round(TR.limit(P, a+180, vmax=16.)[0]*KM) for a in D12})
    sv('T1', dict(뜻='일정한 바람 (난류 없음), 기수 고정, 40 s. 방향 = 불어 오는 쪽. 58 = 시험한 끝', 결과=R), r)
def _t2(name, cn, dirs, n=20, W=(2.5, 3.5, 5., 6., 7., 8., 10.), **kw):
    J = []
    for a in dirs:
        for u in W:
            for i in range(n):
                e = terr(rg('T2e', a, u, i)); J += [dict(tag=[s, a, u, i], plant=dict(tilt=t, cn90=cn, terr=e, **kw), fly=dict(h=10., T=60., score=5., wind=wnd(u, a), seed=sd('T2', a, u, i))) for s, t in SH.items()]
    r = pm(J, 10); R = {}
    for s in SH:
        q = {}
        for a in dirs:
            L = 0.; go = True; c = {}
            for u in W:
                S = [x['S'] for x in r if x['tag'][:3] == [s, a, u]]; ok = sum(okh(x) for x in S); lo = sum(x[0] != 0 for x in S); c[round(u*KM)] = [ok, lo]; go = go and ok >= .9*n and lo == 0; L = u if go else L
            q[a] = dict(버팀kmh=round(L*KM), 합격_잃음=c)
        v = [x['버팀kmh'] for x in q.values()]; R[s] = dict(가장약한kmh=min(v), 방향별=q, 잃음합={round(u*KM): f"{sum(x['S'][0] != 0 for x in r if x['tag'][0] == s and x['tag'][2] == u)}/{n*len(dirs)}" for u in W})
    sv(name, dict(뜻=f'난류 바람 (6 m 높이 평균 바람 = 난류 세기 기준), 기수 고정, 60 s, 모터 각도 오차 ±1도. 버팀 = {n}번 중 90 % 이상 합격이고 잃음 0. 합격_잃음 = 바람 km/h: [합격 수, 잃은 수]', 요계수배율=cn, 더한값=kw, 결과=R), r)
def T2(): _t2('T2', CN[CMID], D12)
def T2lo(): _t2('T2lo', CN[CLO], (60, 90, 120))
def T2hi(): _t2('T2hi', CN[CHI], (60, 90, 120, 180), cm90=.05, cl90=.015)
def T2v():
    """이륙 전부터 바람 쪽 기수 + 바람개비 돌기"""
    n = 50; J = []
    for u in (5., 7.7, 10., 12., 15.4):
        for i in range(n): q = rg('T2v', u, i); e = terr(q); y = float(q.normal(0, 10)); J += [dict(tag=[s, u, i], plant=dict(tilt=t, terr=e), fly=dict(h=10., T=60., score=5., wv=1, yaw=y, wind=wnd(u, 0), seed=sd('T2vs', u, i))) for s, t in SH.items()]
    r = pm(J, 10); R = {}
    for s in SH:
        for u in (5., 7.7, 10., 12., 15.4): S = np.array([x['S'] for x in r if x['tag'][:2] == [s, u]]); k = int((S[:, 0] != 0).sum()); g = int(((S[:, 0] == 0) & (S[:, 3] <= 2) & (S[:, 5] <= 30)).sum()); R[f'{s}, {u*KM:.0f} km/h'] = dict(잃음=f'{k}/{n}', 잃음95=wil(k, n), 자리2m_기울기30_합격=f'{g}/{n}', 최대기울기=pct(S[:, 5]), 자리m=pct(S[:, 3]), 포화몫=pct(S[:, 8]/np.maximum(S[:, 7], 1e-9)))
    sv('T2v', dict(뜻='기수를 바람 쪽 (오차 σ 10도) 으로 두고 시작 + 바람개비 돌기, 난류 60 s', 결과=R), r)
def ms(i, t, r, umax=5., prop='avg', propx=1., tag='F4'):
    pay = (0., .32)[i % 2]; j = mission(i, r, pay, tilt=t); f = dict(j['fly']); w = f['wind']; f.update(seed=sd(tag, i), yaw=float((np.degrees(np.arctan2(-w[1], -w[0]))+r.normal(0, 10)) % 360)); f.pop('noise', None); return dict(plant=dict(j['plant'], terr=terr(r), prop=prop, propx=propx), fly=f, u=j['tag'][2])
CR = ('안 잃음', '높이 손실 3 m 안', '위로 솟음 5 m 안', '받음각 < 실속각', '리프트 여유 10 % 이상', '1.2 Vs 넘어서 리프트 줄이기 시작', '끝까지 착지')
def crit(r):
    a = _B.setdefault('a', load_aero()); S = np.array([x['S'] for x in r]); Vs = np.array([a['stall']['실속kmh'][1]*np.sqrt((6.938+.354*(x['tag'][2] > 0))/6.938) for x in r]); return np.stack([S[:, 0] == 0, S[:, 11] >= -3, S[:, 12] <= 5, S[:, 13] < a['stall']['받음각'], S[:, 14] <= .9, S[:, 15]*KM >= 1.195*Vs, S[:, 29] == 1], 1), S
def summ4(r): C, S = crit(r); n = len(r); k = int(C.all(1).sum()); return dict(n=n, 모두만족=round(k/n, 3), 구간=wil(k, n), 항목별={c: round(float(C[:, i].mean()), 3) for i, c in enumerate(CR)}, 아래m=pct(S[:, 11]), 위m=pct(S[:, 12], (50, 95, 100)), 받음각=pct(S[:, 13], (50, 95, 100)), 리프트최대몫=pct(S[:, 14], (50, 95, 100)), 앞모터평균몫=pct(S[:, 22]/np.maximum(S[:, 23], .1)), Ah=pct([x['Ah'] for x in r]))
def pair(a, b):      # 짝 비교: b - a 의 차이와 95 % 구간 (짝 부트스트랩)
    d = b.astype(float)-a.astype(float); r = np.random.default_rng(1); q = [d[r.integers(0, len(d), len(d))].mean() for _ in range(2000)]; return dict(차이pct=round(100*d.mean(), 1), 구간=[round(100*float(v), 1) for v in np.percentile(q, (2.5, 97.5))], 좋아짐=int((d > 0).sum()), 나빠짐=int((d < 0).sum()))
def T3():
    """천이 한 바퀴 짝 비교: 바람 0~18 km/h"""
    J = []
    for i in range(500):
        for s, t in SH.items(): m = ms(i, t, rg('T3', i)); J.append(dict(tag=[s, i, m['plant']['payload'], m['u']], plant=m['plant'], fly=m['fly']))
    r = pm(J, 6); q = {s: [x for x in r if x['tag'][0] == s] for s in SH}; C = {s: crit(q[s])[0] for s in SH}; R = {s: summ4(q[s]) for s in SH}; R.update({f'{s}, 짐 {p}': summ4([x for x in q[s] if (x['tag'][2] > 0) == (p > 0)]) for s in SH for p in (0, 320)}); R['짝 차이 (새 모양 - 0도)'] = dict(모두만족=pair(C['0도'].all(1), C[NEW].all(1)), **{c: pair(C['0도'][:, i], C[NEW][:, i]) for i, c in enumerate(CR)}); sv('T3', dict(결과=R), r)
def T3p():
    """멈춘 리프트 프롭 방향: 순항·천이 여유"""
    from cruise import trim
    V = {'나란히': dict(prop='along'), '평균': dict(prop='avg'), '가로 x0.5': dict(prop='across', propx=.5), '가로': dict(prop='across'), '가로 x1.55': dict(prop='across', propx=1.55)}; R = {}; J = []
    for n, v in V.items():
        P = build(tilt=PK, **v); T = [trim(P, k/3.6) for k in range(58, 112, 2)]; ok = [x['속도kmh'] for x in T if x['듀티'] <= 1 and x['잔차'] < .05 and x['모터전류A'] <= 50]; a = trim(P, 19.17); R[n] = dict(순항69kmh=dict(듀티=a['듀티'], 전기W=a['배터리W']), 최고kmh_23V=max(ok, default=None))
        for i in range(100): m = ms(i, PK, rg('T3p', i), tag='T3p', **v); J.append(dict(tag=[n, i, m['plant']['payload'], m['u']], plant=m['plant'], fly=m['fly']))
    r = pm(J, 6); [R[n].update(천이=summ4([x for x in r if x['tag'][0] == n])) for n in V]; sv('T3p', dict(뜻=f'모두 {PK:g}도 모양 (고른 것), 앞 프롭 10x7E', 결과=R), r)
SI = {'호버': None, '가기 천이 실속의 50 %': .5, '가기 천이 실속의 80 %': .8}
def T4():
    """리프트 모터 1개 정지 -> 착지까지"""
    n = 20; J = []; MN = ('앞오른쪽', '뒤왼쪽', '앞왼쪽', '뒤오른쪽')
    for k, f in SI.items():
        for m in range(4):
            for d in (.1, .3):
                for i in range(n):
                    q = rg('T4', k, m, d, i); u = 5*np.sqrt(q.uniform()); a = q.uniform(0, 360); p = (0., .32)[i % 2]; e = terr(q); y = float((a+q.normal(0, 10)) % 360)
                    for s, t in SH.items(): J.append(dict(tag=[s, k, MN[m], d, i], plant=dict(tilt=t, payload=p, terr=e), fly=dict(h=30. if f is None else 60., T=70. if f is None else 160., yaw=y, wind=wnd(u, a), prog=(0, 8., -1, 2, 1, 1) if f is None else (0, 3., 5., 3., 0, 1), fl=(m, 0, 3., d, 0) if f is None else (m, 1, f*14.44, d, 1), seed=sd('T4s', k, m, d, i))))
    r = pm(J, 6); ok = lambda x: x['S'][0] == 0 and x['TD'][0] > 0 and x['TD'][1] <= 2.13 and x['TD'][3] <= 15; R = {}
    for k in SI:
        for d in (.1, .3):
            for s in SH: R[f'{k}, 알아챔 {d} s, {s}'] = {m: f"{sum(ok(x) for x in r if x['tag'][:4] == [s, k, m, d])}/{n}" for m in MN}
    v = {s: np.array([ok(x) for x in r if x['tag'][0] == s]) for s in SH}; R['모두'] = {s: f'{int(v[s].sum())}/{len(v[s])}' for s in SH}; R['짝 차이 (새 모양 - 0도)'] = pair(v['0도'], v[NEW]); sv('T4', dict(뜻='살아남음 = 땅에 2.13 m/s·기울기 15도 안으로 닿고 안 넘어짐. "떠 있음" 은 안 셈', 결과=R), r)
def T5a():
    """착지 짝 비교, 센서 보통"""
    N = 2000; R = {}; X = {}
    with mp.Pool(pin.NW) as pool:
        for s, t in SH.items(): X[s] = LD.batch2(range(N), t, 'nom', pool)
    for s in SH: q = LD.summ(X[s]); R[s] = dict(못내려옴=q['못내려옴'], 비율=q['비율'], **{c: {a: round(q[c]['백분위'][a], 3) for a in ('50', '95', '99')}|dict(최대=q[c]['최대']) for c in ('v_down', 'v_side', 'tilt_deg', 'foot_peak_N')})
    sv('T5a', dict(n=N, 결과=R))
def T5b():
    """착지 + 추정기 오차 (고른 모양)"""
    N = 2000; R = {}; X = {}
    with mp.Pool(pin.NW) as pool:
        for c in ('est', 'est2'): X[c] = LD.batch2(range(N), PK, c, pool)
    for c, nm in (('est', '추정기 오차 보통'), ('est2', '추정기 오차 2배')): q = LD.summ(X[c]); R[nm] = dict(못내려옴=q['못내려옴'], 비율=q['비율'], 자리오차m=[round(float(v), 2) for v in np.percentile(X[c][:, LD.ix['pos_err_m']], (50, 95, 99))], 기울임=PK, **{k: {a: round(q[k]['백분위'][a], 3) for a in ('50', '95', '99')}|dict(최대=q[k]['최대']) for k in ('v_down', 'v_side', 'tilt_deg', 'foot_peak_N')}); LD.savecsv(X[c], f'landing_samples_{c}')
    sv('T5b', dict(n=N, 뜻='LD.EST 의 분포 (모두 추정)', 결과=R))
def T6():
    """지연 (새 이득), 각도 오차 최악 조합 (정적)"""
    R = {}
    for s, t in SH.items():
        P = plant_(tilt=t); C = ctl2(t); X = {}
        for d in (10, 20, 40, 60, 80, 100):
            o = []
            for ax in (0, 1): y = y0(pos=(0, 0, -10), eul=(10, 0, 0) if ax == 0 else (0, 10, 0), lift=420.); L = fly(P, C, T=8, y=y, every=1, delay=int(d/2.5))[3]; o.append(round(float(np.sqrt((L[1600:, 10+ax]**2).mean())), 2))
            X[f'{d} ms'] = o
        R[f'{s}: 10도에서 되돌아온 뒤 4~8 s 각속도 rms (구름, 피치) 도/s'] = X; E = [dict(terr=[a, b, c, e]) for a in (-1, 1) for b in (-1, 1) for c in (-1, 1) for e in (-1, 1)]; R[f'{s}: 각도 오차 ±1도 16조합'] = dict(옆바람정적kmh_최소_최대=(lambda v: [round(min(v)*KM), round(max(v)*KM)])([min(TR.limit(plant_(tilt=t, **e), g)[0] for g in (90, 270)) for e in E]), 요여유Nm_최소=round(min(min(TR.margin(plant_(tilt=t, **e), TR.solve(plant_(tilt=t, **e), np.zeros(3))[0])[0]) for e in E), 2))
    sv('T6', dict(결과=R))
ALL2 = ['T1', 'T2', 'T3', 'T4', 'T5a', 'T2lo', 'T2hi', 'T2v', 'T5b', 'T3p', 'T6']
if __name__ == '__main__':
    for n in (sys.argv[1:] if sys.argv[1] != 'all' else ALL2): t0 = time.time(); print('=====', n, datetime.datetime.now().strftime('%H:%M:%S'), flush=True); globals()[n](); print(n, 'DONE', round(time.time()-t0), 's', flush=True)
