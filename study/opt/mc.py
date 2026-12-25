"""짝 불확실성 (400 표본) + 한 가지씩 바꾸기. python mc.py -> results/mc.json, results/one.json"""
import shape as sh, opt, numpy as np, json, datetime, multiprocessing as mp
N = 400
def draw(seed=20261225):
    r = np.random.default_rng(seed); u = lambda a, b: r.uniform(a, b); o = []
    for _ in range(N):
        pa, A = u(0, 1), u(.0017, .0054); o.append(dict(surf=u(0, 1), leg=u(.7, 1.2), mot=u(.5, .95)/.65, joint=u(.6, 1.5), prop=(A*pa+.0003*(1-pa))/.0019, fus=u(.85, 1.4), misc=u(.5, 2.5), ind=u(.95, 1.10), clm=u(.93, 1.05), wm=u(.9, 1.2), eta=u(.50, .60), hov=u(.93, 1.10), bat=u(.88, 1.)))
    return o
P = draw(); SP = [1.6, 1.7, 1.8, 1.9, 2.0, 2.1, 2.2, 2.3, 2.4, 2.5]
CASE = [(f'폭 {b:.1f} m, 시위 204', (b, .204, 1., 'A')) for b in SP]+[('2.0 m 테이퍼 0.6, 꼬리 그대로', (2., .204, .6, 'B')), ('2.0 m 테이퍼 0.8, 꼬리 그대로', (2., .204, .8, 'B')), ('2.0 m 시위 190 테이퍼 0.8', (2., .19, .8, 'B')), ('2.0 m 시위 180', (2., .18, 1., 'B')), ('1.9 m 테이퍼 0.6', (1.9, .204, .6, 'B')), ('2.2 m 시위 220 테이퍼 0.6 (제약 어김)', (2.2, .22, .6, 'B')), ('2.4 m 시위 220 테이퍼 0.6 (제약 어김)', (2.4, .22, .6, 'B'))]
def run(k):
    n, q = CASE[k]; g = opt.bestg(*q); o = []
    for p in P: h = sh.build(*q[:3], q[3], g['out'], g['inn'], wm=p['wm']); m = sh.mission(h, h['mp'], h['xp'], p); f = sh.mission(h, h['mp'], h['xp'], p, 69); o.append([m['km'], m['임무분'], f['km'], m['Vs']])
    r = opt.rows(g); return n, np.array(o, float), r
def one():
    b = opt.rows(sh.g0); R = []
    def add(n, g, note=''): r = opt.rows(g); R.append(dict(이름=n, km=100*(r['km']/b['km']-1), 분=100*(r['임무분']/b['임무분']-1), km69=100*(r['km69']/b['km69']-1), 무게g=(r['m']-b['m'])*1e3, 실속=r['Vs']-b['Vs'], 추력무게=r['여유']['C1_추력무게80'], 착지=r['여유']['C4_착지스파'], 옆바람=r['옆바람지수'], 어김=r['bad'], 말=note)); print({k: (round(float(v), 2) if isinstance(v, (int, float)) else v) for k, v in R[-1].items()}, flush=True)
    B = lambda **k: sh.build(2., .204, 1., k.pop('rule', 'A'), **k)
    add('지금', B())
    for i in (0., 1., 3., 4., 5.): add(f'날개 붙임각 {i:g}도 (지금 2)', B(inc=i))
    for d in (-50, 50, 100, 150): add(f'꼬리 {d:+d} mm (넓이는 같은 부피비로)', B(dl=float(d)))
    for d in (50, 100): add(f'꼬리 {d:+d} mm (넓이 그대로)', B(dl=float(d), rule='B'))
    for h, v in ((.85, 1.), (1.15, 1.), (1.3, 1.), (1., .8), (1., 1.2)): add(f'꼬리 부피비 수평 x{h} 수직 x{v}', B(rule=('A', h, v)))
    for d in (-40., 40.): g = B(); g['dy'] = d; g['M'] = sh.mass(g); add(f'붐 간격 한쪽 {d:+.0f} mm', g)
    add('붐 뒤로 30 mm 길게', B(dboomx=30.))
    x = 1-.11*12.13/(.5*1.225*(69/3.6)**2*np.interp(4, sh.AB, sh.OT[1][:, 0, 0])); add('다리 덮개 (RANS -11 % 를 그대로 씀)', B(legk=float(x)), '덮개 무게 뺌')
    add('다리 10 mm 짧게', B(legcut=10., legk=1-.055*.5)); add('리프트 프롭 나란히 멈춤 (지금 셈은 가운데)', B(propk=.0003/.0019)); add('리프트 프롭 가로로 멈춤', B(propk=.0035/.0019))
    for f in (.9, 1.1): s = dict(sh.NOM, fus=f); m = sh.mission(sh.g0, sh.g0['mp'], sh.g0['xp'], s); print('몸통 저항 x', f, 100*(m['km']/b['km']-1)); R.append(dict(이름=f'몸통 저항 x{f}', km=100*(m['km']/b['km']-1), 분=100*(m['임무분']/b['임무분']-1)))
    for w in (-.2, -.1, .1): m = sh.mission(sh.g0, sh.g0['mp']+w, sh.g0['xp'], sh.NOM); R.append(dict(이름=f'무게 {w*1e3:+.0f} g', km=100*(m['km']/b['km']-1), 분=100*(m['임무분']/b['임무분']-1))); print(R[-1])
    return R
if __name__ == '__main__':
    st = datetime.datetime.now().isoformat(timespec='seconds'); (sh.H/'results/one.json').write_text(json.dumps(dict(made=st, rows=one()), ensure_ascii=False, indent=1, default=float), encoding='utf8')
    with mp.Pool(5) as Po: Q = Po.map(run, range(len(CASE)), chunksize=1)
    A0 = next(a for n, a, r in Q if n.startswith('폭 2.0')); R = []
    for n, a, r in Q:
        d = 100*(a/A0-1); pc = lambda i: [float(v) for v in np.percentile(d[:, i], (5, 50, 95))]; R.append(dict(이름=n, 무게=r['m'], 관=r['out'], 속관=r['inn'], km차pct=pc(0), 분차pct=pc(1), km69차pct=pc(2), 실속차=[float(v) for v in np.percentile(a[:, 3]-A0[:, 3], (5, 50, 95))], km=[float(v) for v in np.percentile(a[:, 0], (5, 50, 95))], 분=[float(v) for v in np.percentile(a[:, 1], (5, 50, 95))], 표본10넘음=float((d[:, 0] > 10).mean()), 어김=r['bad'], 여유=r['여유'])); q = R[-1]; print(n, f"m{q['무게']:.2f} {q['관']} {q['속관']}", 'km%', np.round(q['km차pct'], 1), '분%', np.round(q['분차pct'], 1), 'km69%', np.round(q['km69차pct'], 1), q['어김'])
    Z = np.array([a[:, 0] for n, a, r in Q[:len(SP)]]); Zt = np.array([a[:, 1] for n, a, r in Q[:len(SP)]]); fl = lambda Z, k: [float(b) for b, z in zip(SP, Z.T[0:].T) if np.median(z[:]) >= .98*np.median(Z[:k], 1).max()]
    print('2 % 안 (전체 1.6~2.5)', fl(Z, len(SP)), fl(Zt, len(SP))); (sh.H/'results/mc.json').write_text(json.dumps(dict(made=st, n=N, 씨앗=20261225, rows=R, 표본별_가장좋은폭_제약무시=[float(SP[i]) for i in Z.argmax(0)]), ensure_ascii=False, indent=1, default=float), encoding='utf8')
