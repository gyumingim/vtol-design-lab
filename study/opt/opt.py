"""날개폭·시위·테이퍼·꼬리 훑기 (가운데 값). python opt.py -> results/grid.json"""
import shape as sh, numpy as np, json, itertools, datetime
FL = json.loads((sh.H/'results/flut.json').read_text(encoding='utf8'))['rows']
def flut(b, c, fix=True, wl=1):
    Q = [q for q in FL if q['에일러론'].startswith('길이') == fix and q['벽'] == wl]; cs = sorted({q['c'] for q in Q}); bs = sorted({q['b'] for q in Q}); v = [np.interp(b, bs, [next(q['p5'] for q in Q if q['b'] == x and q['c'] == y) for x in bs]) for y in cs]; return float(np.interp(c, cs, v)+min(0., c-cs[0])*(v[1]-v[0])/(cs[1]-cs[0]))      # 테이퍼는 바깥 평균 시위로 봄 (나쁜 쪽 추정)
g0 = sh.g0; OB0 = sh.outboard(g0['M']); BM0 = sum(q[1] for q in g0['M'] if q[3] == .3525); N0 = sh.nom = sh.mission(g0, g0['mp'], g0['xp'], sh.NOM); TH = lambda V: np.interp(V*3.6, [0, 50, 82], [35, 27.6, 16.])
def tc(c): return .1342*c*1e3
def rows(g, p=sh.NOM):
    m = sh.mission(g, g['mp'], g['xp'], p); f = sh.mission(g, g['mp'], g['xp'], p, 69); w = sh.mission(g, g['mp'], g['xp'], p, wind=5.); s = sh.spar(g, g['mp']); s2 = sh.spar(g, g['mp'], 2.5); ng = np.sqrt(g0['m']/g['m']); bm = sum(q[1] for q in g['M'] if abs(q[3]-.3525) < .06 and '보강관' not in q[0]); c, ct = g['c'], sh.cof(g['b'], g['c'], g['lam'])(g['b']/2); hh = g['b']*500; yo = 408.75+.839*(hh-408.75); ce = sh.cof(g['b'], c, g['lam'])(yo/1e3)
    land = 1.64*sh.INN[g['inn']][1]*OB0/sh.outboard(g['M'])/ng; hub = 1.96*BM0/bm/ng; te = sh.XSP+.8238*c*1e3; le = sh.XSP-.1762*c*1e3; Iz = sum(q[1]/1e3*(q[3]**2+((q[2]-g['xcg'])/1e3)**2) for q in g['M'])
    C = dict(C1_추력무게80=(4*3276/(g['mp']*1e3), '>=', 1.80), C2_실속=(m['Vs'], '<=', N0['Vs']+2), C3_스파=(max(s['안쪽'], s['바깥']), '<=', 200), C4_착지스파=(land, '>=', 1.5), C5_떨림=(flut(g['b'], c*(1+g['lam'])/2)*(1. if not g.get('fl') else g['fl']), '>=', 120), C6_처짐pct=(s2['처짐']/hh*100, '<=', 7.), C8_뒤원판틈=(371.6+g['dboom']-te, '>=', 9.99), C8_앞원판틈=(le-33.8, '>=', 10), C9_시위=(c*1e3, '<=', 245), C9_안쪽구멍살=((tc(c)-20.4)/2, '>=', 1.2), C9_바깥구멍살=((tc(ce)-g['out'][0]-.4)/2, '>=', 1.2), C10_Vh=(g['st']['Vh'], '>=', .40), C10_Vv=(g['st']['Vv'], '>=', .032), C10_Cnb=(g['Cnb'], '>=', .06), C11_추력저항=(TH(1.2*m['Vs']/3.6)/sh.aero_at(g, g['mp'], g['xp'], 1.2*m['Vs']/3.6, p)[0], '>=', 1.5), C12_허브=(hub, '>=', 1.8))
    bad = [k for k, (v, o, l) in C.items() if not (v >= l-1e-3 if o == '>=' else v <= l+1e-3)]
    yaw = (g['At']*np.sin(np.radians(g['Gam']))*(g['st']['lt'])*.88+.12*.0952*.669*.669)/(.0952*.669*.669)/(g['mp']/g0['mp'])
    return dict(b=g['b'], c=c, lam=g['lam'], out='%d/%d' % g['out'], inn=g['inn'], S=g['S'], m=g['m'], mp=g['mp'], bal=g['bal'], NP=g['st']['NP'], xcg=g['xcg'], At=g['At'], Gam=g['Gam'], dl=g['dl'], dboom=g['dboom'], km=m['km'], 임무분=m['임무분'], V=m['V'], Vs=m['Vs'], P=m['P'], LD=m['LD'], 호버분=m['호버분'], 호버W=m['Ph'], km69=f['km'], 임무분69=f['임무분'], D69=f['D'], km앞바람=w['km'], V앞바람=w['V'], 스파안=s['안쪽'], 스파밖=s['바깥'], 처짐pct=s2['처짐']/hh*100, 옆바람지수=yaw, Izz=Iz, 여유={k: float(v[0]) for k, v in C.items()}, bad=bad)
def struct(g):      # 구조 조건을 어긴 수 (빠름, 임무 계산 없음)
    s = sh.spar(g, g['mp']); h = g['b']*500; ce = sh.cof(g['b'], g['c'], g['lam'])((408.75+.839*(h-408.75))/1e3); ng = np.sqrt(g0['m']/g['m']); return (max(s['안쪽'], s['바깥']) > 200)+(1.64*sh.INN[g['inn']][1]*OB0/sh.outboard(g['M'])/ng < 1.5)+((tc(ce)-g['out'][0]-.4)/2 < 1.2)+(sh.spar(g, g['mp'], 2.5)['처짐']/h > .07)
def bestg(b, c, lam=1., rule='A', **k):      # 구조 조건을 넘는 가장 가벼운 관
    return min((sh.build(b, c, lam, rule, o, i, **k) for o, i in itertools.product(((12, 10), (14, 12), (16, 14), (18, 16)), sh.INN)), key=lambda g: (struct(g), g['m']))
def best(b, c, lam=1., rule='A', **k): r = rows(bestg(b, c, lam, rule, **k)); r['rule'] = str(rule); return r
def _b(q): return best(*q)
if __name__ == '__main__':
    print('지금', {k: (round(float(v), 3) if isinstance(v, (int, float)) else v) for k, v in rows(g0).items() if k != '여유'}); print({k: round(v, 3) for k, v in rows(g0)['여유'].items()})
    import multiprocessing as mp; J = [(round(b, 3), c, l, ru) for b in np.arange(1.6, 2.81, .1) for c in (.17, .18, .19, .204, .21, .22, .23, .24) for l in (1., .8, .6) for ru in ('A', 'B')]
    with mp.Pool(5) as Po: R = Po.map(_b, J, chunksize=8)
    (sh.H/'results/grid.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 지금=rows(g0), rows=R), ensure_ascii=False, default=float), encoding='utf8')
    f = lambda q: f"{q['b']:.2f} {q['c']*1e3:.0f} {q['lam']} {q['rule']} {q['out']} {q['inn']} m{q['m']:.2f} bal{q['bal']:.0f} km{q['km']:.2f} min{q['임무분']:.2f} V{q['V']:.0f} Vs{q['Vs']:.1f} km69 {q['km69']:.2f} hw{q['km앞바람']:.2f} hov{q['호버분']:.2f} L{q['LD']:.2f} {q['bad']}"
    print('--- 시위 204, 폭별'); [print(f(q)) for q in R if q['c'] == .204 and q['lam'] == 1.]
    print('--- 제약 무시 km 상위'); [print(f(q)) for q in sorted(R, key=lambda q: -q['km'])[:8]]
    print('--- 제약 무시 임무분 상위'); [print(f(q)) for q in sorted(R, key=lambda q: -q['임무분'])[:6]]
    print('--- 제약 다 지킴 km 상위'); [print(f(q)) for q in sorted([q for q in R if not q['bad']], key=lambda q: -q['km'])[:12]]
    print('--- C1 만 뺌'); [print(f(q)) for q in sorted([q for q in R if set(q['bad']) <= {'C1_추력무게80'}], key=lambda q: -q['km'])[:12]]
