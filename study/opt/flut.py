"""날개 떨림 (플러터): tools/flutter.py 의 날개 모형을 날개폭·시위·바깥 관에 맞게 바꿔 다시 풂. python flut.py -> results/flut.json. 5 % 낮은 쪽 (대칭·반대칭 중 작은 값)."""
import sys, json, pathlib, numpy as np, multiprocessing as mp
H = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(H.parents[1]/'tools'))
import psutil; psutil.Process().cpu_affinity([0, 1, 2, 3, 4, 5]); psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
SRC = (H.parents[1]/'tools/flutter.py').read_text(encoding='utf8'); a, b = SRC.index('def wing('), SRC.index('TR = dict('); WS = SRC[a:b]
REP = [('.48, .56, .64, .72, .80, .905, 1.]', '*YT]'), ('ym > .56', 'ym > YA0'), ('ym < .905', 'ym < YE'), ('a >= .56', 'a >= YA0'), ('B.dist(.409, .905, tube(D, d, .496)', 'B.dist(.409, YE, tube(D, d, YE-.409)'), ('B.dist(.75, .79', 'B.dist(.586*HB-.01, .586*HB+.02'),
       ('.0098**2', '(.0098*RC)**2'), ('ma, rc, kc = .0412, p[\'에일러론무게중심\'], .0147', 'ma, rc, kc = .0412*RC*(YA1-YA0)/.42, p[\'에일러론무게중심\']*RC, .0147*RC'), ('np.linspace(.57, .97, 9)', 'np.linspace(YA0+.01, YA1-.01, 9)'), ('np.linspace(.0525, 1, 25)', 'np.linspace(.0525, HB, 25)'), ('p[\'에일러론스프링\'], r)', 'p[\'에일러론스프링\'], r)')]
def make(b, c, fix=False):
    import flutter as F; s = WS
    for x, y in REP:
        assert x in s, x; s = s.replace(x, y)
    h, r = b/2, c/.204; N = dict(F.__dict__); k = lambda q: .259*q+.245*q*q; add = .593-k(1); d = lambda q: k(q)+add; t0 = max(.44, .98*h-.42) if fix else max(.44, .56*h); ye = .409+.496/.591*(h-.409)
    N.update(HB=h, RC=r, YA0=t0, YA1=.98*h, YE=ye, YT=sorted({round(float(v), 4) for v in (*np.linspace(.407, h, 7)[1:-1], ye, t0, h)}), C=c, XLE=182.6-.195*c*1e3, SECF=(F.SECF[0]*r*r, F.SECF[1]*r, *F.SECF[2:]), SECA=(F.SECA[0]*r*r, F.SECA[1]*r, *F.SECA[2:]))
    ed = np.linspace(.3693, h, 4); wo = .4965+(d(r)-d(1)); N['WM'] = [(.041, .1935, .1147+.1525*(k(r)-k(1))), (.1935, .3693, .1299+.1758*(k(r)-k(1)))]+[(float(p), float(q), float((q-p)*(wo+.03))) for p, q in zip(ed[:-1], ed[1:])]
    exec(s, N); return N['wing'], N
def job(q):
    import flutter as F; b, c, sp, n, fix, walls = (*q, False, 1)[:6] if len(q) == 4 else q; w, N = make(b, c, fix); o = []
    for bc in ('대칭자유', '반대칭'): kw = dict(yA=(N['YA0'], N['YA1']), walls=walls); r = F.summ(w, F.WR, n, sens=False, spar=sp, bc=bc, **kw); o.append((r['플러터_kmh']['p5'] or 360, r['발산_kmh']['p5'] or 360))
    return dict(b=b, c=c, sp=sp, 에일러론=('길이 0.42 고정' if fix else '폭 비례'), 벽=walls, p5=min(x for y in o for x in y), 대칭=o[0], 반대칭=o[1])
if __name__ == '__main__':
    BB = (1.6, 1.8, 1.9, 2.0, 2.1, 2.2, 2.4, 2.8); J = [(b, c, (14., 12.), 200, fx, wl) for c in (.18, .204, .22, .24) for fx, wl in ((False, 1), (True, 1), (True, 2)) for b in BB]
    with mp.Pool(5) as P: R = P.map(job, J, chunksize=2)
    (H/'results/flut.json').write_text(json.dumps(dict(뜻='날개 떨림 km/h, 200 표본의 5 % 낮은 쪽, 바깥 관 14/12', rows=R), ensure_ascii=False), encoding='utf8')
    print(BB); [print(c, fx, wl, [q['p5'] for q in R if q['c'] == c and q['에일러론'].startswith('길이') == fx and q['벽'] == wl]) for c in (.18, .204, .22, .24) for fx, wl in ((False, 1), (True, 1), (True, 2))]
