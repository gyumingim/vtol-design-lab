"""여러 치수를 같이 바꾼 것 가운데 제약을 다 지키는 가장 좋은 것 + 날개 끝 실속 순서 + 짝 불확실성. python combo.py -> results/combo.json"""
import shape as sh, opt, mc, numpy as np, json, itertools, multiprocessing as mp, datetime
SPB, CHB = (1.9, 2., 2.1, 2.2, 2.3, 2.4), (.19, .204, .21, .22, .23)
def f(q): b, c, l, h, v, d = q; r = opt.best(b, c, l, ('A', h, v), dl=d); r['q'] = q; return r
def g_(q, i=None, o=None): b, c, l, h, v, d = q; return opt.bestg(b, c, l, ('A', h, v), dl=d)
def m1(a):
    q, p, o, i = a; r = []
    for x in (q, None):
        h = sh.build(*q[:3], ('A', *q[3:5]), o, i, dl=q[5], wm=p['wm']) if x else sh.build(2., .204, wm=p['wm']); m = sh.mission(h, h['mp'], h['xp'], p); r.append((m['km'], m['임무분'], sh.mission(h, h['mp'], h['xp'], p, 69)['km']))
    return 100*(np.array(r[0], float)/np.array(r[1], float)-1)
def tip(b, c, l):      # 실속 때 자리별 양력 / 그 자리 최대 양력: 1 에 가까운 곳이 먼저 실속
    L = sh.al.LLT(b, sh.cof(b, c, l), lambda y: -2*max(0, (y-sh.YK)/(b/2-sh.YK)), 60); T, D = sh.strips(.5, 14.8*L.c/sh.NU); mx = T[:, (sh.A2 > 0) & (sh.A2 < 18)].max(1); k = np.arange(60); gg = None
    look = lambda ae, y: T[k, np.clip(((ae+30)/.5).astype(int), 0, len(sh.A2)-1)]
    for a in np.arange(4, 16, .5):
        r = L.solve(a, look, x0=gg, it=300, rel=.35); gg = r['g']; s = r['cl']/mx; h = L.y > 0
        if s.max() > .97: return dict(먼저실속_y=float(abs(L.y[int(np.argmax(s))])), 에일러론가운데_몫=float(np.interp(.76*b/2, L.y[h], s[h])), 끝시위mm=c*l*1e3, 끝_레이놀즈=float(14.8*c*l/sh.NU))
if __name__ == '__main__':
    J = list(itertools.product(SPB, CHB, (1., .8, .6), (1., 1.15, 1.3, 1.5), (.8, 1.), (0., 50., 100.)))
    with mp.Pool(5) as Po:
        R = Po.map(f, J, chunksize=12); ok = sorted([r for r in R if not r['bad']], key=lambda r: -r['km']); b = opt.rows(sh.g0)
        for r in ok[:8]: print(r['q'], r['out'], f"m{r['m']:.2f} bal{r['bal']:.0f} km{100*(r['km']/b['km']-1):+.1f}% 분{100*(r['임무분']/b['임무분']-1):+.1f}% Vs{r['Vs']:.1f} At{r['At']:.4f} G{r['Gam']:.0f} 떨림{r['여유']['C5_떨림']:.0f}")
        S = [ok[0]]+[next(r for r in ok if r['b'] == 2. and r['c'] == .204 and r['lam'] == 1.)]+[next(r for r in ok if r['b'] == 2. and r['c'] == .204 and r['lam'] == 1. and r['q'][3:] == (1.3, 1., 0.))]; O = []
        for r in S: g = g_(r['q']); d = np.array(Po.map(m1, [(r['q'], p, g['out'], g['inn']) for p in mc.P], chunksize=20)); O.append(dict(q=r['q'], row=r, km=np.percentile(d[:, 0], (5, 50, 95)).tolist(), 분=np.percentile(d[:, 1], (5, 50, 95)).tolist(), km69=np.percentile(d[:, 2], (5, 50, 95)).tolist())); print(r['q'], r['out'], np.round(O[-1]['km'], 1), np.round(O[-1]['분'], 1), np.round(O[-1]['km69'], 1), {k: round(v, 2) for k, v in r['여유'].items()})
    T = {f'{b} {c} {l}': tip(b, c, l) for b, c, l in ((2., .204, 1.), (2., .204, .8), (2., .204, .6))}; [print(k, v) for k, v in T.items()]
    # 무게추만 줄이기 (형상 그대로)
    B = []
    for w in (150, 110, 80, 40, 0):
        g = dict(sh.g0, bal=float(w)); M = sh.mass(g); m, x = sh.tot(M); g.update(M=M, m=m, xcg=x, mp=m+.324, xp=(m*x+.324*sh.XPAY)/(m+.324)); z = sh.mission(g, g['mp'], g['xp'], sh.NOM); B.append(dict(무게추=w, m=m, 뒤한계까지=309.24-16.32-x, 정적여유=(309.24-x)/2.04, km=100*(z['km']/b['km']-1), 분=100*(z['임무분']/b['임무분']-1), 추력무게=4*3276/g['mp']/1e3)); print({k: round(float(v), 2) for k, v in B[-1].items()})
    json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 상위=ok[:20], 짝=O, 끝실속=T, 무게추=B, 본수=len(R), 지킨수=len(ok)), open(sh.H/'results/combo.json', 'w', encoding='utf8'), ensure_ascii=False, default=float)
