"""폭마다: 제약을 다 지키는 가장 좋은 묶음 (꼬리까지 바꿈 / 꼬리 그대로), 2.0 m 묶음 다시 확인. python env.py -> results/env.json"""
import shape as sh, opt, mc, combo, verify, check, itertools, json, numpy as np, multiprocessing as mp
def h_(q): b, c, l = q; r = opt.best(b, c, l, 'B'); r['q'] = q; return r
if __name__ == '__main__':
    b0 = opt.rows(sh.g0); pc = lambda r: dict(q=r['q'], km=100*(r['km']/b0['km']-1), 분=100*(r['임무분']/b0['임무분']-1), km69=100*(r['km69']/b0['km69']-1), 무게=r['m'], 무게추=r['bal'], 떨림=r['여유']['C5_떨림'], 추력무게=r['여유']['C1_추력무게80'], 관=r['out']); O = {}
    with mp.Pool(5) as Po:
        A = Po.map(combo.f, list(itertools.product(combo.SPB, combo.CHB, (1., .8, .6), (1., 1.15, 1.3, 1.5), (.8, 1.), (0., 50., 100.))), chunksize=12); C = Po.map(h_, list(itertools.product(combo.SPB, (.17, .18, .19, .204, .21, .22, .23), (1., .8, .6))), chunksize=4)
        for n, R in (('꼬리까지 바꿈', A), ('꼬리 그대로', C)):
            for b in combo.SPB:
                k = [r for r in R if r['b'] == b and not r['bad']]
                if k: O[f'{n} {b}'] = pc(max(k, key=lambda r: r['km'])); print(n, b, {a: (round(v, 2) if isinstance(v, float) else v) for a, v in O[f'{n} {b}'].items()})
                else: print(n, b, '지키는 것 없음')
        q = (2., .22, .6, 1.3, .8, 100.); g = combo.g_(q); b1 = check.r4(sh.g0, 64/3.6, sh.g0['mp'], sh.g0['xp']); D = check.r4(g, 64/3.6, g['mp'], g['xp']); npx = sh.g0['st']['NP']+(D[3]-b1[3])*1e3; r = opt.rows(verify.fix(g, npx)); d = np.array(Po.map(verify.m2, [(q, p, g['out'], g['inn'], npx) for p in mc.P], chunksize=20))
        O['2.0 묶음'] = dict(이름='폭 2.0, 시위 220, 테이퍼 0.6 + 꼬리 바꿈', q=q, km=np.percentile(d[:, 0], (5, 50, 95)).tolist(), 분=np.percentile(d[:, 1], (5, 50, 95)).tolist(), km69=100*(r['km69']/b0['km69']-1), 앞바람=100*(r['km앞바람']/b0['km앞바람']-1), 어김=r['bad'], 여유=r['여유'], 무게=r['m'], 관=r['out'], 꼬리판mm=g['At']/.28*1e3, 꼬리각=g['Gam'], 옆바람=r['옆바람지수']); print(O['2.0 묶음'])
    json.dump(O, open(sh.H/'results/env.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1, default=float)
