"""묶음 후보 다시 확인: AVL 중립점으로 무게추를 다시 맞추고 (빠른 식 대신), r4 저항, 떨림 표본 늘림, 짝 비교 다시. python verify.py -> results/verify.json"""
import shape as sh, opt, mc, check, combo, flut, numpy as np, json, multiprocessing as mp, datetime
def fix(g, npx):      # 중립점을 바꿔 무게추 다시
    tgt = npx-.144*g['mac']*1e3-sh.SMB; m0, x0 = sh.tot(sh.mass(dict(g, bal=0.))); bal = max(0., m0*1e3*(x0-tgt)/(tgt+150)); g = dict(g, bal=bal); M = sh.mass(g); m, x = sh.tot(M); g.update(M=M, m=m, xcg=x, mp=m+.324, xp=(m*x+.324*sh.XPAY)/(m+.324), st=dict(g['st'], NP=npx)); return g
def m2(a):
    q, p, o, i, npx = a; h = fix(sh.build(*q[:3], ('A', *q[3:5]), o, i, dl=q[5], wm=p['wm']), npx); b = sh.build(2., .204, wm=p['wm']); r = [(lambda m: (m['km'], m['임무분']))(sh.mission(x, x['mp'], x['xp'], p)) for x in (h, b)]; return 100*(np.array(r[0], float)/np.array(r[1], float)-1)
def cheap(a):      # 형상 그대로, 싼 것 (짝)
    p, ch = a; g = sh.g0; z = lambda q: (lambda m: (m['km'], m['임무분']))(sh.mission(g, g['mp'], g['xp'], q)); return 100*(np.array(z({**p, **ch(p)} if callable(ch) else {**p, **ch}), float)/np.array(z(p), float)-1)
def fj(a): return a, flut.job(a[:6])
if __name__ == '__main__':
    J = [q for q in combo.itertools.product(combo.SPB, combo.CHB, (1., .8, .6), (1., 1.15, 1.3, 1.5), (.8, 1.), (0., 50., 100.))]
    with mp.Pool(5) as Po:
        R = [r for r in Po.map(combo.f, J, chunksize=12) if not r['bad']]; b0 = opt.rows(sh.g0); b1 = check.r4(sh.g0, 64/3.6, sh.g0['mp'], sh.g0['xp']); C = [('거리 가장 좋은 묶음', max(R, key=lambda r: r['km'])['q']), ('시간 가장 좋은 묶음', max(R, key=lambda r: r['임무분'])['q']), ('폭·시위 그대로, 꼬리만 (수평 1.3배, 자리 그대로)', (2., .204, 1., 1.3, 1., 0.)), ('폭·시위 그대로, 꼬리 (수평 1.3, 수직 .8, +100 mm)', (2., .204, 1., 1.3, .8, 100.)), ('폭 그대로 테이퍼 0.6, 꼬리 부피 그대로', (2., .204, .6, 1., 1., 0.))]; O = []
        for n, q in C:
            g = combo.g_(q); D = check.r4(g, 64/3.6, g['mp'], g['xp']); npx = sh.g0['st']['NP']+(D[3]-b1[3])*1e3; h = fix(g, npx); r = opt.rows(h); d = np.array(Po.map(m2, [(q, p, g['out'], g['inn'], npx) for p in mc.P], chunksize=20)); z = dict(이름=n, q=q, 관=r['out'], 중립점_빠른=g['st']['NP'], 중립점_AVL=npx, 무게추_빠른=g['bal'], 무게추_AVL=h['bal'], 무게=h['m'], 저항64_빠른=float(sh.aero_at(g, g['mp'], g['xp'], 64/3.6, sh.NOM)[0]), 저항64_r4=D[0], 가운데입력_km=100*(r['km']/b0['km']-1), 가운데입력_분=100*(r['임무분']/b0['임무분']-1), km=np.percentile(d[:, 0], (5, 50, 95)).tolist(), 분=np.percentile(d[:, 1], (5, 50, 95)).tolist(), 어김=r['bad'], 실속=r['Vs'], 꼬리판mm=g['At']/.28*1e3, 꼬리각=g['Gam'], 여유=r['여유']); O.append(z); print({k: (np.round(v, 2).tolist() if isinstance(v, (float, list)) else v) for k, v in z.items() if k != '여유'}, {k: round(v, 2) for k, v in r['여유'].items() if k in ('C1_추력무게80', 'C3_스파', 'C5_떨림', 'C10_Vv', 'C10_Cnb')}, flush=True)
        CH = []
        for n, ch in (('리프트 프롭 나란히 (비교: 아무렇게나 멈춤)', dict(prop=.0003/.0019)),): d = np.array(Po.map(cheap, [(p, ch) for p in mc.P])); CH.append(dict(이름=n, km=np.percentile(d[:, 0], (5, 50, 95)).tolist(), 분=np.percentile(d[:, 1], (5, 50, 95)).tolist())); print(CH[-1])
        d = np.array(Po.map(cheap, [(p, dict(leg=p['leg']*u)) for p, u in zip(mc.P, np.random.default_rng(3).uniform(.6, .9, len(mc.P)))])); CH.append(dict(이름='다리 덮개 (다리 저항 x0.6~0.9 추정)', km=np.percentile(d[:, 0], (5, 50, 95)).tolist(), 분=np.percentile(d[:, 1], (5, 50, 95)).tolist())); print(CH[-1])
        F = Po.map(fj, [(b, c, (14., 12.), 600, True, 1) for b, c in ((2., .204), (2.05, .204), (2.15, .204))], chunksize=1); FF = [dict(b=a[0], c=a[1], p5=r['p5'], 대칭=r['대칭'][0], 반대칭=r['반대칭'][0]) for a, r in F]; print(FF)
    json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), rows=O, 싼것=CH, 떨림600=FF), open(sh.H/'results/verify.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1, default=float)
