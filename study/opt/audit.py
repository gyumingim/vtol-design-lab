"""독립 검사 뒤 더한 값: 기준값의 범위, 추력무게 1.80 을 지키려면 뺄 짐, 같은 속도 64 km/h 비교 (저항은 r4), 무게추 0. python audit.py -> results/audit.json"""
import shape as sh, opt, mc, check, verify, combo, numpy as np, json, datetime
O = dict(made=datetime.datetime.now().isoformat(timespec='seconds')); g0 = sh.g0
a = np.array([(lambda m: (m['km'], m['임무분']))(sh.mission(b, b['mp'], b['xp'], p)) for p in mc.P for b in [sh.build(2., .204, wm=p['wm'])]], float); O['기준_5_50_95'] = dict(km=np.percentile(a[:, 0], (5, 50, 95)).tolist(), 분=np.percentile(a[:, 1], (5, 50, 95)).tolist())
lim = 4*3276/1.8; O['짐'] = {}
for b in (2., 2.1, 2.2, 2.3, 2.4): g = opt.bestg(b, .204); O['짐'][b] = dict(무게g=g['m']*1e3, 줄일짐=max(0., g['mp']*1e3-lim), 남는짐=min(290., 290-(g['mp']*1e3-lim)))
def fixed(g, D, V=64/3.6):      # 같은 속도, 저항은 r4
    Ph = sh.hoverW(g['mp'], g['xp'], g.get('dboom', 0.)); P = D*V/.55; t = (88.8-(Ph*108+P*15)/3600)/P*3600; return t*V/1e3, (t+105)/60
b1 = check.r4(g0, 64/3.6, g0['mp'], g0['xp']); r0 = fixed(g0, b1[0]); O['같은속도64'] = {'지금': r0}
for n, q in (('꼬리만, 자리 그대로', (2., .204, 1., 1.3, 1., 0.)), ('꼬리만, 100 mm 뒤', (2., .204, 1., 1.3, .8, 100.)), ('묶음 2.0', (2., .22, .6, 1.3, .8, 100.)), ('묶음 2.1/210', (2.1, .21, .8, 1.3, .8, 100.)), ('묶음 2.1/230', (2.1, .23, .6, 1.3, .8, 100.))):
    g = combo.g_(q); npx = g0['st']['NP']+(check.r4(g, 64/3.6, g['mp'], g['xp'])[3]-b1[3])*1e3; h = verify.fix(g, npx); D = check.r4(h, 64/3.6, h['mp'], h['xp'])[0]; r = fixed(h, D); O['같은속도64'][n] = dict(저항=D, km=100*(r[0]/r0[0]-1), 분=100*(r[1]/r0[1]-1))
h = dict(g0, bal=0.); M = sh.mass(h); m, x = sh.tot(M); h.update(M=M, m=m, xcg=x, mp=m+.324, xp=(m*x+.324*sh.XPAY)/(m+.324)); D = check.r4(h, 64/3.6, h['mp'], h['xp'])[0]; r = fixed(h, D); O['같은속도64']['무게추 0'] = dict(저항=D, km=100*(r[0]/r0[0]-1), 분=100*(r[1]/r0[1]-1))
O['무게추_옮겨서_줄임'] = {n: w*d/(279.8+150) for n, w, d in (('앞 리프트 ESC 52 g 를 300 mm 앞으로', 52, 300), ('폰 177 g 을 100 mm 앞으로', 177, 100))}
(sh.H/'results/audit.json').write_text(json.dumps(O, ensure_ascii=False, indent=1, default=float), encoding='utf8'); print(json.dumps(O, ensure_ascii=False, indent=1, default=float))
import flut
O['벽2줄_떨림_2.4m'] = {f'바깥 관 {s[0]:.0f}/{s[1]:.0f}': flut.job((2.4, .204, s, 600, True, 2))['p5'] for s in ((14., 12.), (16., 14.))}; O['벽2줄_떨림_2.4m']['표본'] = 600; print(O['벽2줄_떨림_2.4m'])
(sh.H/'results/audit.json').write_text(json.dumps(O, ensure_ascii=False, indent=1, default=float), encoding='utf8')
