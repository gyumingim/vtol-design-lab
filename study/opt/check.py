"""빠른 모델 확인: aero_model_r4 를 다른 형상으로 바꿔 균형 비행 저항, AVL 중립점, 종이 계산. python check.py -> results/check.json"""
import shape as sh, opt, numpy as np, json; from shape import am, al
al.WORK.mkdir(exist_ok=True)
def r4(g, V, m, x):
    w = dict(am.W, b=g['b'], c=g['c'], ct=g['c']*g['lam'], xle=(sh.XSP-.1762*g['c']*1e3)/1e3); am._L.clear(); t0 = dict(am.T); am.T.update(s=g['At']/.28, G=g['Gam'], xte=.99+g['dl']/1e3); cg0 = am.CG.copy(); am.CG[0] = (x-sh.NOSE)/1e3; q = .5*am.RHO*V*V*sh.S0; a, e = 3., 0.; W = m*am.G
    for i in range(30):
        f = lambda a, e: (lambda r: np.array([r['CL']+r['CD']*np.tan(np.radians(a))-W/q, r['Cm']+r['CD']*.0143/.204]))(am.total(a, V=V, ele=e, cfg=dict(W=w))); f0 = f(a, e); J = np.c_[f(a+.2, e)-f0, f(a, e+.5)-f0]/np.array([.2, .5]); d = np.clip(np.linalg.solve(J, -f0), -4, 4)*(1. if i < 6 else .5); a += d[0]; e += d[1]
        if abs(d).max() < 2e-3: break
    D = am.total(a, V=V, ele=e, cfg=dict(W=w))['CD']*q; txt = al.avl_text(dict(w, S=g['S'], c=g['mac']), am.T, ref=(am.CG[0], .0574)); xn = al.avl(txt, [dict(a=3.)])[0].get('Xnp'); am.T.clear(); am.T.update(t0); am.CG[:] = cg0; am._L.clear(); return float(D), float(a), float(e), xn
R = []
if __name__ == "__main__":
    for b, c, l, ru in ((2., .204, 1., 'B'), (1.7, .204, 1., 'A'), (2.4, .204, 1., 'A'), (2., .204, .6, 'B'), (2.2, .204, .8, 'A'), (2., .24, 1., 'A'), (2.8, .18, .6, 'B')):
        g = opt.bestg(b, c, l, ru); v = []
        for V in (64, 69):
            D = r4(g, V/3.6, g['mp'], g['xp']); Q = sh.aero_at(g, g['mp'], g['xp'], V/3.6, sh.NOM)[0]; v.append((float(Q), D[0]))
        if not R: n0 = (g['st']['NP'], D[3])
        q = .5*1.225*(69/3.6)**2; W = g['mp']*9.80665; hand = q*(.0365+g['S']*.0115+g['At']*.0125)+W*W/(q*np.pi*g['b']**2*.88)      # 종이: 날개 아닌 것 .0365 m2 + 단면 .0115 + 꼬리, e .88
        R.append(dict(b=b, c=c, lam=l, 빠른64=v[0][0], r4_64=v[0][1], 빠른69=v[1][0], r4_69=v[1][1], 종이69=float(hand), 중립점변화_빠른=float(g['st']['NP']-n0[0]), 중립점변화_AVL=float((D[3]-n0[1])*1e3), 승강타=D[2])); print({k: round(float(x), 2) for k, x in R[-1].items()}, flush=True)
    (sh.H/'results/check.json').write_text(json.dumps(R, ensure_ascii=False, indent=1), encoding='utf8')
