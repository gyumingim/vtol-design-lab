# 꼬리: 앞 무게추, V 판 뿌리 비틀림 스프링. 두 범위 (내 것, 감사의 넓은 것) 에서 나쁜 쪽 찾기. 대칭·반대칭 둘 다
import sys, re, json, inspect, numpy as np, flutter as T
F = T.F; src = inspect.getsource(T.tail).replace('def tail(', 'def tail2(').replace("mr = .0263", "mr = .0263*p.get('러더무게', 1.)")
a = '    L1, L2 = .130, .435;'; assert src.count(a) == 1 and "p.get('러더무게'" in src
src = src.replace(a, "    for bm, be, bs_ in p.get('추', []): w, t = B.rows(bs_); n, tt, a = rig(hx-be, bs_); S.m(bm, w+(hx-be-XL-ea)*t-be*e_[ib]-n, tt)\n"+a); exec(src, T.__dict__); tail = T.tail2
N = int(sys.argv[1]); MY = dict(T.TR, 러더스프링=(1.5, 4.), 러더무게=(1., 1.)); WD = dict(MY, 판비틀림스프링=(35, 900), 감쇠=(.003, .02), 러더무게중심=(.013, .022), 비틀림배수=(.35, 1.5), 탄성축=(.28, .45), 러더무게=(1., 1.2))
free = [False]
SEED = {'대칭': [{'E관': 55., 'G관': 3., '비틀림배수': .5, '껍질휨E': 3.2, '껍질휨몫': 1., '탄성축': .42, '판굽힘스프링': 570., '판비틀림스프링': 50., '러더스프링': 1.5, '몸통굽힘스프링': 1500., '몸통비틀림스프링': 1969., '양력기울기': 1., '감쇠': .005, '러더무게중심': .019, '러더무게': 1.}], '반대칭': [{'E관': 75., 'G관': 7., '비틀림배수': 1.5, '껍질휨E': 3.2, '껍질휨몫': 1., '탄성축': .28, '판굽힘스프링': 80., '판비틀림스프링': 50., '러더스프링': 1.5, '몸통굽힘스프링': 1500., '몸통비틀림스프링': 3000., '양력기울기': .75, '감쇠': .005, '러더무게중심': .019, '러더무게': 1.}]}
V = lambda p, bc: float(tail(p, bc, freeB=free[0])[0])*3.6
def low(R, bc, X):
    P = [dict(q, **X) for q in F.lhs({k: r for k, r in R.items() if r[0] != r[1]}, N)]; [q.setdefault('러더무게', 1.) for q in P]; v = np.array([V(q, bc) for q in P]); b, best = 1e9, None
    for sd in SEED[bc]: c = {k: float(np.clip(z, *R[k])) if k in R else z for k, z in sd.items()}; c.update(X); c['감쇠'] = R['감쇠'][0]; P.append(c); v = np.append(v, V(c, bc)); c = dict(c, 러더스프링=R['러더스프링'][0], 판비틀림스프링=R['판비틀림스프링'][0], 러더무게중심=R['러더무게중심'][1], 탄성축=R['탄성축'][1 if bc == '대칭' else 0], 비틀림배수=R['비틀림배수'][0 if bc == '대칭' else 1], 러더무게=R['러더무게'][1]); c.update(X); P.append(c); v = np.append(v, V(c, bc))
    for i in sorted({*np.argsort(v)[:3], *range(len(v)-2, len(v))}):
        p, u = dict(P[i]), v[i]
        for _ in range(3):
            u0 = u
            for k, (l, h) in R.items():
                if l == h or k in X: continue
                for x in (l, h, (l*h)**.5 if k in F.LOG else (l+h)/2): q = dict(p); q[k] = float(x); z = V(q, bc); (p, u) = (q, z) if z < u-.01 else (p, u)
            if u > u0-.5: break
        if u < b: b, best = u, p
    return b
def row(nm, X=lambda R: {}, ch={}, bcs=('대칭', '반대칭')):
    o = []
    for R in (MY, WD): R = dict(R, **{k: ((max(v[0], R[k][0]), max(v[1], R[k][1])) if isinstance(v, tuple) else v) for k, v in ch.items()}); o.append([round(min(999, low(R, b, X(R))), 1) for b in bcs])
    print(nm, '| 내 범위', o[0], '| 넓은 범위', o[1], flush=True)
if __name__ == '__main__':
    w = sys.argv[2]; g = lambda m, e, s: (lambda R: dict(추=[(m*1e-3, e*1e-3, s)]))
    if w == 'a':
        row('지금'); row('러더 2.5', ch=dict(러더스프링=(2.5, 4.)))
        for m, e, s in ((3, 40, .35), (6, 40, .35), (10, 40, .35), (6, 40, .10), (10, 40, .10), (10, 30, .35)): row(f'추 {m} g, 앞 {e}, 자리 {s*1e3:.0f}', g(m, e, s))
    if w == 'b':
        for k in (100, 200, 400, 800): row(f'판비틀림 {k} 위', ch=dict(판비틀림스프링=(k, 1600)))
        row('판비틀림 400 위 + 러더 2.5', ch=dict(판비틀림스프링=(400, 1600), 러더스프링=(2.5, 4.)))
        for m in (3, 6): row(f'판비틀림 400 위 + 추 {m} g 앞 40 끝', g(m, 40, .35), dict(판비틀림스프링=(400, 1600)))
        row('중심 19 아래 + 판비틀림 200', ch={'판비틀림스프링': (200, 1600)})
    if w == 'c':
        free[0] = True; row('끊김, 지금')
        for m, e, s in ((6, 40, .35), (10, 40, .35), (15, 40, .35), (20, 40, .35), (30, 40, .35)): row(f'끊김, 추 {m} g 앞 {e} 끝', g(m, e, s))
    if w == 'd':
        cg = lambda **k: dict(러더무게중심=(.013, .016), **k)
        def r2(nm, X=lambda R: {}, ch={}):      # 잰 중심 16 아래: 범위의 위 끝을 자름
            global MY, WD; a, b = MY, WD; MY, WD = dict(a, 러더무게중심=(.013, .016)), dict(b, 러더무게중심=(.013, .016)); row(nm, X, ch); MY, WD = a, b
        r2('중심 16 아래'); r2('중심 16, 러더 2.5', ch=dict(러더스프링=(2.5, 4.)))
        for k in (100, 200, 400): r2(f'중심 16, 판비틀림 {k} 위', ch=dict(판비틀림스프링=(k, 1600)))
        r2('중심 16, 판비틀림 200, 러더 2.5', ch=dict(판비틀림스프링=(200, 1600), 러더스프링=(2.5, 4.)))
        for m in (3, 6): r2(f'중심 16, 추 {m} g 앞 40 끝', g(m, 40, .35)); r2(f'중심 16, 판비틀림 200, 추 {m} g', g(m, 40, .35), dict(판비틀림스프링=(200, 1600)))
    if w == 'e':      # 꼼꼼히: 표본 많이, 여러 번 내려감. 결정에 쓰는 줄만
        for nm, cg, k, r in (('80: 1.5, 중심 19', .019, None, 1.5), ('80: 1.5, 중심 16', .016, None, 1.5), ('100: 2.5, 중심 19, 뿌리 200', .019, 200, 2.5), ('100: 2.5, 중심 16, 뿌리 200', .016, 200, 2.5), ('100: 2.5, 중심 16, 뿌리 300', .016, 300, 2.5), ('100: 2.5, 중심 16, 뿌리 200, 무게 28 g', .016, -200, 2.5)):
            o = []
            for R in (MY, WD):
                R = dict(R, 러더무게중심=(.013, cg), 러더스프링=(r, max(4., r)))
                if k: R['판비틀림스프링'] = (abs(k), 1600)
                if k and k < 0: R['러더무게'] = (1., 1.065)
                o.append([round(low(R, b, {}), 1) for b in ('대칭', '반대칭')])
            print(nm, '| 내 범위', o[0], '| 넓은 범위', o[1], flush=True)
    if w == 'f':
        for k in (3, 10, 20, 35):
            o = []
            for R in (MY, WD): R = dict(R, 러더무게중심=(.013, .019)); o.append([round(low(R, b, dict(판비틀림스프링=float(k))), 1) for b in ('대칭', '반대칭')])
            print(f'뿌리가 헐거움 {k}, 1.5, 중심 19 | 내 범위', o[0], '| 넓은', o[1], flush=True)
        # 감사가 적은 나쁜 값을 그대로
        for r in (1.5, 2.5):
            for c in (.022, .019, .016):
                for k in (35, 200):
                    R = dict(WD, 러더무게중심=(c, c+1e-6)); X = dict(러더스프링=r, 판비틀림스프링=float(k), 감쇠=.003, 비틀림배수=.35, 탄성축=.45, 러더무게=1.2, 러더무게중심=c)
                    print(f'감사의 나쁜 값: 러더 {r}, 중심 {c*1e3:.0f}, 뿌리 {k}:', round(low(R, '대칭', X), 1), flush=True)
