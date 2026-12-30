"""가장 나쁜 짝 찾기: 표본 N 개 가운데 나쁜 8개에서 값을 하나씩 범위 끝이나 가운데로 밀어 내려감. 조종면 스프링은 땅 검사 1.5 N·m/rad 위만. 계산만. python cad/runjob.py 15 flutter_worst.py 300 -> flutter_worst.json"""
import sys, json, numpy as np, flutter as T, datetime
F = T.F; N = int(sys.argv[1]) if len(sys.argv) > 1 else 600; O = {}
V = lambda f, p, bc: float(f(p, bc)[0])*3.6
def vals(R): return {k: (np.linspace(np.log(a), np.log(b), 7) if k in F.LOG else np.linspace(a, b, 7)) for k, (a, b) in R.items()}
def low(f, R, bc, fix={}):
    P = [dict(q, **fix) for q in F.lhs(R, N)]; v = np.array([V(f, q, bc) for q in P]); W = vals({k: r for k, r in R.items() if k not in fix}); best = (1e9, None)
    for i in np.argsort(v)[:8]:
        p, b = dict(P[i]), v[i]
        for _ in range(4):
            b0 = b
            for k, g in W.items():
                for x in (g[0], g[-1], g[3]): q = dict(p); q[k] = float(np.exp(x) if k in F.LOG else x); u = V(f, q, bc); (p, b) = (q, u) if u < b-.01 else (p, b)
            if b > b0-.5: break
        if b < best[0]: best = (b, p)
    return dict(min_sample=round(v.min(), 1), p5=round(float(np.percentile(v, 5)), 1), below120=round(float((v < 120).mean()), 4), worst_search=round(best[0], 1), at={k: round(float(x), 4) for k, x in best[1].items()})
WR = dict(T.WR, 에일러론스프링=(1.5, 8.)); TR = dict(T.TR, 러더스프링=(1.5, 4.))
pins = dict(몸통굽힘스프링=4400., 몸통비틀림스프링=2280.)
J = [(f'날개 {b}', T.wing, WR, b, {}) for b in ('대칭', '반대칭')]+[(f'꼬리 풀 있음 {b}', T.tail, TR, b, {}) for b in ('대칭', '반대칭')]+[('꼬리 핀만 대칭', T.tail, TR, '대칭', pins)]+[(f'꼬리 핀만 반대칭 요 {k}', T.tail, TR, '반대칭', dict(몸통굽힘스프링=float(k), 몸통비틀림스프링=2280.)) for k in (11600, 2000)]
for n, f, R, b, x in J: O[n] = low(f, R, b, x); print(n, {k: v for k, v in O[n].items() if k != 'at'}, O[n]['at'], flush=True)
json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), n=N, layout=T.L_['made'], v=O), open(T.H_/'flutter_worst.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
