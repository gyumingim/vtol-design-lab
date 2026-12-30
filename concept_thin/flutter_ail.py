"""날개 떨림: 에일러론이 비틀리는 것과 이음 스프링, 감사의 넓은 범위를 넣은 가장 나쁜 짝 찾기. 계산만. python cad/runjob.py 15 flutter_ail.py 150 -> flutter_ail.json
바깥 끝 검사 (1.5 N·m/rad) 를 겨우 통과: 1/1.5 = 1/서보 + 0.336/GJ"""
import sys, json, datetime, numpy as np, flutter as T
F = T.F; N = int(sys.argv[1]) if len(sys.argv) > 1 else 150; O = {}
W = dict(T.WR, E안쪽스파=(48, 70), E바깥스파=(55, 78), 비틀림배수=(.35, 1.5), 탄성축=(.30, .48), 에일러론무게중심=(.013, .019), 에일러론무게=(1., 1.15), 비틀림411=(300, 4000), 비틀림645=(100, 4000), 에일러론GJ=(.4, 1.8))
F.LOG |= {'비틀림411', '비틀림645', '에일러론GJ'}; W.pop('에일러론스프링')
C = dict(rigid=lambda p: {**{k: v for k, v in p.items() if k != '에일러론GJ'}, '에일러론스프링': 1.5}, outer=lambda p: dict(p, 에일러론GJ=max(p['에일러론GJ'], .56), 에일러론스프링=1/(1/1.5-.336/max(p['에일러론GJ'], .56))), servo=lambda p: dict(p, 에일러론스프링=1.5))
CN = dict(E안쪽스파=70., E바깥스파=78., 비틀림배수=.35, 탄성축=.48, 에일러론무게중심=.019, 에일러론무게=1.15, 비틀림411=300., 비틀림645=100., 감쇠=.005, 양력기울기=1.)
def ex(P, c, bc): a = T.wing(C[c](P), bc); return float(a[0])*3.6, float(a[1])
def low(c, bc):
    P = F.lhs(W, N); v = np.array([ex(q, c, bc)[0] for q in P]); best = (1e9, None); i0 = np.argsort(v)[:5]; S0 = [dict(P[i]) for i in i0]+[dict(P[i0[0]], **CN)]
    for p in S0:
        b = ex(p, c, bc)[0]
        for _ in range(3):
            b0 = b
            for k, (lo, hi) in W.items():
                for x in (lo, hi, np.sqrt(lo*hi) if k in F.LOG else (lo+hi)/2): q = dict(p, **{k: float(x)}); u = ex(q, c, bc)[0]; (p, b) = (q, u) if u < b-.01 else (p, b)
            if b > b0-.5: break
        if b < best[0]: best = (b, p)
    return dict(min_sample=round(v.min(), 1), p5=round(float(np.percentile(v, 5)), 1), worst=round(best[0], 1), Hz=round(ex(best[1], c, bc)[1], 1), at={k: round(float(x), 4) for k, x in C[c](best[1]).items()})
m = T.mid(T.WR); m['에일러론스프링'] = 1.5; a = T.wing(m, '반대칭')[0]*3.6; b = T.wing(dict(m, 에일러론GJ=1e4), '반대칭')[0]*3.6; O['check'] = dict(rigid=a, GJ_1e4=b); print(O, flush=True)
for c in C:
    for bc in ('대칭', '반대칭'): O[f'{c} {bc}'] = low(c, bc); print(c, bc, O[f'{c} {bc}'], flush=True); json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), n=N, layout=T.L_['made'], v=O), open(T.H_/'flutter_ail.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
