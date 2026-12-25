"""저장된 확대 풀이에서 정한 자리만 따로 읽기 (경우마다 세 값). python tools/region_read.py <VAR> <칸> <상자 이름=x0:x1:y0:y1:z0:z1> ...   ($FEA_WORK, FEA_BOX 는 풀 때와 같게). 줄: 자리 | 상자 | 경우 | 층 안 | 층 사이 | 전단 포함"""
import sys, numpy as np; VAR, h, *RG = sys.argv[1:]; h_ = float(h); src = open('tools/fea_boxread.py', encoding='utf8').read(); sys.argv = ['x', VAR, h]
exec(compile(src[:src.index('R = {}; TB')], 'fea_boxread.py', 'exec'))
for q in RG:
    nm, b = q.split('='); v = [float(x) for x in b.split(':')]; g, U, names = load(nm); r_ = lambda x: np.all([(x[:, a] >= v[2*a]) & (x[:, a] <= v[2*a+1]) for a in range(3)], 0); box = B.SUB[nm]; dm = lambda x: np.min([np.abs(x[:, a]-w) for a in range(3) for w in box[a]], 0)
    print('==', q, '겉면 점', int(r_(g.P).sum()), '| 뺀 점', int((r_(g.P) & (B.excl(g.P) | (dm(g.P) < 5))).sum()), flush=True)
    for k, u in zip(names, U):
        u = np.asarray(u, float); near = np.all([(g.P[:, a] > v[2*a]-2) & (g.P[:, a] < v[2*a+1]+2) for a in range(3)], 0); t = SF.hot(g, u, (1, 0, 0), None, only=r_, FS=SF.field(g, u, near)); print('자리 |', nm, '|', k, '|', ' | '.join(f"{e['안전율']} {e['자리']}" for e in t.values()), '|', '의심' if any(e['의심'] for e in t.values()) else '', flush=True)
