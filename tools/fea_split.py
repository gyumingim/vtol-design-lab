"""저장된 확대 변위에서 옆벽 응력을 막/휨으로 나눠 상자 평균 (다시 안 풂). python tools/fea_split.py <VAR> <x0:x1:z0:z1> <상자 mm> <칸 mm 상자 이름>..."""
import sys, json, datetime, numpy as np; VAR, rg, st, *NM = sys.argv[1:]; st = float(st); x0, x1, z0, z1 = map(float, rg.split(':'))
src = open('tools/fea_boxread.py', encoding='utf8').read(); i = src.index('LIM = {'); sys.argv = ['x', VAR, '1.5']; exec(compile(src[:i], 'tools/fea_boxread.py', 'exec'))
NX = {'xx': 0, 'zz': 2, 'xz': 4}; R = {}
for nm in NM:
    g, U, names = load(nm); box = B.SUB[nm]
    for k, u in zip(names, U):
        u = np.asarray(u, float); j, S = SF.field(g, u); P, N, W = g.P[j], g.N[j], g.W[j]; T = SF.thick(g)[j]
        for s in (1, -1):
            q = (N[:, 1]*s > .9) & (P[:, 1]*s > 44) & (P[:, 0] > x0) & (P[:, 0] < x1) & (P[:, 2] > z0) & (P[:, 2] < z1) & (P[:, 0] > box[0][0]+2) & (P[:, 0] < box[0][1]-2)      # 바깥 겉면
            if q.sum() < 50: continue
            b = np.stack([(P[q, 0]-x0)//st, (P[q, 2]-z0)//st], 1).astype(int); u_, v = np.unique(b, axis=0, return_inverse=True); v = v.ravel(); w = np.bincount(v, W[q]); mean = lambda a: np.bincount(v, a*W[q])/w; o = []
            C_ = {n: (mean(S[q, 1, c]), mean((S[q, 0, c]-S[q, 2, c])/2)) for n, c in NX.items()}; t = mean(T[q]); y = mean(P[q, 1])
            for e, (a, c) in enumerate(u_):
                if w[e] < st*st*.15: continue
                o.append([x0+(a+.5)*st, z0+(c+.5)*st, round(float(y[e]), 1), round(float(t[e]), 1)]+[round(float(C_[n][m][e]), 1) for n in NX for m in (0, 1)])
            R[f'{nm} | {k} | {"+" if s > 0 else "-"}y'] = o; print(f'== {nm} | {k} | {"+" if s > 0 else "-"}y  [x, z, y, 두께, σxx 막, 휨, σzz 막, 휨, τxz 막, 휨] MPa'); [print('나눔 |', *l) for l in o]
json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻=__doc__, 값=R), open(f'{C.ROOT}/results_2m/fea_split_{VAR}.json', 'w', encoding='utf8'), ensure_ascii=False)
