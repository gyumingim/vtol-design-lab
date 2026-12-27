"""c6_gusset.py 를 한 글자도 안 고치고 그대로 돌리면서, 가셋 판 풀을 판 한 면에서 5.6 / 25 / 88 mm2 로 평균한 값도 적음 -> out/c6_patch_*.json
python c6_patch.py h [gl=.15] [old]     old = 풀 안전율 1.59 가 나왔던 앞 모양 (겉모양·판은 같고 꽉 채운 살 자리만 다름)"""
import sys, json, pathlib
A = sys.argv[1:]; old = 'old' in A; nm = '_'.join(A).replace('=', ''); f = f'out/c6_patch_{nm}.json'; EX = []
src = pathlib.Path('c6_gusset.py').read_text(encoding='utf8'); a = "P_ = C['pod']; tag"; assert src.count(a) == 1 and src.count('    return out\n') == 1
if old: src = src.replace(a, "P_ = C['pod']; P_['gusset'].update(ring=16.2, ring_in=12., ring_L=6., rodA=[3, 11, 8.], rodB=[90, 91, 8.], top=[14, 200, 201]); tag")
if 'try' in A: src = src.replace(a, "P_ = C['pod']; P_['gusset'].update(ring=18.5, ring_in=14.); tag")      # 만들지 않은 안: 고리를 바깥으로 1.8 옮김 (같은 무게)
src = src.replace('    return out\n', '    patch(globals(), s, nm, tau if isP.any() else None, out)\n    return out\n')
def patch(g, s, nm_, tau, out):
    import numpy as np; CX, T3, isP, h, hx = (g[k] for k in ('CX', 'T3', 'isP', 'h', 'hx'))
    if 'pl' not in g: g['pl'] = np.nonzero(tau > -1)[0]; L = T3.query_ball_point(CX, hx*1.05); g['nr_'] = np.array([isP[q].any() for q in L]) & ~isP
    nr = g['nr_']; o = {'1칸': round(2.5/float(tau.max()), 2)}      # 가장 센 한 칸
    for A_ in (5.6, 25., 88.):      # 판 한 면 (x 가 같은 칸 층) 의 동그라미. 가장자리에서는 동그라미의 40 % 이상이 판에 있어야 셈
        r = (A_/np.pi)**.5; b = (0, 0)
        for j in np.argsort(-tau)[:4000]:
            q = [k for k in T3.query_ball_point(CX[j], r) if nr[k] and abs(CX[k][0]-CX[j][0]) < .3]
            if len(q) >= .4*A_/h/h: b = max(b, (float(np.average(tau[q])), int(j)))
        o[f'{A_:g}'] = round(2.5/b[0], 2); o[f'{A_:g}_at'] = CX[b[1]].round(1).tolist()
    out['patch'] = o; EX.append(dict(case=nm_, **o))
sys.argv = ['c6_gusset.py', *[q for q in A if q not in ('old', 'try')], f'out={f}']; g = {'__name__': '__main__', '__file__': str(pathlib.Path('c6_gusset.py').resolve()), 'patch': patch}; exec(compile(src, 'c6_gusset.py', 'exec'), g)
W = {}
for q in EX: W.setdefault(q['case'], []).append(q)
for c, Q in W.items(): print('##', nm, c, {k: min(q[k] for q in Q) for k in ('1칸', '5.6', '25', '88')}, flush=True)
