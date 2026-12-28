"""붐 고리 (C3, x 165 와 302) 하나가 받는 힘 -> out/ring_load.json. python ring_load.py
착지 풀이 (axleg.fall, 땅 마찰·기울기 묶음은 hoop.grid) 에서 허브 양 끝 (x 137, 307) 의 휨 M 과 **전단 F** 를 같은 순간에 읽고, 뒤 고리 둘레 돌림힘으로 앞 고리 힘을 얻음.
옛 값 110 N = 15.1 N·m / 0.137 은 끝 전단과 고리까지의 거리를 빼먹은 것. 다리는 몸통 안장에 달려 붐에는 발 힘이 없음 (hoop.solve 와 같음). 떨림은 자유도 하나 증폭 (glass.sdof)."""
import sys, json, pathlib, datetime; HERE = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parents[1]))
import numpy as np, layout as X, hoop, axleg, glass
C = json.load(open(HERE/'params.json', encoding='utf8')); a_, b_ = [float(np.mean(r))/1e3 for r in C['hub']['rings']]
p = json.loads(json.dumps(X.P)); PK, pk = X.packing(p); pos = {q['k']: q['c'] for q in PK if 'c' in q}; I = X.balance(p, pos)[0]; pt, tg = X.points(p, I); out = {}
for nm, v in (('3.6', 1.), ('7.2', 2.)):
    r = dict(front_N=0., rear_N=0., front_noamp=0., rear_noamp=0., M_front=0., M_rear=0.)
    for side in (1, -1):
        C0 = X.cutset(p, pt, tg, side)[1]
        for mub, fpk in ((.05, .8), (.15, .8), (.15, 1.2)):
            o = axleg.fall(p['hoop'], pt, hoop.grid(v), T=.16, fpk=fpk, mub=mub)
            for amp in (0, 1):
                R = []
                for k in ('붐 앞 허브 끝', '붐 뒤 허브 끝'):
                    c = C0[k]; M, F = glass.cut(o, c['sel'], (), c['at']); M, F = (glass.sdof(M, c['fr'], o['dt']), glass.sdof(F, c['fr'], o['dt'])) if amp else (M, F); R.append((M[..., 1], F[..., 2], c['at'][0], M))
                (Ma, Fa, xa, m1), (Mb, Fb, xb, m2) = R; Pf = (Ma-(xa-b_)*Fa+Mb-(xb-b_)*Fb)/(b_-a_); Pr = Fa+Fb-Pf; s = '_N' if amp else '_noamp'
                r['front'+s] = max(r['front'+s], float(abs(Pf).max())); r['rear'+s] = max(r['rear'+s], float(abs(Pr).max()))
                if amp: r['M_front'] = max(r['M_front'], float(np.hypot(m1[..., 1], m1[..., 2]).max())); r['M_rear'] = max(r['M_rear'], float(np.hypot(m2[..., 1], m2[..., 2]).max()))
    out[nm] = {k: round(q, 1) for k, q in r.items()}; print(nm, out[nm], flush=True)
(HERE/'out/ring_load.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), rings_x=[a_*1e3, b_*1e3], hub_ends=[137, 307], **out), ensure_ascii=False, indent=1), encoding='utf8')
