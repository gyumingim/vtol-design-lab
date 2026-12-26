"""이음 곁 벽 줄 수를 층 파일에서 셈 -> out/rim.json. python ../runjob.py 15 rim_check.py"""
import json, collections, numpy as np
from render import gcode, HERE
R = {}
for pl, zs in (('1_날개안쪽', (.6, 1.6, 2.6, 20., 229., 232., 233.6)), ('2_날개가운데', (.6, 1.6, 2.6, 10., 170., 172., 174.6)), ('3_날개끝', (170., 177., 179.6))):
    S = collections.defaultdict(list)
    for z, f, o, q in gcode(pl):
        k = [a for a in zs if abs(z-a) < .05]
        if k and f in ('Outer wall', 'Inner wall', 'Overhang wall'): S[o, k[0]].append(q)
    for (o, z), L in sorted(S.items()):
        P = np.vstack(L); ax = int(np.argmax(np.ptp(P, axis=0))); lo, hi = P[:, ax].min(), P[:, ax].max(); n = []
        for u in np.linspace(lo+.1*(hi-lo), hi-.1*(hi-lo), 41):      # 시위 방향 41 자리, 위·아래 껍질
            c = []
            for q in L: a, b = q[:-1], q[1:]; k = (a[:, ax]-u)*(b[:, ax]-u) < 0; c += (a[k, 1-ax]+(u-a[k, ax])/(b[k, ax]-a[k, ax])*(b[k, 1-ax]-a[k, 1-ax])).tolist()
            c = np.array(sorted(c)); n += [int((c < c[0]+2.35).sum()), int((c > c[-1]-2.35).sum())]
        R[f'{pl} 부품 {o} z {z}'] = dict(collections.Counter(n)); print(pl, o, z, R[f'{pl} 부품 {o} z {z}'])
json.dump(R, open(HERE/'out/rim.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
