"""개념 C 의 단면 그림과 겹침. python ../../runjob.py 13 cview.py -> cview.png"""
import sys, pathlib; import matplotlib; matplotlib.rcParams['font.family'] = 'Malgun Gothic'; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1])); from body_lib import *; import legparts as LG, keel, check, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as P
from matplotlib.path import Path; from matplotlib.patches import PathPatch
B = {n: load(n) for n in ('B1', 'B2', 'B5', 'B7F', 'B7R')}; B['C45'] = load('ref_C45'); F_ = {x: LG.alfoot(x) for x in LG.FEET}; K = keel.solids()
yc = lambda x, z, a, b, d: cyl((x, a, z), (x, b, z), d); W = {}
for x, f in LG.FEET.items(): yh = f['yo']+LG.FO['gap']+LG.FO['t']; W[f'nylon{x:g}'] = cyl(LG.bax(x, LG.seatw(x)), LG.bax(x, LG.seatw(x)+16), 4.)+cyl(LG.bax(x, LG.seatw(x)-3), LG.bax(x, LG.seatw(x)), 7.6); W[f'M3_{x:g}'] = yc(*f['hole'], yh-8 if x < 200 else 28.2, yh if x < 200 else yh+3, 3.)+(yc(*f['hole'], yh, yh+2.2, 5.5) if x < 200 else yc(*f['hole'], yh, yh+2.6, 6.2))
S = {'M3 256,75.5': yc(256, 75.5, 20.5, 32.5, 3)+yc(256, 75.5, 32.5, 35.5, 5.5), 'M3 272': yc(272, 69, 20.5, 32.5, 3)+yc(272, 69, 32.5, 35.5, 5.5), 'M3 300': yc(300, 73, 19.3, 35.3, 3)+yc(300, 73, 35.3, 38.3, 5.5), 'M3 320': yc(320, 71.6, 19.3, 35.3, 3)+yc(320, 71.6, 35.3, 38.3, 5.5)}
A = {**B, **{f'foot{x:g}': m for x, m in F_.items()}, **K, **W, **S}; car = {'관 '+k: v for k, v in check.carbon().items() if not k.startswith(('옆판', '덧판'))}; A.update(car); A.update({'선 '+k: v for k, v in check.wires().items()}); A.update({'전장 '+k: v for k, v in check.comps().items()})
hot = [n for n in A if n.startswith(('foot', 'nylon', 'M3_', 'B7'))]
for n in hot+['B1', 'B2']:
    for k in A:
        if k == n or (k in hot and k < n): continue
        v = (A[n]^A[k]).volume()
        if v > .05: print(n, 'x', k, round(v, 2), np.round((A[n]^A[k]).bounding_box(), 1).tolist())
for x in LG.FEET: print('foot', x, 'g', round(F_[x].volume()*2.7e-3, 2), np.round(F_[x].bounding_box(), 2).tolist())
fig, ax = P.subplots(2, 4, figsize=(22, 13)); C = dict(B1='#9bbf8a', B2='#9bbf8a', B5='#cdb4db', B7F='#d9ead3', B7R='#d9ead3', C45='#f4cccc')
def draw(a, m, T, col): 
    for q in [m.transform(np.array(T, float)).slice(0)]:
        v, c = [], []
        for p in q.to_polygons(): v += [*p, p[0]]; c += [1]+[2]*(len(p)-1)+[79]
        if v: a.add_patch(PathPatch(Path(v, c), fc=col, ec='k', lw=.4, alpha=.9))
for j, x in enumerate(LG.FEET):
    for r, (T, lim, t) in enumerate(((([0, 1, 0, 0], [0, 0, 1, 0], [1, 0, 0, -x]), (17, 50), f'x {x:g} (앞에서)'), (([1, 0, 0, 0], [0, 0, 1, 0], [0, -1, 0, 31.5]), (x-20, x+20), f'y 31.5 (옆에서), x {x:g}'))):
        a = ax[r][j]; [draw(a, m, T, C.get(n, '#7fb3e6' if n.startswith('foot') else '#e8a33d' if n.startswith('nyl') else '#888' if n.startswith('M3') else '#333' if n in K or n.startswith('관') else '#e06666')) for n, m in A.items()]; z = LG.FEET[x]['z']; a.set_xlim(*lim); a.set_ylim(z-22, z+22); a.set_aspect('equal'); a.set_title(t); a.grid(alpha=.3)
P.rcParams['font.family'] = 'Malgun Gothic'; fig.tight_layout(); fig.savefig(pathlib.Path(__file__).with_name('cview.png'), dpi=60)
