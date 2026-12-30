s=open('sad2.py',encoding='utf8').read()
def R(a,b):
    global s; assert s.count(a)==1,a; s=s.replace(a,b)
R("def case(nm, legs):","def case(nm, legs, pts=None):")
R("for L in legs:\n        L = np.array(L, float); r = np.array([foot[0]-xb0, foot[1]-q[:, 1].max(), foot[2]-zb0])/1.;","for w_, L in enumerate(legs):\n        L = np.array(L, float); fo_ = foot if pts is None else np.array(pts[w_])*[1, 1 if w_ == 0 else -1, 1]; r = np.array([fo_[0]-xb0, fo_[1]-q[:, 1].max(), fo_[2]-zb0])/1.;")
i=s.index("z = np.zeros(3); fx = 91.7")
s=s[:i]+"""import json
W = json.load(open(opt.get('worst', 'worst.json'))); s_ = 'F' if foot[0] < 100 else 'R'; ks = [k for k in W if k.split()[3] == s_ and k.split()[5] == 'R' and (opt.get('mus', '') == '' or ' '.join(k.split()[:2]) in opt['mus'].replace(':', ' ').split('/')) and opt.get('kind', '') in k]; seen = {}
fxw = 91.7 if foot[0] < 100 else 67.7
if 'all' in opt:
    for sgn in (1, -1): case(f'audit fore-aft {sgn}, two legs', [(sgn*fxw, 0, 134)]*2)
    case('audit side 1, two legs', [(0, 54, 89), (0, -54, 89)])
for k in ks:
    w = W[k]; t = str(w['F'])
    if t in seen: continue
    seen[t] = 1; F_ = np.array(w['F']); F_[1, 1] *= -1; r_, b_ = case(k+f" rigid {w['v']}", F_, w['R'])
"""
import ast; ast.parse(s); open('sad3.py','w',encoding='utf8').write(s); print(len(s))
