"""3단계 앞: aero_model 의 선형 구간을 AVL 에 맞춤 (꼬리 기울기 kt, 내리흐름 kd, 날개 Clβ) + 몸통 항 (Multhopp, aero_np). results/cal.json"""
from aerolib import *; sys.path.insert(0, str(ROOT/'tools')); import aero_np as AN0
A = lambda **k: avl(avl_text(**k), [dict(a=2), dict(a=4)]); full, wing, tail = A(), A(tail=False), A(wing=False); r2 = np.radians(2); s = lambda r, n='CLtot': (r[1][n]-r[0][n])/r2
at, aw, af = s(tail), s(wing), s(full); kap = (1-(af-aw)/at)/aw; print('CLa 날개', aw, '꼬리만', at, '전체', af, 'dε/dCL (도)', np.degrees(kap)*1)
R = np.array(PG['rings']); deps = 2*aw/np.pi/9.804; cb = AN0.body(PG, af, deps); nb = -1.3*np.trapezoid(R[:, 1]*1e-6, R[:, 0]/1e3)/(.408*2.)*PG['H']/PG['W']; print('몸통 Cma', cb, 'Cnb', nb)
json.dump(dict(kt=.715, ka=.47, ks=.8, kd=float(np.degrees(kap)), clb=0., cma_body=cb, cnb_body=float(nb), avl=dict(wing_CLa=aw, tail_CLa=at, full_CLa=af)), open(RES/'cal.json', 'w'))
import importlib, aero_model as M; bare = dict(legfair=0., motcd=0., joint=0., propA=0., propA0=0., propN=0., misc=0., kb=0., propCN=0., fus=0., surf=0.)
full3 = avl(avl_text(), [dict(a=3)])[0]; wing3 = avl(avl_text(tail=False), [dict(a=3)])[0]; C = json.loads((RES/'cal.json').read_text())
def tail_part(k): M.CAL['kt'] = k; a, b = (M.total(x, cfg=dict(bare, kd=0.), parts=True)['parts']['꼬리']['CL'] for x in (2., 4.)); return (b-a)/r2      # 내리흐름 없이
x0, x1 = .7, .9; f0, f1 = tail_part(x0)-at, tail_part(x1)-at; kt = x0-f0*(x1-x0)/(f1-f0); M.CAL['kt'] = kt; print('kt', kt, tail_part(kt), at)
od = full3['order']; col = {n: f'd0{od.index(n)+1}' for n in od}
def sec(key, name, target, a, b):      # 할선법으로 AVL 값에 맞춤
    f = lambda x: (M.CAL.update({key: x}), M.fd(3., cfg=dict(bare))[name]-target)[1]; fa, fb = f(a), f(b)
    for _ in range(3): c = b-fb*(b-a)/(fb-fa); a, fa, b, fb = b, fb, c, f(c)
    M.CAL[key] = b; return b
M.CAL['kd'] = C['kd']; wm = M.total(2., cfg=bare, parts=True)['parts']['날개'], M.total(4., cfg=bare, parts=True)['parts']['날개']; twm = lambda: (M.total(4., cfg=bare, parts=True)['parts']['꼬리']['Cm']-M.total(2., cfg=bare, parts=True)['parts']['꼬리']['Cm'])/r2
tgt = s(full, 'Cmtot')-s(wing, 'Cmtot'); a, b = 3., 4.5
def ft(x): M.CAL['kd'] = x; return twm()-tgt
fa, fb = ft(a), ft(b)
for _ in range(3): c = b-fb*(b-a)/(fb-fa); a, fa, b, fb = b, fb, c, ft(c)
C['kd'] = float(b); print('내리흐름 도/CL (꼬리 Cm 으로 맞춤)', b, '꼬리 dCm/da', tgt, twm())
C['ka'] = float(sec('ka', 'Cn_rud', full3['Cn'+col['rud']], .4, .5)); M.CAL['clb'] = 0.; C['ks'] = float(sec('ks', 'Cnb', full3['Cnb'], .7, .9)); print('ka, ks', C['ka'], C['ks'])
d = M.fd(3., cfg=dict(bare)); clb = full3['Clb']-d['Clb']; C.update(kt=float(kt), clb=float(clb)); json.dump(C, open(RES/'cal.json', 'w'), indent=1); M.CAL.update(C); d = M.fd(3., cfg=dict(bare))
D2 = dict(CLa='CLa', Cma='Cma', CYb='CYb', Clb='Clb', Cnb='Cnb', CLq='CLq', Cmq='Cmq', Clp='Clp', Cnp='Cnp', CYr='CYr', Clr='Clr', Cnr='Cnr'); T_ = []
for a, b in D2.items(): T_.append((a, d[a], full3[b]))
for a, b in (('Cm_ele', 'Cm'), ('CL_ele', 'CL'), ('Cl_ail', 'Cl'), ('Cn_ail', 'Cn'), ('Cn_rud', 'Cn'), ('CY_rud', 'CY'), ('Cl_rud', 'Cl')): T_.append((a, d[a], full3[b+col[a[3:]]]))
for t in T_: print('%-7s 모델 %9.4f  AVL %9.4f'%t)
q = M.total(3., cfg=bare); print('a 3: CL', q['CL'], full3['CLtot'], 'Cm', q['Cm'], full3['Cmtot'], 'CD', q['CD'], full3['CDtot'])
save('s3_cal.json', dict(stamp(), cal=C, 비교_받음각3=[dict(이름=a, 모델=b, AVL=c) for a, b, c in T_], 설명='모델은 몸통·원통·프롭·마찰 뺀 날개+꼬리만. 모델 CLa 는 실험 단면 기울기라 AVL (비점성) 보다 낮은 것이 정상'))
