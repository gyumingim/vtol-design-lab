"""시간마다 푼 착지에서 C45 비틀림, 꼬리 휨, 뒤 볼트 (x 328, 246) 힘을 같은 순간에 뽑음 -> out/c45_land.json, c45_feet.json (c45_crack.py 가 읽음)
twist_land.py 와 같은 풀이. 땅 마찰 .4 (판정), .6 (참고), 부싱 .15, 기울기 3도까지, 3.6 km/h. 비틀림 떨림 12 Hz (재기 전. 7.5~11.3 어림의 위쪽). 꼬리관 뿌리 휨은 C6 계산과 같은 떨림을 넣은 것과 안 넣은 것 중 큰 쪽.
볼트 네 자리는 단단한 안장으로 나눔: 위로 미는 힘 = Fz/4 + Mx y/Σy² - (x-x̄) My'/Σx², 안장 속 휨과 튀어 오름은 안 셈 -> body 의 입체 풀이 (당김 216, 밀기 378) 와 최댓값을 견줘 배수로 맞춤. + 는 아래로 당김"""
import sys, pathlib, json, datetime, numpy as np, os; HERE = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parents[1])); os.chdir(HERE.parents[1])
import layout as X, hoop, glass, axleg
LJ = json.load(open('layout.json', encoding='utf8')); p = LJ['inputs']; I = LJ['items'] if 'items' in LJ else X.items(p); pt0, tg = X.points(p, I); q = p['hoop']; S = .041; P0 = np.array([.207, 0., .073]); mid = np.abs(pt0[:, 2]) < 1e-9; pt = np.r_[pt0[~mid], pt0[mid]*[.5, 1, 1, 1]+[0, 0, .0315, 0], pt0[mid]*[.5, 1, 1, 1]-[0, 0, .0315, 0]]
TL = X.cutset(p, pt0, tg, 1)[1]['꼬리관 뿌리']; xb, yb = np.array([.246, .328]), .0315; ALL = {}; FE = {}
for mu in (.4, .6):
    B = []
    for fpk in (.8, 1., 1.2):
        cs = hoop.grid(1., hoop.T3, mus=(0., mu)); o = axleg.fall(q, pt, cs, T=.16, fpk=fpk, mub=.15); M, F = glass.cut(o, pt[:, 2] > 0, (0, 2), P0); T = M[:, :, 1].copy(); Fz = F[:, :, 2].copy()
        for i in (0, 1): f = q['foot'][i][1]/1e3; V = (o['F'][:, :, 2*i]-o['F'][:, :, 2*i+1])*(f-S)/(2*S); rx, rz = q['bar_x'][i]/1e3-P0[0], q['bar_z'][i]/1e3-P0[2]; T += rz*V[:, :, 0]-rx*V[:, :, 2]; Fz += V[:, :, 2]
        o0 = axleg.fall(q, pt0, cs, T=.16, fpk=fpk, mub=.15); Mt = glass.cut(o0, TL['sel'], (), TL['at'])[0][:, :, 1]; Mts = glass.sdof(Mt, TL['fr'], o['dt']); tail = np.where(abs(Mts) > abs(Mt), Mts, Mt)
        W = 0; bc = np.array([sum(xb)/2, 0, q['bar_z'][1]/1e3+.0])
        for k, sg in ((2, 1), (3, -1)): r = np.array(q['foot'][1])*[1, sg, 1]/1e3+o['d'][:, :, k]-[xb.mean(), 0, .0626]; fk = o['F'][:, :, k]; W = W+np.concatenate([fk, np.cross(r, fk)], 2)
        P = {(x, s): W[..., 2]/4+W[..., 3]*s*yb/(4*yb**2)-W[..., 4]*(x-xb.mean())/(4*((xb[1]-xb[0])/2)**2) for x in xb for s in (1, -1)}      # 위로 미는 힘 N
        for a in (0., .3): B.append(dict(T=glass.sdof(T+(.286-P0[0])*a*Fz, 12., o['dt']), M=tail, P=P, F=o['F'], a=a, fpk=fpk, cs=cs, dt=o['dt']))
    ps = max(b['P'][.328, s].max() for b in B for s in (1, -1)); pl = max(-b['P'][.328, s].min() for b in B for s in (1, -1)); ref = dict(push=378., pull=216.) if mu == .4 else dict(push=526., pull=277.); kp, kl = ref['push']/ps, ref['pull']/pl; print('mu', mu, '단단한 안장 최대 밀기', round(ps), '당김', round(pl), '배수', round(kp, 2), round(kl, 2), flush=True)
    def pick(b, t, j):
        g = lambda x, s: (lambda v: round(float(-v*kp if v > 0 else -v*kl), 1))(b['P'][x, s][t, j]); c = b['cs'][j]
        return dict(T=round(float(b['T'][t, j]), 1), M=round(float(b['M'][t, j]), 1), r328=g(.328, 1), l328=g(.328, -1), r246=g(.246, 1), l246=g(.246, -1), t_ms=round(t*b['dt']*1e3), pin=b['a'], fpk=b['fpk'], case={n: c.get(n) for n in ('pitch', 'roll', 'mu', 'vx', 'vy')})
    def best(f): k = [(lambda v: (float(v.max()), v))(f(b)) for b in B]; i = max(range(len(B)), key=lambda n: k[n][0]); t, j = np.unravel_index(k[i][1].argmax(), k[i][1].shape); return pick(B[i], t, j)
    ft = lambda b, s: np.maximum(b['P'][.328, s]*kp, -b['P'][.328, s]*kl); d = {}
    d['비틀림 최대'] = best(lambda b: abs(b['T'])); d['밀기 최대'] = best(lambda b: np.maximum(b['P'][.328, 1], b['P'][.328, -1])); d['당김 최대'] = best(lambda b: np.maximum(-b['P'][.328, 1], -b['P'][.328, -1])); d['꼬리 휨 최대'] = best(lambda b: abs(b['M']))
    Tm, Fm = abs(d['비틀림 최대']['T']), 378. if mu == .4 else 526.
    d['같이 큰 순간'] = best(lambda b: abs(b['T'])/Tm+np.maximum(ft(b, 1), ft(b, -1))/Fm)
    for n, v in d.items(): print(mu, n, v, flush=True)
    b0 = B[-1]; print('부호 확인: 비틀림과 (왼 328 밀기 - 오른 328 밀기) 의 상관', round(float(np.corrcoef(b0['T'].ravel(), (b0['P'][.328, -1]-b0['P'][.328, 1]).ravel())[0, 1]), 2)); ALL[str(mu)] = d
(HERE/'out/c45_land.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), mass=round(float(pt[:, 0].sum()), 3), **ALL), ensure_ascii=False, indent=1), encoding='utf8')
