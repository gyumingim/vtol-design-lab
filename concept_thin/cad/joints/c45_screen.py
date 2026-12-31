"""착지의 모든 순간을 단위 힘의 풀 응력 (c45_crack.py ... save=1, 곧은 풀이) 으로 훑어 가장 나쁜 순간을 고름 -> out/c45_screen.json, c45_feet.json 에 s… 를 더함
점수 = 볼 풀 (옆판 한쪽, 5x5 mm 평균) 과 관 풀 (x 5 mm, 30도 평균) 의 sqrt(당김² + 전단²), MPa. 땅 마찰 0.4, 부싱 .15, 3도까지, 3.6 km/h, 스프링 ±10 %, 통 힘 .8~1.2. 비틀림 12, 20 Hz. 왼쪽과 오른쪽을 바꾼 거울 경우도 셈. 볼트 힘 배수는 c45_land.py 와 같음"""
import sys, pathlib, json, datetime, numpy as np, os; HERE = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parents[1])); os.chdir(HERE.parents[1])
import layout as X, hoop, glass, axleg
HZ = [int(v) for v in sys.argv[1:]] or [12, 20]; U = {}      # python c45_screen.py 14 16 : 다른 떨림. 결과 파일에는 더해짐
for n, nm in dict(T='twist10+U0', M='twist0.0001+Um', rd='twist0.0001+Urd', ru='twist0.0001+Uru', ld='twist0.0001+Uld', lu='twist0.0001+Ulu', r2='twist0.0001+Ur', l2='twist0.0001+Ul').items():
    d = np.load(HERE/f'out/c45g_L2unit_{nm}.npz'); x = d['X']; xt = d['XT']; key = np.r_[np.floor(x[:, 0]/5)*1000+np.floor(x[:, 2]/5)*2+(d['q'] > 0), 1e7+np.floor(xt[:, 0]/5)*1000+np.floor(np.degrees(np.arctan2(xt[:, 2]-74, xt[:, 1]))/30)+20]
    ks, inv = np.unique(key, return_inverse=True); w = np.r_[d['A'], d['AT']]; ar = np.bincount(inv, w); vec = np.r_[np.c_[d['S'], d['n']], np.c_[d['ST'], d['nT']]]; big = ar > 8; U[n] = np.stack([np.bincount(inv, w*vec[:, k])/ar for k in range(4)], 1)[big]/(10. if n in 'TM' else 100.); KS_ = ks[big]
CH = KS_ < 1e7; N_ = list(U)
def score(L):
    S = sum(np.outer(L[n], U[n].ravel()) for n in N_).reshape(len(L['T']), -1, 4); return np.sqrt((S[..., :3]**2).sum(2)+np.maximum(S[..., 3], 0)**2)
def loads(T, M, r, l, r2, l2): return dict(T=T, M=M, rd=np.maximum(r, 0), ru=np.maximum(-r, 0), ld=np.maximum(l, 0), lu=np.maximum(-l, 0), r2=r2, l2=l2)
LJ = json.load(open('layout.json', encoding='utf8')); p = LJ['inputs']; I = LJ['items'] if 'items' in LJ else X.items(p); pt0, tg = X.points(p, I); q = p['hoop']; S = .041; P0 = np.array([.207, 0., .073]); mid = np.abs(pt0[:, 2]) < 1e-9; pt = np.r_[pt0[~mid], pt0[mid]*[.5, 1, 1, 1]+[0, 0, .0315, 0], pt0[mid]*[.5, 1, 1, 1]-[0, 0, .0315, 0]]
TL = X.cutset(p, pt0, tg, 1)[1]['꼬리관 뿌리']; xb, yb = np.array([.246, .328]), .0315; B = []; mu = .4
for fpk in (.8, 1., 1.2):
    cs = hoop.grid(1., hoop.T3, mus=(0., mu)); o = axleg.fall(q, pt, cs, T=.16, fpk=fpk, mub=.15); M, F = glass.cut(o, pt[:, 2] > 0, (0, 2), P0); T = M[:, :, 1].copy(); Fz = F[:, :, 2].copy()
    for i in (0, 1): f = q['foot'][i][1]/1e3; V = (o['F'][:, :, 2*i]-o['F'][:, :, 2*i+1])*(f-S)/(2*S); rx, rz = q['bar_x'][i]/1e3-P0[0], q['bar_z'][i]/1e3-P0[2]; T += rz*V[:, :, 0]-rx*V[:, :, 2]; Fz += V[:, :, 2]
    o0 = axleg.fall(q, pt0, cs, T=.16, fpk=fpk, mub=.15); Mt = glass.cut(o0, TL['sel'], (), TL['at'])[0][:, :, 1]; Mts = glass.sdof(Mt, TL['fr'], o['dt']); W = 0
    for k, sg in ((2, 1), (3, -1)): r = np.array(q['foot'][1])*[1, sg, 1]/1e3+o['d'][:, :, k]-[xb.mean(), 0, .0626]; fk = o['F'][:, :, k]; W = W+np.concatenate([fk, np.cross(r, fk)], 2)
    P = {(x, s): W[..., 2]/4+W[..., 3]*s/(4*yb)-W[..., 4]*(x-xb.mean())/(4*((xb[1]-xb[0])/2)**2) for x in xb for s in (1, -1)}
    for a in (0., .3):
        for hz in HZ:
            t = glass.sdof(T+(.286-P0[0])*a*Fz, float(hz), o['dt'])
            for tl, m in (('굳은', Mt), ('떨림', Mts)): B.append(dict(T=t, M=m, P=P, hz=hz, a=a, fpk=fpk, tl=tl, cs=cs, dt=o['dt']))
kp = 378/max(b['P'][.328, s].max() for b in B for s in (1, -1)); kl = 216/max(-b['P'][.328, s].min() for b in B for s in (1, -1)); print('배수', round(kp, 2), round(kl, 2), '꼬리 떨림 Hz', round(float(TL['fr']), 1), flush=True); D = lambda b, x, s: np.where(b['P'][x, s] > 0, -b['P'][x, s]*kp, -b['P'][x, s]*kl)      # + 아래로
out = {}; feet = json.loads((HERE/'c45_feet.json').read_text())
for hz in HZ:
    R = []; n_ = 0
    for b in B:
        if b['hz'] != hz: continue
        for mir in (1, -1):
            d = {(x, s): D(b, x, s*mir) for x in xb for s in (1, -1)}
            for j in range(b['T'].shape[1]):
                L = loads(b['T'][:, j]*mir, b['M'][:, j], d[.328, 1][:, j], d[.328, -1][:, j], d[.246, 1][:, j], d[.246, -1][:, j]); s = score(L); n_ += len(s); c = b['cs'][j]
                for nm, m_ in (('볼', CH), ('관', ~CH)):
                    e = s[:, m_]; mx = e.max(1); t = int(mx.argmax()); z = loads(L['T'][[t]], L['M'][[t]], *[np.zeros(1)]*4)
                    R.append(dict(풀=nm, MPa=round(float(mx[t]), 2), 발없이=round(float(score(z)[:, m_].max()), 2), 자리=float(KS_[m_][e[t].argmax()]), T=round(float(L['T'][t]), 1), M=round(float(L['M'][t]), 1), F=[round(float(d[k][t, j]), 1) for k in ((.328, 1), (.328, -1), (.246, 1), (.246, -1))], t_ms=round(t*b['dt']*1e3), mir=mir, pin=b['a'], fpk=b['fpk'], tail=b['tl'], case={k: c.get(k) for k in ('pitch', 'roll', 'mu', 'vx', 'vy', 'ks')}))
    for nm in ('볼', '관'):
        r = sorted([v for v in R if v['풀'] == nm], key=lambda v: -v['MPa']); pick = []; ID = lambda v: (v['mir'], *[v['case'][k] for k in ('pitch', 'roll', 'vx', 'vy')])
        for v in r:
            if ID(v) not in [ID(u) for u in pick]: pick.append(v)
            if len(pick) == 4: break
        out[f'{hz} {nm}'] = pick; print('==', hz, 'Hz', nm, '순간', n_, '비틀림 최대', round(float(max(abs(b['T']).max() for b in B if b['hz'] == hz)), 1), flush=True)
        for i, v in enumerate(pick): k = f"s{hz}{'ct'[nm == '관']}{i+1}"; feet[k] = [*v['F'], 0, v['M']]; feet[k+'z'] = [0, 0, 0, 0, 0, v['M']]; v['name'] = f"twist{v['T']:g}+{k}"; print('  ', v, flush=True)
for nm, L in (('i1', (-36.4, -2.6, -70., 84.4, -182.3, -35.6)), ('w', (0, 13.1, 109, -381, 0, 0)), ('p-', (-36.4, 29.4, 216, -378, 0, 0)), ('p+', (36.4, 29.4, 216, -378, 0, 0)), ('j1z', (-55.4, 4.7, 0, 0, 0, 0))): s = score(loads(*[np.array([float(v)]) for v in L])); print('견줌', nm, '볼', round(float(s[:, CH].max()), 2), '관', round(float(s[:, ~CH].max()), 2))
old = json.loads((HERE/'out/c45_screen.json').read_text(encoding='utf8')) if (HERE/'out/c45_screen.json').exists() else {}; old.pop('made', None); out = {**old, **out}; (HERE/'out/c45_screen.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), **out), ensure_ascii=False, indent=1), encoding='utf8'); (HERE/'c45_feet.json').write_text(json.dumps(feet, indent=0))
