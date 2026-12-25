"""순간 하중: 착지를 시간에 따라 풀어 (fea_global.drop_sus) 몸통 단면 휨 / 허브 휨이 가장 큰 순간의 하중을 뽑음. python tools/snap_land.py -> $FEA_WORK/snap.pkl, results_2m/snap_land.json
정적 15.6 g 표에는 꼬리·붐이 흔들려 커지는 몫이 없음 (12-25 독립 검사). 경우: 5 km/h, 짐, 마찰 0.7, 땅에 3 m/s 로 끝까지 미끄러짐 (나쁜 쪽 가정) + 참고 (실제 표본의 99 % 미끄럼 0.18 m/s)."""
import fea_core as C, fea_global as F, legs2 as L, numpy as np, json, pickle, datetime, math, os, sys
SNP = 'snap_표본.pkl' if os.environ.get('SNAP') == '표본' else 'snap.pkl'; SECX = (80., 311.6, 361.); SXA = (-29., 21., 61., 80., 151., 201., 236., 267., 311.6, 361., 421.); CS = {}
for d, w in (((-1, 0), '앞으로 미끄러짐'), ((1, 0), '뒤로 미끄러짐'), ((0, -1), '옆으로 미끄러짐')):
    CS[f'순간 5 km/h 마찰 0.7 {w}'] = (d, 3., .7); CS.update({f'참고 순간 5 km/h 마찰 0.7 {w} {q} m/s': (d, q, .7) for q in (.18, .5)})
def at(E, el, X, x, Q_=(4, 5)):      # 몸통 단면 휨 (My, Mz) N m
    for (a, b, *_, nm), e in zip(el, E):
        if nm == '몸통 껍질' and X[a][0] <= x < X[b][0]: t = (x-X[a][0])/(X[b][0]-X[a][0]); return np.array([(e[0][q]*(1-t)+e[1][q]*t)/1e3 for q in Q_])
def main():
    f, _ = F.model(); M = F.masses(f)+[(('f', 235), (202.5, 0, -22.), C.PAY)]; key = f.key; HB = {(s, x): next(i for i, (a, b, *_, nm) in enumerate(f.el) if nm == '붐관 Ø25/23 안쪽' and abs(f.X[a][0]-x) < .1 and f.X[a][1]*s > 0) for s in (1, -1) for x in (131, 315)}; O, R = {}, {}
    for nm, (d, v, mu) in CS.items():
        H = []; q = F.drop_sus(f, M, 1.39, L.suscurve(mu, .2, 8.), slide=(d[0]*v, d[1]*v), mu=mu, hist=H, KL=float(os.environ.get('SNAP_KL', 40)), dt=float(os.environ.get('SNAP_DT', 1e-5))); V = H.pop(0); best = {}; hub = {}
        for t, z, za, fc, ft in H:
            u = V@z; E = f.forces(u)
            for x in SECX:
                m = at(E, f.el, f.X, x); s = float(np.hypot(*m))
                if s > best.get(x, (0,))[0]: best[x] = (s, m, t, u, V@za, fc, ft)
            s = float(abs(at(E, f.el, f.X, 151., (3,))[0]))
            if s > best.get('비틀림', (0,))[0]: best['비틀림'] = (s, at(E, f.el, f.X, 151.), t, u, V@za, fc, ft)      # 몸통 비틀림이 가장 큰 순간
            for (s, x), i in HB.items():
                m = math.hypot(*E[i][0][4:6])/1e3
                if m > hub.get('M', 0): hub = dict(M=m, s=s, x=x, t=t, u=u)
        s = hub['s']; h = {}; u = hub['u']; sg = np.array([1, s, 1.])
        for x in (131, 315):      # 허브가 붐에게서 받는 힘 (왼쪽이면 오른쪽 거울)
            a, b = f.el[HB[s, x]][:2]; k, T, _ = f.Ke[HB[s, x]]; g = T.T@k@T@np.r_[u[6*a:6*a+6], u[6*b:6*b+6]]; h[x] = (-g[:3]*sg, -g[3:6]*np.array([s, 1, s]))
        O[nm] = dict(몸통={x: dict(t=b[2], u=b[3], acc=b[4].reshape(-1, 6)/1e3, F=b[5], fr=b[6], M=b[1]) for x, b in best.items()}, 허브=h, 허브M=hub['M']); fh = [round(math.hypot(*h[x][1][1:])/1e3, 1) for x in (131, 315)]
        R[nm] = dict(땅반력_g=q['땅반력_최대_g'], 스파안전율=q['스파안전율'], 단면휨Nm={str(x): dict(My=round(float(b[1][0]), 1), Mz=round(float(b[1][1]), 1), 때ms=round(b[2]*1e3, 1), 발N=b[5].round().tolist()) for x, b in best.items()}, 허브휨Nm=round(hub['M'], 1), 허브_앞뒤=fh, 허브때ms=round(hub['t']*1e3, 1)); print(nm, json.dumps(R[nm], ensure_ascii=False), flush=True)
    for nm, c in O.items():
        for x, s in c['몸통'].items(): R[nm]['단면휨Nm'][str(x)]['모든단면'] = {str(q): round(float(np.hypot(*at(f.forces(s['u']), f.el, f.X, q))), 2) for q in SXA}; R[nm]['단면휨Nm'][str(x)]['비틀림'] = {str(q): round(abs(float(at(f.forces(s['u']), f.el, f.X, q, (3,))[0])), 2) for q in SXA}
    pickle.dump(dict(O=O, M=M), open(C.WORK/'snap.pkl', 'wb')); (C.ROOT/'results_2m/snap_land.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻=__doc__, 경우=R), ensure_ascii=False, indent=1), encoding='utf8')
def samples():      # S7 확인용: 실제 표본 착지 몇 개에서 단면 힘이 가장 큰 순간들 -> $FEA_WORK/snap_표본.pkl (fea_body 에 SNAP=표본 으로)
    import sys; sys.path.insert(0, str(C.ROOT/'study_s7')); import dyn_all as DA; f, _ = F.model(); M0 = F.masses(f); Mp = M0+[(('f', 235), (202.5, 0, -22.), .32)]; ZZ = [np.load(C.ROOT/f'study_s7/{q}.npz') for q in ('dyn_all_60모드', 'dyn_all')]; Z = ZZ[0]; c = {n: i for i, n in enumerate(Z['이름'])}; O, R = {}, {}
    rg = np.random.default_rng(20261225); RND = [(f'무작위 {k}{j}', k, 'M21', float(q)) for k, n in (('n', 8), ('v', 3)) for j, q in enumerate(rg.uniform(0, 99.9, n))]      # M21 순위를 고르게 뽑음 = 무작위 착지
    for lab, k, by, q in (('가운데', 'n', 'M21', 50), ('M21 95 %', 'n', 'M21', 95), ('비틀림 99 %', 'n', 'T151', 99), ('M312 99 %', 'n', 'M312', 99), ('1.4 m/s M21 90 %', 'v', 'M21', 90), ('확인 비틀림 가운데', 'n', 'T151', 50), ('확인 M21 99 %', 'n', 'M21', 99), ('확인 M361 95 %', 'n', 'M361', 95), ('확인 거친 M312 95 %', 'r', 'M312', 95), *RND):
        z = ZZ['확인' in lab or '무작위' in lab][k]; i = np.argsort(z[:, c[by]])[int(len(z)*q/100)]; T = DA.table(k); r = next(T[(T.src == z[i, 0]) & (T.i == z[i, 1])].itertuples()); M = Mp if r.payload_kg > 0 else M0; H = []; best = {}
        F.drop_sus(f, M, r.v_down, L.suscurve(r.mu, .2, 8.), T=.3, slide=(-r.v_fwd_body, r.v_right_body), mu=r.mu, roll=r.roll_rel_deg, pitch=-r.pitch_rel_deg, hist=H); V = H.pop(0)
        for t, y, za, fc, ft in H:
            E = f.forces(V@y)
            for n, x, Q_ in (('M21', 21., (4, 5)), ('M151', 151., (4, 5)), ('T151', 151., (3,)), ('M312', 311.6, (4, 5)), ('M361', 361., (4, 5))):
                s = float(np.linalg.norm(at(E, f.el, f.X, x, Q_)))
                if s > best.get(n, (0,))[0]: best[n] = (s, t, V@y, V@za, fc, ft)
        '무작위' in lab and best.pop('M361')      # M312 와 거의 같은 때
        nm = f'순간 표본 {lab} ({int(r.src)}-{int(r.i)})'; O[nm] = dict(몸통={n: dict(t=b[1], u=b[2], acc=b[3].reshape(-1, 6)/1e3, F=b[4], fr=b[5], M=np.array([b[0], 0])) for n, b in best.items()}, 짐=bool(r.payload_kg > 0))
        R[nm] = dict(착지=dict(묶음=k, src=int(r.src), i=int(r.i), 내려옴=round(float(r.v_down), 2), 마찰=round(float(r.mu), 2), 좌우=round(float(r.roll_rel_deg), 1), 앞뒤=round(float(r.pitch_rel_deg), 1)), 단면휨Nm={n: dict(값=round(b[0], 2), 때ms=round(b[1]*1e3, 1), 발N=b[4].round().tolist(), 모든단면={str(x): round(float(np.hypot(*at(f.forces(b[2]), f.el, f.X, x))), 2) for x in SXA}, 비틀림={str(x): round(abs(float(at(f.forces(b[2]), f.el, f.X, x, (3,))[0])), 2) for x in SXA}) for n, b in best.items()}); print(nm, json.dumps(R[nm]['착지'], ensure_ascii=False), {n: round(b[0], 1) for n, b in best.items()}, flush=True)
    pickle.dump(dict(O=O, M=M0, Mp=Mp), open(C.WORK/'snap_표본.pkl', 'wb')); (C.ROOT/'results_2m/snap_samples.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻='S7 표본 착지의 센 순간', 경우=R), ensure_ascii=False, indent=1), encoding='utf8')
def bodycases(D, f, BD):      # fea_body 에 경우로 넣기: 마디마다 다른 가속도, 발마다 다른 힘 (다리 힘은 좌우 평균, 앞뒤 따로)
    d = pickle.load(open(C.WORK/SNP, 'rb')); M = d['M']; G0 = C.G0; N = []; seen = {}; dm, MI = C.cKDTree(f.X).query(f.X*[1, -1, 1]); assert dm.max() < 13.1 and len(set(MI)) == len(MI); ZG = d.get('ZG', F.ZG); LGK = {k[1] for k in pickle.load(open(C.WORK/'legs.pkl', 'rb'))}; NEW = (0., .4, 2, 41.) in LGK; MU = .4 if NEW else .7      # 12-26: 새 다리 (행정 56) 의 다리 힘 표는 마찰 0.4, 눌림 20·41 mm. 발 높이는 순간 하중 파일이 정함
    if NEW != ('ZG' in d): print('  ! 다리 힘 표와 순간 하중의 다리가 서로 다름 (행정 56 다리 ↔ 예전 다리): 견줌용으로만')
    for nm, c in d['O'].items():
        M = d['Mp'] if c.get('짐') else d['M']; sm = '표본' in nm
        if sm and os.environ.get('SNAP1', '') not in nm: continue
        for x, s in c['몸통'].items():
            if any(n0 == nm and abs(t-s['t']) < 1.5e-3 for n0, t in seen.items()) or (x in (80., '비틀림') and '옆' not in nm and 'M0' not in d or 'M0' in d and x == '비틀림' and '옆' not in nm): continue      # 표본은 x 가 글자
            py = s.get('짐', True); M = M if sm else d['M'] if py else d['M0']      # 12-25 밤: 순간마다 짐 있음/없음 (새 다리 하중표)
            seen[nm] = s['t']; k = f'{nm} @{x}' if isinstance(x, str) else f'{nm} @x{x:.0f}'; ac, us = s['acc'], s['u'].reshape(-1, 6)
            if '옆' in nm and s['fr'].reshape(4, 2)[:, 1].sum() > 0: mm_ = np.array([1, -1, 1, -1, 1, -1.]); s = dict(s, F=s['F'].reshape(2, 2)[:, ::-1].ravel(), fr=s['fr'].reshape(2, 2, 2)[:, ::-1]*[1, -1]); ac, us = [q[MI]*mm_ for q in (ac, us)]      # 되튀어 끌림이 반대로 바뀐 순간: 좌우 거울로 뒤집음
            if '옆' not in nm and not sm: ac, us = [(q+q[MI]*np.array([1, -1, 1, -1, 1, -1.]))/2 for q in (ac, us)]      # 앞뒤 경우: 자기와 거울상의 평균 (좌우 발이 번갈아 튀는 몫을 뺌, 둘 다 평형이라 평균도 평형)
            us = us.reshape(-1); tab = {}
            for kk, r, m in M: i = f.key[kk]; tab[tuple(np.round(r, 3))] = -(ac[i, :3]+np.cross(ac[i, 3:], np.array(r)-f.X[i])+[0, 0, G0])
            def fn(r, tab=tab, ac=ac):
                q = tab.get(tuple(np.round(r, 3)))
                if q is not None: return q
                i = f.key[('f', 235)]; return -(ac[i, :3]+np.cross(ac[i, 3:], np.array(r)-f.X[i])+[0, 0, G0])
            D['cases'][k] = dict(fn=fn, L=[], link=f.links(us), extra=[M[-1]] if (c['짐'] if sm else py) else [], a=0, al=0, c=0); N.append(k); Fz = s['F'].reshape(2, 2).mean(1); fr = -s['fr'].reshape(2, 2, 2).mean(1);
            a = int('옆' in nm or sm and np.abs(fr[:, 1]).sum() > np.abs(fr[:, 0]).sum()); BD.SNAP[k] = dict(부분=[], ZG=ZG); s1, s0 = ((20.,)*2 if s['t'] < .015 else (41.,)*2) if NEW else (8., 25.)      # 눌림: 땅에 닿고 15 ms (2 m/s 로 약 30 mm) 를 경계로 가까운 표 (추정, 다리 힘 나눔은 눌림에 거의 안 바뀜)
            if '옆' not in nm and not sm: fr[:, 1] = 0      # 거울 평균을 썼으니 옆 끌림도 0
            for i in (0, 1):      # 틀마다: 끌림 0.7 풀이 (앞뒤 / 옆, 옆이 반대면 거울) 와 곧은 풀이를 실제 끌림 비로 섞음. 12-25: 앞·뒤 틀 끌림이 서로 반대인 순간 (0.18·0.5 m/s) 을 못 나눠 150 N 이 배 밑 전체로 새던 것 고침
                w = fr[i]/max(Fz[i], 1e-6)/MU; on = np.arange(2) == i; pp = [(dict(c=(1., float(np.sign(w[0]))*MU, 0., '4', s1, C.PAY)), abs(w[0])), (dict(c=(1., 0., MU, '4', s1, C.PAY), 거울=bool(w[1] < 0)), abs(w[1]))]; pp = [(q, w_) for q, w_ in pp if w_ > .02]
                BD.SNAP[k]['부분'] += [dict(거울=False, **{'c': (1., 0., 0., '4', s0, C.PAY)}, Fz=(Fz*(1-sum(w_ for _, w_ in pp))*on).tolist())]+[{'거울': False, **q, 'Fz': (Fz*w_*on).tolist()} for q, w_ in pp]
            ff = [(m*fn(r), np.array(r)) for _, r, m in M]; ft_ = [(np.array([p_['c'][1], p_['c'][2]*(-1 if p_['거울'] else 1), 1.])*p_['Fz'][i], np.array([F.LEG[i][0], y_, ZG+p_['c'][4]])) for p_ in BD.SNAP[k]['부분'] for i in (0, 1) for y_ in (L.FY, -L.FY)]; o_ = np.array([202.5, 0, 0]); BD.SNAP[k]['나머지'] = (-sum(a_ for a_, _ in ff+ft_), -sum(np.cross(b_-o_, a_) for a_, b_ in ff+ft_)); print('나머지 N, N m', BD.SNAP[k]['나머지'][0].round(1), (BD.SNAP[k]['나머지'][1]/1e3).round(1))
            CP, os_ = BD.P['CP'], np.array([182.6, 0, 78.]); T_ = sum(np.cross(np.array(r)-os_, m*fn(r)) for q_, r, m in M if q_[0] in 'ftv')+sum(np.cross(b_-os_, a_) for a_, b_ in ft_)+BD.SNAP[k]['나머지'][1]+np.cross(o_-os_, BD.SNAP[k]['나머지'][0]); lk = D['cases'][k]['link']; pq = [(('f', 266), ('pin', s_)) for s_ in (1, -1)]
            T_ = T_+sum(np.cross(np.array([CP['x'], 0, CP['z']])-os_, lk[q_][0]*[1, 0, 1]) for q_ in pq); dz = T_[1]/2/(CP['x']-os_[0]); [lk.__setitem__(q_, (lk[q_][0]+[0, 0, dz], lk[q_][1])) for q_ in pq]; print('  스파 둘레 피치 나머지 N m', round(T_[1]/1e3, 2), '-> 핀마다 N', round(dz, 1))      # 모드 자르기로 남은 몫 (몸통 격자에서는 핀만 이 회전을 막음)
            print('순간', k, 't', round(s['t']*1e3, 1), 'Fz 앞/뒤', Fz.round(1), '끌림/누름 앞·뒤', (fr[:, a]/np.maximum(Fz, 1)).round(2), 'M', s['M'].round(1))
    return N
if __name__ == '__main__': samples() if '표본' in sys.argv else main()
