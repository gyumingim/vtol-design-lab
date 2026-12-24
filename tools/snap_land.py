"""순간 하중: 착지를 시간에 따라 풀어 (fea_global.drop_sus) 몸통 단면 휨 / 허브 휨이 가장 큰 순간의 하중을 뽑음. python tools/snap_land.py -> $FEA_WORK/snap.pkl, results_2m/snap_land.json
정적 15.6 g 표에는 꼬리·붐이 흔들려 커지는 몫이 없음 (12-25 독립 검사). 경우: 5 km/h, 짐, 마찰 0.7, 땅에 3 m/s 로 끝까지 미끄러짐 (나쁜 쪽 가정) + 참고 (실제 표본의 99 % 미끄럼 0.18 m/s)."""
import fea_core as C, fea_global as F, legs2 as L, numpy as np, json, pickle, datetime, math
SECX = (80., 311.6, 361.); CS = {}
for d, w in (((-1, 0), '앞으로 미끄러짐'), ((1, 0), '뒤로 미끄러짐'), ((0, -1), '옆으로 미끄러짐')):
    CS[f'순간 5 km/h 마찰 0.7 {w}'] = (d, 3., .7); CS[f'참고 순간 5 km/h 마찰 0.7 {w} 0.18 m/s'] = (d, .18, .7)
def at(E, el, X, x):      # 몸통 단면 휨 (My, Mz) N m
    for (a, b, *_, nm), e in zip(el, E):
        if nm == '몸통 껍질' and X[a][0] <= x < X[b][0]: t = (x-X[a][0])/(X[b][0]-X[a][0]); return np.array([(e[0][q]*(1-t)+e[1][q]*t)/1e3 for q in (4, 5)])
def main():
    f, _ = F.model(); M = F.masses(f)+[(('f', 235), (202.5, 0, -22.), C.PAY)]; key = f.key; HB = {(s, x): next(i for i, (a, b, *_, nm) in enumerate(f.el) if nm == '붐관 Ø25/23 안쪽' and abs(f.X[a][0]-x) < .1 and f.X[a][1]*s > 0) for s in (1, -1) for x in (131, 315)}; O, R = {}, {}
    for nm, (d, v, mu) in CS.items():
        H = []; q = F.drop_sus(f, M, 1.39, L.suscurve(mu, .2, 8.), slide=(d[0]*v, d[1]*v), mu=mu, hist=H); V = H.pop(0); best = {}; hub = {}
        for t, z, za, fc, ft in H:
            u = V@z; E = f.forces(u)
            for x in SECX:
                m = at(E, f.el, f.X, x); s = float(np.hypot(*m))
                if s > best.get(x, (0,))[0]: best[x] = (s, m, t, u, V@za, fc, ft)
            for (s, x), i in HB.items():
                m = math.hypot(*E[i][0][4:6])/1e3
                if m > hub.get('M', 0): hub = dict(M=m, s=s, x=x, t=t, u=u)
        s = hub['s']; h = {}; u = hub['u']; sg = np.array([1, s, 1.])
        for x in (131, 315):      # 허브가 붐에게서 받는 힘 (왼쪽이면 오른쪽 거울)
            a, b = f.el[HB[s, x]][:2]; k, T, _ = f.Ke[HB[s, x]]; g = T.T@k@T@np.r_[u[6*a:6*a+6], u[6*b:6*b+6]]; h[x] = (-g[:3]*sg, -g[3:6]*np.array([s, 1, s]))
        O[nm] = dict(몸통={x: dict(t=b[2], u=b[3], acc=b[4].reshape(-1, 6)/1e3, F=b[5], fr=b[6], M=b[1]) for x, b in best.items()}, 허브=h, 허브M=hub['M']); fh = [round(math.hypot(*h[x][1][1:])/1e3, 1) for x in (131, 315)]
        R[nm] = dict(땅반력_g=q['땅반력_최대_g'], 스파안전율=q['스파안전율'], 단면휨Nm={str(x): dict(My=round(float(b[1][0]), 1), Mz=round(float(b[1][1]), 1), 때ms=round(b[2]*1e3, 1), 발N=b[5].round().tolist()) for x, b in best.items()}, 허브휨Nm=round(hub['M'], 1), 허브_앞뒤=fh, 허브때ms=round(hub['t']*1e3, 1)); print(nm, json.dumps(R[nm], ensure_ascii=False), flush=True)
    pickle.dump(dict(O=O, M=M), open(C.WORK/'snap.pkl', 'wb')); (C.ROOT/'results_2m/snap_land.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻=__doc__, 경우=R), ensure_ascii=False, indent=1), encoding='utf8')
def bodycases(D, f, BD):      # fea_body 에 경우로 넣기: 마디마다 다른 가속도, 발마다 다른 힘 (다리 힘은 좌우 평균, 앞뒤 따로)
    d = pickle.load(open(C.WORK/'snap.pkl', 'rb')); M = d['M']; G0 = C.G0; N = []; seen = {}
    for nm, c in d['O'].items():
        for x, s in c['몸통'].items():
            if any(n0 == nm and abs(t-s['t']) < 1.5e-3 for n0, t in seen.items()) or x == 80.: continue
            seen[nm] = s['t']; k = f'{nm} @x{x:.0f}'; ac = s['acc']; tab = {}
            for kk, r, m in M: i = f.key[kk]; tab[tuple(np.round(r, 3))] = -(ac[i, :3]+np.cross(ac[i, 3:], np.array(r)-f.X[i])+[0, 0, G0])
            def fn(r, tab=tab, ac=ac):
                q = tab.get(tuple(np.round(r, 3)))
                if q is not None: return q
                i = f.key[('f', 235)]; return -(ac[i, :3]+np.cross(ac[i, 3:], np.array(r)-f.X[i])+[0, 0, G0])
            D['cases'][k] = dict(fn=fn, L=[], link=f.links(s['u']), extra=[M[-1]], a=0, al=0, c=0); N.append(k); Fz = s['F'].reshape(2, 2).mean(1); fr = -s['fr'].reshape(2, 2, 2).mean(1); r_ = fr.sum(0)/max(Fz.sum(), 1); mx, my = [math.copysign(.7 if abs(q) > .55 else .4, q) if abs(q) > .2 else 0. for q in r_]; my = abs(my); BD.SNAP[k] = dict(c=(1., mx, my, '4', 8. if .7 in (abs(mx), my) else 25., C.PAY), Fz=Fz.tolist())      # 다리 틀 해석이 있는 마찰 (0, 0.4, 0.7) 중 가까운 것; print('순간', k, 't', round(s['t']*1e3, 1), 'Fz 앞/뒤', Fz.round(1), '마찰', mx, my, '실제', r_.round(2), 'M', s['M'].round(1))
    return N
if __name__ == '__main__': main()
