"""S7 추가 2: 모든 표본 착지를 보 모델에 직접 (표 보간·3 m/s 미끄럼 없음). python study_s7/dyn_all.py <묶음> <k> <n> -> $FEA_WORK/dyn_<묶음>_<k>.npz ; 합치기: python study_s7/dyn_all.py 합치기 -> study_s7/dyn_all.npz
묶음: n = 표본, r = 거친, v = 표본 앞 3000 을 1.4 m/s 로, w = 0.7 m/s 이상만 1.4 m/s 로"""
import sys, pathlib, os, math; R = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(R.parent/'tools')); sys.path.insert(0, str(R))
import numpy as np, pandas as pd, scipy.linalg as sl; WK = pathlib.Path(os.environ['FEA_WORK']); FL = R.parent.parent/'vtol-design-lab-aero/study/flight/results'
SX = (-29., 21., 61., 80., 151., 201., 236., 267., 311.6, 361., 421.); NM = [*(f'M{x:.0f}' for x in SX), *(f'T{x:.0f}' for x in SX), 'c3', '스파', '바깥 스파', '꼬리관', 'V 관', '허브', '관절', '핀', 'g', '발']
def table(k):
    n, r = (pd.read_csv(FL/f) for f in ('landing_samples.csv.gz', 'landing_samples_rough.csv.gz')); n['src'] = 0; r['src'] = 1; n, r = (d[d.foot_peak_N > 0] for d in (n, r))
    if k == 'n': return n
    if k == 'r': return r
    d = n.iloc[:3000].copy() if k == 'v' else pd.concat([n, r]); d = d[d.v_down >= (.7 if k == 'w' else 0)].copy(); d['v_down'] = 1.4; return d
def check():      # 추가 3: 비행 자료의 기울기 부호와 drop_sus 의 부호를, 자료 속 발 힘으로 맞춰 봄 (roll_rel < 0 = 오른발 먼저, pitch_rel < 0 = 뒷발 먼저)
    d = pd.concat([table('n'), table('r')]); f = d[['f1_FR', 'f1_FL', 'f1_RR', 'f1_RL']].values; tot = f.sum(1); X, Y = np.array([121., 121., 284., 284.]), np.array([1, -1, 1, -1])*121.5; r, p = d.roll_rel_deg.values, d.pitch_rel_deg.values
    gap = Y*np.tan(np.radians(r))[:, None]-X*np.tan(np.radians(-p))[:, None]; o = {}      # main 이 넘기는 roll = +roll_rel, pitch = -pitch_rel 일 때 drop_sus 의 발 틈
    for nm, a, b, sg in (('좌우', r, p, Y), ('앞뒤', p, r, X-202.5)): m = (np.abs(a) > 2) & (np.abs(a) > 1.5*np.abs(b)); first = np.where((gap[m]*sg).sum(1) < 0, 1, -1); load = np.sign((f[m]*sg).sum(1)); o[nm] = (int(m.sum()), round(float((first == load).mean()), 3)); assert o[nm][1] > .9, (nm, o)
    return o
def main(k, i0, n):
    print('부호 확인', check()); import fea_global as F, legs2 as L; f, _ = F.model(); ORG = f.forces; key = {i: q for q, i in f.key.items()}; el = f.el; fe = [(i, f.X[a][0], f.X[b][0]) for i, (a, b, *_, nm) in enumerate(el) if nm == '몸통 껍질']; SE = [next((i, (x-a)/(b-a)) for i, a, b in fe if a <= x < b) for x in SX]
    HU = [i for i, (a, *_, nm) in enumerate(el) if nm == '붐관 Ø25/23 안쪽' and key[a][2] in (131, 315)]; FO = [i for i, (a, *_, nm) in enumerate(el) if nm == '붐관 Ø25/23 바깥쪽' and key[a][2] in (1.25, 416.75)]; PN = [(a, b, q) for a, b, q in f.sp if key[a] == ('f', 266)]; PK = {}
    G = {nm: [i for i, e in enumerate(el) if nm0 in e[4]] for nm, nm0 in (('스파', '안쪽 스파'), ('바깥 스파', '바깥 스파'), ('꼬리관', '꼬리관'), ('V 관', 'V 판 관'))}
    def rec(u):
        E = ORG(u); up = lambda q, v: PK.__setitem__(q, max(PK.get(q, 0.), v)); m = lambda e: math.hypot(e[4], e[5])/1e3
        for x, (i, t) in zip(SX, SE):
            a, b = E[i]; y, z = (a[4]*(1-t)+b[4]*t)/1e3, (a[5]*(1-t)+b[5]*t)/1e3; up(f'M{x:.0f}', math.hypot(y, z)); up(f'T{x:.0f}', abs(a[3]*(1-t)+b[3]*t)/1e3)
            if x == 361.: up('c3', max(.24*y, -.29*y)+.21*abs(z))
        for nm, I in G.items():
            for i in I:
                for nd, e in zip(el[i][:2], E[i]):
                    if nm != '스파' or abs(f.X[nd][1]) >= 40: up(nm, abs(e[0])/el[i][2]['A']+m(e)*1e3*el[i][2]['D']/2/el[i][2]['I'])
        for i in HU: up('허브', m(E[i][0]))
        for i in FO: up('관절', m(E[i][0]))
        for a, b, q in PN: r = f.X[b]-f.X[a]; ua, ub = u[6*a:6*a+6], u[6*b:6*b+6]; up('핀', abs(q[2]*(ub[:3]-ua[:3]-np.cross(ua[3:], r))[2]))
        return E
    f.forces = rec; M0 = F.masses(f); Mp = M0+[(('f', 235), (202.5, 0, -22.), .32)]; eig = sl.eigh; CA = {}; pk = [False]
    def ceig(*a, **q):
        if pk[0] not in CA: CA[pk[0]] = eig(*a, **q)
        return CA[pk[0]]
    sl.eigh = ceig; d = table(k).iloc[i0::n]; o = []
    for j, r in enumerate(d.itertuples()):
        PK.clear(); pk[0] = r.payload_kg > 0; s = math.hypot(r.v_fwd_body, r.v_right_body); q = F.drop_sus(f, Mp if pk[0] else M0, r.v_down, L.suscurve(r.mu, .2, 8.), T=.3, slide=(-r.v_fwd_body, r.v_right_body), mu=r.mu, roll=r.roll_rel_deg, pitch=-r.pitch_rel_deg)      # 추가 3: 부호 = check()
        PK.update(g=q['땅반력_최대_g'], 발=q['발하나_최대N']); o.append([r.src, r.i]+[PK[a] for a in NM])
        if j % 100 == 0: print(k, i0, j, len(d), flush=True)
    np.savez(WK/f'dyn_{k}_{i0}.npz', d=np.array(o, np.float64))
if __name__ == '__main__':
    if sys.argv[1] == '합치기': o = {k: np.concatenate([np.load(p)['d'] for p in sorted(WK.glob(f'dyn_{k}_*.npz'))]) for k in 'nrvw'}; o = {k: v[np.lexsort((v[:, 1], v[:, 0]))].astype(np.float32) for k, v in o.items()}; np.savez_compressed(R/'dyn_all.npz', 이름=np.array(['src', 'i']+NM), **o); print({k: v.shape for k, v in o.items()})
    else: main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
