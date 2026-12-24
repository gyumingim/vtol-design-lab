"""2차 맞춤 (PREREG 6절): 기울임 0도와 4도를 같은 절차로 따로 맞춤. 맞춤용 씨앗 3,000,000번대만. python tune2.py scan|pick"""
import pin, sys; from tests import *; from tests import _B; S0 = 3_000_000
def rec(P, C, dl, ax):      # 10도에서 되돌아오기: 반대 넘침, 뒤 2 s 각속도 rms
    y = y0(pos=(0, 0, -10), eul=(10, 0, 0) if ax == 0 else (0, 10, 0), lift=420.); L = fly(P, C, T=6, y=y, every=2, delay=dl)[3]; c = 7+ax; return round(-L[:, c].min(), 1), round(float(np.sqrt((L[len(L)*2//3:, 10+ax]**2).mean())), 2)
def steady(P, C, u, ang, T=40., **k): y, S, TD, _ = fly(P, C, h=10., T=T, score=10., wind=(-u*np.cos(np.radians(ang)), -u*np.sin(np.radians(ang)), 0, 0), noise=SENS, seed=S0+int(u*10)+ang, **k); return S
def grow(S): return bool((S[41] > 1.2*S[40] and S[41] > 2) or (S[43] > 1.2*S[42] and S[43] > 2))
def okw(S): return bool(okh(S)) and not grow(S)
def wl(P, C, ang, lo=5, hi=17):
    b = lo-1
    for u in range(lo, hi):
        if not okw(steady(P, C, u, ang)): return b
        b = u
    return b
def jobw(a): t, g, ang, cn = (*a, 1.)[:4]; P = plant_(tilt=t, cn90=cn); return wl(P, ctl(P, _B['a'], {**G0, **g}), ang)
def jobt(a):      # 난류 옆바람 60 s: 합격(1/0), 잃음(1/0), 최대 요 어긋남
    t, g, u, ang, i, cn = a; r = np.random.default_rng(S0+500+i); P = plant_(tilt=t, cn90=cn, terr=r.uniform(-1, 1, 8).tolist()); y, S, TD, _ = fly(P, ctl(plant_(tilt=t), _B['a'], {**G0, **g}), h=10., T=60., score=5., wind=(-u*np.cos(np.radians(ang)), -u*np.sin(np.radians(ang)), u, 1), noise=SENS, seed=S0+700+i); return [int(okh(S)), int(S[0] != 0), S[6]]
def evt(pool, t, g, cn=1., n=16, W=(5., 6., 7., 8., 9., 10., 11.), A=(60, 90, 120)):
    J = [(t, g, u, a, i, cn) for u in W for a in A for i in range(n)]; r = np.array(pool.map(jobt, J, chunksize=6)).reshape(len(W), len(A), n, 3); return {round(u*KM): [f'{int(r[k, j, :, 0].sum())}/{n} 잃음 {int(r[k, j, :, 1].sum())}' for j in range(len(A))] for k, u in enumerate(W)}
def jobm(a):
    t, g, i, pay = a; rng = np.random.default_rng(S0+i); j = mission(i, rng, pay, tilt=t); f = dict(j['fly']); f['seed'] = S0+i; w = f['wind']; f['yaw'] = float((np.degrees(np.arctan2(-w[1], -w[0]))+rng.normal(0, 10)) % 360); P = plant_(**j['plant']); Q = plant_(tilt=t, payload=pay); y, S, TD, _ = fly(P, ctl(Q, _B['a'], {**G0, **g}), noise=SENS, **f); return [S[0], S[11], S[12], S[13], S[14], S[29], S[2]]
def ev(pool, t, g, n=24):
    A = (0, 30, 60, 90, 120, 150, 180, 270); w = pool.map(jobw, [(t, g, a) for a in A], chunksize=1); m = np.array(pool.map(jobm, [(t, g, i, (0., .32)[i % 2]) for i in range(n)], chunksize=2)); P = plant_(tilt=t); C = ctl(P, _B['a'], {**G0, **g}); d = {f'{x*2.5:.0f}ms': [rec(P, C, x, a) for a in (0, 1)] for x in (8, 24, 32, 40)}
    return dict(바람한계=dict(zip(A, w)), 지연=d, 천이=dict(잃음=int((m[:, 0] != 0).sum()), 아래_최소=round(m[:, 1].min(), 1), 위_50_95=np.percentile(m[:, 2], [50, 95]).round(1).tolist(), 받음각최대=round(m[:, 3].max(), 1), 모터몫_50_95=np.percentile(m[:, 4], [50, 95]).round(2).tolist(), 착지=int(m[:, 5].sum())))
B_ = dict(krp=8., kat=3.8, ktz=2.)
Y_ = dict(B_, kyr=3., kya=1.3); SETS = dict(v3=[Y_, dict(Y_, dutyy=.9), dict(Y_, dutyy=.9, kiyr=1.6), dict(Y_, dutyy=.9, kyr=4.), dict(Y_, dutyy=.9, krp=7., kat=3.2)], scan2=[dict(B_, kyr=3., kya=1.3), dict(B_, kat=4.5, kyr=3., kya=1.3), dict(B_, kyr=4., kya=1.3), dict(B_, kyr=4., kya=1.6, kiyr=1.6)])
def jobf(a):      # 리프트 모터 1개 정지, 호버 30 m
    t, g, m, d, w, i = a; P = plant_(tilt=t); y, S, TD, _ = fly(P, ctl(P, _B['a'], {**G0, **g}), h=30., T=70., prog=(0, 8., -1, 2, 1, 1), fl=(m, 0, 3., d, 0), wind=w, seed=S0+i, noise=SENS); return int(S[0] == 0 and TD[0] > 0 and TD[1] <= 2.13 and TD[3] <= 15)
def evf(pool, t, g): J = [(t, g, m, d, w, 50+i) for m in range(4) for d in (.1, .3) for i, w in enumerate(((0, 0, 0, 0), (-3, 0, 3, 1), (0, 3, 3, 1)))]; r = np.array(pool.map(jobf, J, chunksize=2)).reshape(4, 2, 3); return {n: r[m].tolist() for m, n in enumerate(('앞오른쪽', '뒤왼쪽', '앞왼쪽', '뒤오른쪽'))}
if __name__ == '__main__':
    plant_()
    with mp.Pool(2, initializer=plant_) as pool:
        for t in (0., 4.):
            if sys.argv[1] in ('cand', 'v3'): break
            if sys.argv[1] in SETS:
                for g in SETS[sys.argv[1]]: print(t, g, json.dumps(ev(pool, t, g), ensure_ascii=False), flush=True)
            if sys.argv[1] == 'fail3':
                for fr, fa in ((10., 3.), (18., 2.)): e = evf(pool, t, dict(B_, kyr=3., kya=1.3, kiyr=1.6, dutyy=.9, fkr=fr, fka=fa)); print(t, fr, fa, sum(np.sum(v) for v in e.values()), json.dumps(e, ensure_ascii=False), flush=True)
            if sys.argv[1] == 'fail':
                for fr, fa in ((10., 3.), (7., 3.), (14., 3.), (10., 5.), (14., 5.), (10., 2.)): e = evf(pool, t, dict(B_, fkr=fr, fka=fa)); print(t, fr, fa, sum(np.sum(v) for v in e.values()), json.dumps(e, ensure_ascii=False), flush=True)
        if sys.argv[1] == 'cand':      # python tune2.py cand 0,4,6,8 : 같은 이득으로 기울임·요 상한만 바꿔 난류 옆바람 (맞춤용 씨앗)
            for t in map(float, sys.argv[2].split(',')):
                for dy in (.8, .9): g = dict(B_, kyr=3., kya=1.3, fkr=18. if t else 10., fka=2. if t else 3., dutyy=dy); print(f'기울임 {t:g} 요상한 {dy}  [60, 90, 120도]', json.dumps(evt(pool, t, g, float(sys.argv[3]) if len(sys.argv) > 3 else 1.), ensure_ascii=False), flush=True)
        if sys.argv[1] == 'v3':      # 3판 표에서 다시 확인: 이득 후보 x 모양 (맞춤용 씨앗)
            for t in (0., 4.):
                for g in SETS['v3']: print('기울임', t, g, json.dumps(dict(ev(pool, t, g), 난류_60_90_120=evt(pool, t, g, n=8, W=(4., 5., 6., 7.), A=(60, 90, 120, 180))), ensure_ascii=False), flush=True)
