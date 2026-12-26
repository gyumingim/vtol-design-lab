"""안쪽 스파 (Ø20/16) 와 날개 껍질을 두 보로 보고, 구멍 틈 (지름 0.4) 안에서 어디가 얼마나 눌리는지 풂 -> out/spar_beam.json. python spar_beam.py
날개: y 110~411, 굽힘 굳기 = PLA 겉껍질 1.0 (E 2700, 단면에서 셈). 하중: 허브 y 391 에 힘 P, y 411 에 바깥 날개 휨 12.7 N·m. P 는 뿌리 y 115 의 스파 휨이 layout.json 의 값이 되게 맞춤. 스파: 옆판 y ±31.5 두 곳에서 잡힘.
접촉: 밀기만, 받침 굳기 k (N/mm 당 mm). k 는 모르므로 300 / 1000 두 값. 바깥 스파와 나눠 드는 몫은 안 셈 (안전한 쪽)."""
import os; os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1'); import sys; from jwing import *; import datetime; from shapely.geometry import Polygon; import shapely
LC = json.load(open(HERE.parents[1]/'layout.json', encoding='utf8'))['loads']['cases']['착지 3.6 km/h, 3도까지']; M115 = LC['앞 스파 y 115']['Nm']*1e3; MO = 12.7e3; P = (M115-MO)/(391-115); EIS = 53700*np.pi/64*(20**4-16**4)
def EIw(y):
    p, q = wsec(y); S = Polygon(np.vstack([p[:, [0, 2]], q[::-1][:, [0, 2]]])); K = S.difference(S.buffer(-1.)); x0, z0, x1, z1 = S.bounds; X, Z = np.meshgrid(np.arange(x0, x1, .5), np.arange(z0, z1, .25)); m = shapely.contains_xy(K, X, Z); z = Z[m]; return 2700*((z-z.mean())**2).sum()*.125
def beam(n, dy, EI):
    K = np.zeros((2*n, 2*n))
    for i in range(n-1): a = 12*EI[i]/dy**3; q = [2*i, 2*i+1, 2*i+2, 2*i+3]; K[np.ix_(q, q)] += a*np.array([[1, dy/2, -1, dy/2], [dy/2, dy*dy/3, -dy/2, dy*dy/6], [-1, -dy/2, 1, -dy/2], [dy/2, dy*dy/6, -dy/2, dy*dy/3]])
    return K
def solve(k, g, dy=2., flare=lambda y: 0*y):
    ys = np.arange(31, 411+.1, dy); yw = np.arange(111, 411+.1, dy); ns, nw = len(ys), len(yw); o = int(round((yw[0]-ys[0])/dy)); Ks = beam(ns, dy, np.full(ns, EIS)); Kw = beam(nw, dy, np.interp(yw+dy/2, np.linspace(111, 410, 12), [EIw(y) for y in np.linspace(111, 410, 12)])); N = 2*(ns+nw); K0 = np.zeros((N, N)); K0[:2*ns, :2*ns] = Ks; K0[2*ns:, 2*ns:] = Kw
    K0[0, 0] += 1e7; K0[1, 1] += 1e10; f = np.zeros(N); j = int(np.argmin(abs(yw-391))); f[2*ns+2*j] = P; f[-1] = MO; G_ = g+flare(yw); c = np.zeros(nw, int); c[0] = 1; c[j] = 1      # 뿌리: 옆판 사이는 반대쪽 날개와 맞서므로 기울기도 잡힘
    for _ in range(200):
        K = K0+1e-6*np.eye(N); b = f.copy()
        for i in np.nonzero(c)[0]:      # c = +1: 날개가 스파를 위로 밂 (날개 - 스파 = +틈)
            a = 2*ns+2*i; s = 2*(i+o); q = k*dy; K[a, a] += q; K[s, s] += q; K[a, s] -= q; K[s, a] -= q; b[a] += q*c[i]*G_[i]; b[s] -= q*c[i]*G_[i]
        u = np.linalg.solve(K, b); d = u[2*ns::2]-u[2*o:2*o+2*nw:2]; new = np.where(d > G_+1e-9, 1, np.where(d < -G_-1e-9, -1, 0))
        if (new == c).all(): break
        c = np.where(new != c, new, c) if _ < 60 else np.where((np.arange(nw) % 2 == _ % 2) & (new != c), new, c)
    p = k*np.sign(d)*np.maximum(abs(d)-G_, 0); M = np.array([(p*dy*np.maximum(yw-y, 0)).sum() for y in yw]); return yw, p, M, _
if __name__ == '__main__':
    print('P', round(P), 'EI 스파', f'{EIS:.2e}', '날개', [f'{EIw(y):.2e}' for y in (111, 200, 300, 400)]); o = []
    for k in (300., 1000.):
        for g in (.1, .2, .25):
            y, p, M, it = solve(k, g); z = [(a, b, round(float(p[(y >= a) & (y < b)].sum()*2)), round(float(p[(y >= a) & (y < b)][np.argmax(abs(p[(y >= a) & (y < b)]))]), 1)) for a, b in ((111, 121), (121, 151), (151, 161), (161, 200), (200, 250), (250, 299), (299, 321), (321, 345), (345, 355), (355, 382), (382, 412))]; print('k', k, '틈', g, '되풀이', it, '스파 휨 y115', round(M[2]/1e3, 1), '구간 (y, y, N, 최대 N/mm)', z, flush=True); o.append(dict(k=k, gap=g, zones=z, y=y.tolist(), p=p.round(2).tolist()))
    (HERE/'out/spar_beam.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), P=P, rows=o), ensure_ascii=False, indent=1, default=float), encoding='utf8')
