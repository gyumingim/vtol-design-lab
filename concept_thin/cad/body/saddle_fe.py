"""관과 안장이 닿는 눌림 (스프링 바닥 위의 보): seat(). 안장 몸통의 입체 풀이는 검사 담당이 진짜 G-code 벽으로 함 (꽉 찬 덩어리로 본 옛 풀이는 거둠)"""
from body_lib import *; from scipy.linalg import solveh_banded
I_ = lambda D, d: np.pi*(D**4-d**4)/64; EC, EA = 70000., 69000.; Bar = lambda s: EC*I_(20, 18)+EA*I_(17.7, 14)
def seat(D, spans, EI, loads, x0, x1, gap=0., line=False):      # 관을 스프링 바닥 (1500~6000 N/mm/mm) 위의 보로 보고 누르는 힘의 최댓값 MPa. gap 이 있으면 한쪽으로만 닿음
    h = .25; x = np.arange(x0, x1+h/2, h); n = len(x); top = 0.; o = []
    for k0 in (1500., 3000., 6000.):
        k = np.zeros(n)
        for p, q in spans: k[(x >= p-1e-9) & (x <= q+1e-9)] = k0
        Kb = np.zeros((4, 2*n)); f = np.zeros(2*n); e_ = np.array([[12, 6*h, -12, 6*h], [6*h, 4*h*h, -6*h, 2*h*h], [-12, -6*h, 12, -6*h], [6*h, 2*h*h, -6*h, 4*h*h]])/h**3; ei = np.array([EI(v+h/2) for v in x[:-1]]); L_ = 2*np.arange(n-1)      # 띠 행렬 (아래쪽)
        for r in range(4):
            for c in range(r+1): np.add.at(Kb[r-c], L_+c, ei*e_[r, c])
        for p, (Fv, Mv) in loads.items(): i = int(round((p-x0)/h)); f[2*i] += Fv; f[2*i+1] += Mv
        s = (k > 0)*1.; g = np.zeros(n); d = 2*np.arange(n)
        for _ in range(200):
            K = Kb.copy(); K[0, d] += k*h*s+1e-3; b = f.copy(); b[d] += k*h*s*g; w_ = solveh_banded(K, b, lower=True)[::2]
            if not gap: break
            s2 = ((k > 0) & (np.abs(w_) > gap))*1.; g2 = np.sign(w_)*gap
            if (s2 == s).all() and (g2*s2 == g*s).all(): break
            s, g = s2, g2
        else: print('seat: 닿는 자리가 안 정해짐', k0, int((s2 != s).sum()), flush=True)
        top = max(top, float(np.abs(k*s*(w_-g)).max()/D))
        o.append(k*s*(w_-g))
    return (x, o) if line else top
