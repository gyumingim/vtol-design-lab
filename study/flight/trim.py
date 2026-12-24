"""정적 균형으로 본 호버 한계 (제어기 없이): 바람 속 기울기·모터 4개 추력을 풀고, 남은 요 여유를 셈. python trim.py [기수 0 기준 방향별 한계] 는 tests.py 가 부름."""
from sim import *; from scipy.optimize import least_squares
def rate(P, x, wind, V=23., sf=None):
    y = y0(pos=(0, 0, -20), eul=(x[0], x[1], 0)); y[13:17] = np.maximum(x[2:6], 1.); Z = np.zeros; 
    if sf is not None: y[18:21] = sf
    return deriv(P, y, Z(4), 0., Z(3) if sf is None else np.array(sf, float), wind, V, np.zeros(5), Z(6), Z(4), Z(4))
def solve(P, wind, x0=None, sf=None):
    x0 = np.array([0, 0, 410, 420, 405, 425.]) if x0 is None else x0
    def f(x): d = rate(P, x, wind, sf=sf); a = d[3:6]; jd = np.zeros(3); [jd.__iadd__(-P.mdir[i]*P.Jr*d[13+i]*P.mt[i]) for i in range(4)]; m = P.I@d[10:13]-jd; return np.concatenate([a, m*3])      # 회전 가속 반토크 뺌 (정상 상태)
    s = least_squares(f, x0, x_scale=np.array([5, 5, 100, 100, 100, 100.]), xtol=1e-12, ftol=1e-12); return s.x, float(np.abs(s.fun).max())
def B4(P): return np.array([np.concatenate([[-P.mt[i][2]], np.cross(P.mp[i], P.mt[i])-P.mdir[i]*P.kQ/P.kT*P.mt[i]]) for i in range(4)]).T
def margin(P, x, V=23., d=.8, dy=None):
    """요 여유 N m (코 오른쪽, 왼쪽): 추력·구름·피치를 그대로 두고 더 낼 수 있는 요 모멘트."""
    T = P.kT*x[2:6]**2; Tm = tmax(P, V, d); Ty = Tm if dy is None else tmax(P, V, dy); v = np.linalg.inv(B4(P))[:, 3]; out = []
    for s in (1, -1): r = [(Ty-t)/(s*q) if s*q > 0 else (t-.02*Tm)/(-s*q) for t, q in zip(T, v)]; out.append(float(min(r)))
    return out, float(T.max()/Tm)
def limit(P, ang, V=23., d=.8, dv=.25, vmax=20., dy=None, sf=None):
    """dy = 요에만 허용하는 상한 (예 .9), sf = 조종면 고정 각.
    방향 ang (도, 바람이 불어 가는 쪽, 기수 0) 에서 정적으로 버티는 가장 센 바람 m/s 와 무엇이 먼저 바닥나는지."""
    x = None; u = np.array([np.cos(np.radians(ang)), np.sin(np.radians(ang)), 0]); last = 0.; k = 0.
    while k <= vmax:
        x, e = solve(P, u*k, x, sf); m, h = margin(P, x, V, d, dy)
        if e > 1e-3: return last, '해 없음'
        if h > (1 if dy is None else tmax(P, V, dy)/tmax(P, V, d)) or min(m) < 0: return last, '모터'
        if np.hypot(x[0], x[1]) > 30: return last, '기울기'
        last = k; k += dv
    return last, '한계 넘음'
