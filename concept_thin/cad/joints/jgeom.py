"""겉모양: geom.py 와 같은 식. 허브만 날개까지 거리를 단면에서 바로 재서 (점구름 대신) 물결을 없앰."""
import sys, json, pathlib, numpy as np; CT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(CT))
import geom as G
from scipy.interpolate import RectBivariateSpline, CubicSpline
from scipy.spatial import cKDTree
_D = {}
def segd(q, P, T):      # 꺾은선까지 거리 (점까지가 아니라 선분까지: 점 사이 물결이 안 생김)
    i = T.query(q)[1]; o = np.full(len(q), 1e9)
    for a, b in ((np.maximum(i-1, 0), i), (i, np.minimum(i+1, len(P)-1))): A, D = P[a], P[b]-P[a]; t = np.clip(((q-A)*D).sum(1)/np.maximum((D*D).sum(1), 1e-18), 0, 1); o = np.minimum(o, np.linalg.norm(A+t[:, None]*D-q, axis=1))
    return o
def _table():      # y >= 310 은 모두 같은 날개꼴 (SD7062) 의 크기만 다름 -> 시위로 나눈 부호 거리 표 하나
    if _D: return _D['f']
    a, b = G.foil(391., .14); t = np.linspace(0, np.pi, 49); tt = np.linspace(0, np.pi, 6001); uu = (1-np.cos(tt))/2; za, zb = np.interp(tt, t, a), np.interp(tt, t, b); P = np.vstack([np.c_[uu, za], np.c_[uu, zb]]); T = cKDTree(P)
    X = np.linspace(-.45, 1.2, 1651); Z = np.linspace(-.35, .3, 651); q = np.stack(np.meshgrid(X, Z, indexing='ij'), -1).reshape(-1, 2); d = segd(q, P, T); ins = (q[:, 0] > 0) & (q[:, 0] < 1) & (q[:, 1] < np.interp(q[:, 0], uu, za)) & (q[:, 1] > np.interp(q[:, 0], uu, zb)); _D['f'] = RectBivariateSpline(X, Z, np.where(ins, -d, d).reshape(len(X), len(Z)), kx=3, ky=3); return _D['f']
_y = np.arange(300., 440., 1.); _L = np.array([G.at(y)[:2] for y in _y]); _le, _c = CubicSpline(_y, _L[:, 0]), CubicSpline(_y, _L[:, 1])
def f_wing(p):      # y 310~440
    x, y, z = np.asarray(p, float).T; f = _table(); le, c = _le(y), _c(y); t = np.radians(2*np.maximum(0, (y-408.75)/591.25)); s = (y-301)/603; ax, az = 230+52*s, 74-1.7*s; X, Z = x-ax, z-az; X, Z = X*np.cos(t)+Z*np.sin(t), -X*np.sin(t)+Z*np.cos(t); return c*f.ev(np.clip((X+ax-le)/c, -.45, 1.2), np.clip((Z+az-G.ZW)/c, -.35, .3))
def f_hub(p, by=391.):      # geom.f_hub 와 글자까지 같은 식, 날개 거리만 바뀜
    k = G.f_wing; G.f_wing = lambda q, rng=None: f_wing(q)
    try: return G.f_hub(np.asarray(p, float), by)
    finally: G.f_wing = k
HX = (120., 344.)      # 허브 소매 앞뒤 끝 (ESC 가 밖으로 나가 geom.HUB_X 94~356 보다 짧음)
def f_hub2(p, by=391.):      # ESC 배가 없는 허브: 붐관 소매 + 날개로 잇는 등뼈 (n) + 날개. 안쪽 볼은 선이 내려가는 x 185 둘레만. 나머지 식은 geom.f_hub 와 같음
    x, y, z = np.asarray(p, float).T; w = f_wing(p); (a0, a1) = HX; st = lambda u: (lambda q: q*q*(3-2*q))(np.clip(u, 0, 1)); rs = 15.2+1.4*st(np.minimum((x-a0)/45, (a1-x)/60)); g = st(np.minimum((x-148)/30, (226-x)/30)); d = y-by; d = np.where(d < 0, d/(1+.62*g), d)
    s = G.smax(np.hypot(d, z-48)-rs, np.maximum(a0-x, x-a1), 1.2); n = np.maximum(np.maximum(np.abs(d)-(rs-1.6), np.abs(z-49)-19), np.maximum(np.maximum(158-x, x-312), 0)*.45); c = G.smax(G.smin(s, n, 10.), np.maximum(a0-x, x-a1), 1.)
    m = np.minimum(w, c); t = np.clip((411-y)/8, 0, 1)*np.clip((y-G.HUB_Y[0])/8, 0, 1); return m+(G.smin(w, c, 16.)-m)*t*t*(3-2*t)
def f_pod(p, T, cap=False):      # geom.f_pod 와 같은 식. V 판 단면 거리 표를 곱게, w 48 자르기는 나중에 (모서리를 날카롭게)
    if 'pod' not in _D:
        tt = np.linspace(0, np.pi, 6001); u = (1-np.cos(tt))/2; t = .5*(.2969*np.sqrt(u)-.126*u-.3516*u*u+.2843*u**3-.1036*u**4); P = np.vstack([np.c_[u, -t][:0:-1][-40:], np.c_[u, t]]); X = np.linspace(-.3, 1.3, 1601); V = np.linspace(0, .5, 501); q = np.stack(np.meshgrid(X, V, indexing='ij'), -1).reshape(-1, 2); d = segd(q, P, cKDTree(P)); ins = (q[:, 0] > 0) & (q[:, 0] < 1) & (q[:, 1] < np.interp(q[:, 0], u, t)); S = RectBivariateSpline(X, V, np.where(ins, -d, d).reshape(len(X), len(V)), kx=1, ky=1); _D['pod'] = lambda q: S.ev(np.clip(q[:, 0], -.3, 1.3), np.clip(q[:, 1], 0, .5))
    old = G._F2.get('f'); G._F2['f'] = _D['pod']; p = np.asarray(p, float)
    old_p = G._P, G.POD_X; Q = json.load(open(pathlib.Path(__file__).with_name('params.json'), encoding='utf8'))['pod']['profile']; G._P, G.POD_X = G._tab([tuple(q) for q in Q]), (Q[0][0], Q[-1][0])      # 겉: geom.POD 보다 짧고 가늘게 (꼬리 무게)
    try: f = G.f_pod(p, T)
    finally: G._P, G.POD_X = old_p; G._F2.pop('f'); old is not None and G._F2.update(f=old)
    if cap: return f
    g = np.radians(T['G']); rr = np.abs(p[:, 1])*np.cos(g)+(p[:, 2]-T['z'])*np.sin(g); m = f <= rr-48+1e-9      # 자른 면이 정한 자리는 속 거리로 바꿈
    if m.any(): q = p[m].copy(); b = (rr[m]-47.99); b = np.maximum(b, 0); q[:, 1] -= np.sign(q[:, 1])*b*np.cos(g); q[:, 2] -= b*np.sin(g); G._F2['f'] = _D['pod']; r = G.f_vpanel(q, T, 0, 1); G._F2.pop('f'); f[m] = r
    return f
