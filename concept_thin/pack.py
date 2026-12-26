"""속 자리 검사: 부품·플러그·받침·선을 상자와 원통으로 놓고 겉면까지 거리와 서로의 간격을 잼."""
import itertools, numpy as np, geom as G
from scipy.spatial import cKDTree
_c = []
for _y in np.arange(-300, 300.1, 1.5):
    _le, _ch, _tc = G.at(_y); _u = np.linspace(0, 1, 330)**1.3; _a, _b = G.foil(_y, _tc)
    for _q in (_a, _b): _c.append(np.c_[_le+_u*_ch, np.full(330, _y), G.ZW+_ch*np.interp(_u, G.U, _q)])
SKIN = cKDTree(np.vstack(_c))
def boxpts(d, st=6.):
    ax = [np.linspace(-q/2, q/2, max(2, int(q/st)+1)) for q in d]; g = np.array(np.meshgrid(*ax, indexing='ij')).reshape(3, -1).T; return g[(np.isclose(np.abs(g), np.array(d)/2)).any(1)]
def tilted(c, d, deg):      # deg > 0 = 앞이 숙음
    q = boxpts(d); t = np.radians(deg); k, n = np.cos(t), np.sin(t); return np.c_[q[:,0]*k-q[:,2]*n, q[:,1], q[:,0]*n+q[:,2]*k]+np.array(c)
def cyl(a, b, r):
    a, b = np.array(a, float), np.array(b, float); d = b-a; n = d/np.linalg.norm(d); e = np.cross(n, [0,0,1.]); e /= np.linalg.norm(e); f = np.cross(n, e)
    return np.array([a+t*d+r*(np.cos(q)*e+np.sin(q)*f) for t in np.linspace(0, 1, 40) for q in np.linspace(0, 2*np.pi, 16, endpoint=False)])
def clear(pts):      # 겉면까지 가장 가까운 거리 (밖이면 -)
    d = SKIN.query(pts)[0]
    for i, (x, y, z) in enumerate(pts):
        a, b = G.zlim(x, y)
        if not (a <= z <= b): d[i] *= -1
    return float(d.min())
def vclear(pts): return float(min(min(z-G.zlim(x, y)[0], G.zlim(x, y)[1]-z) if not np.isnan(G.zlim(x, y)[0]) else -9 for x, y, z in pts))
def plate_h(x, y=27.): a, b = G.zlim(x, y); return max(a+4, 46), min(b-4, 98)      # 옆판 아래·위 (껍질 2 + 틈 2)
def parts(p):
    """kind: elec 전장 / wire 선 / str 뼈대·받침 / plug 플러그·선 휨 자리. touch = 닿아도 되는 짝, need = 겉면까지 있어야 할 거리"""
    tb, pn, ou, pl = p['tube'], p['pin'], p['outer'], p['plate']; sx, sz = p['spar']; bx = p['bat_x']; Q = []
    A = lambda k, n, kind, c, d, tilt=0, need=5, touch=(): Q.append(dict(k=k, n=n, kind=kind, c=[float(v) for v in c], d=[float(v) for v in d], tilt=tilt, need=need, touch=list(touch)))
    W = lambda k, n, kind, a, b, r_, need=2, touch=(): Q.append(dict(k=k, n=n, kind=kind, a=[float(v) for v in a], b=[float(v) for v in b], r=r_, tilt=0, need=need, touch=list(touch)))
    A('battery', '배터리', 'elec', (bx, 0, 74), p['bat'], 2); A('strap', '배터리 끈 (두께 1.5)', 'str', (bx, 0, 74), (110, 45, 46), 2, 2, ['battery', 'plate', 'tray']); A('tray', '배터리 받침 턱', 'str', (bx, 0, 50), (110, 44, 3), 2, 2, ['battery', 'plate'])
    A('phone', '폰 S24', 'elec', (113.5, 64.5, 72.5), (147, 71, 7.8), 3.5); A('phone_mount', '폰 받침', 'str', (113.5, 64.5, 67.5), (120, 60, 2), 3.5, 2, ['phone'])
    A('pixhawk', 'Pixhawk 6C Mini', 'elec', (87, -63, 75), (58.3, 39, 18.2)); A('pix_plug', 'Pixhawk 플러그·선 휨 (둘레 12 mm)', 'plug', (87, -63, 75), (82.3, 63, 12), 0, 3, ['pixhawk'])
    A('power', '전원 모듈', 'elec', (146, -54.5, 80), (25, 45, 12), touch=['w_bat']); A('esc', '앞 ESC', 'elec', (177.5, -70, 81), (28, 68, 12)); A('pdb', '배터리 선 나눔판', 'elec', (175, 0, 61.5), (32, 36, 8), touch=['w_L', 'w_R', 'bat_plug'])
    A('bat_plug', '배터리 플러그·선 휨 자리', 'plug', (174, 0, 82), (36, 44, 28), 0, 3, ['battery', 'plate', 'w_bat', 'strap'])
    A('receiver', '수신기', 'elec', (246, 48, 76), (45, 25, 12)); A('bec', 'BEC', 'elec', (244, 77, 75), (40, 20, 10)); A('gps', 'GPS', 'elec', (247, -58, 75), (50, 50, 15))
    for s, n in ((-1, '왼쪽'), (1, '오른쪽')):
        A(f'conn{s}', f'뿌리 플러그 {n}', 'plug', (174, s*117, 64), (26, 24, 11), 0, 2, [f'wire{s}']); A(f'bush{s}', f'스파 부싱 {n}', 'str', (sx, s*103, sz), (26, 14, 26), 0, 2, ['spar'])
        A(f'clamp{s}', f'날개 클램프 {n}', 'str', (pn['x'], s*92, pn['z']), (24, 24, 18), 0, 0, [f'pin{s}']); A(f'rib{s}', f'뿌리 카본 리브 (위아래는 껍질 모양대로) {n}', 'str', (250, s*106, 71), (110, 2, 14), 0, 0, [f'pin{s}', f'clamp{s}', f'bush{s}', 'spar']); A(f'servo{s}', f'에일러론 서보 {n}', 'elec', (297, s*620, 72), (23.5, 17, 8), 0, 3)
        W(f'outer{s}', f"바깥 스파 Ø{ou['D']:.0f} {n}", 'str', (ou['a'][0], s*ou['a'][1], ou['a'][2]), (ou['b'][0], s*ou['b'][1], ou['b'][2]), ou['D']/2); W(f'pin{s}', f'뿌리 뒤 핀 {n}', 'str', (pn['x'], s*pn['y0'], pn['z']), (pn['x'], s*pn['y1'], pn['z']), pn['D']/2, 1, ['plate'])
        W(f'wire{s}', f'전원선 {n} Ø8', 'wire', (172, s*18, 60), (172, s*104, 63), 4, 3, ['pdb', 'plate']); A('plate', f'카본 옆판 {n}', 'str', (148, s*pl['y'], 72), (372, 2, 44), 0, 0, ['battery'])
    A('sad1', '꼬리관 받침 앞', 'str', (237, 0, 76), (38, 52, 32), 0, 0, ['tail', 'plate']); A('sad2', '꼬리관 받침 뒤', 'str', (307, 0, 72), (46, 52, 13), 0, 0, ['tail', 'plate', 'pin1', 'pin-1']); A('nosem', '코 모터 받침', 'str', (-25, 0, 70), (30, 40, 36), 0, 1.5, ['plate'])
    W('spar', '안쪽 스파 Ø20', 'str', (sx,-405,sz), (sx,405,sz), 10, 2, ['plate'])
    tz = lambda x: tb['z0']+(p['tail']['z']-tb['z0'])*(x-tb['x0'])/(tb['x1']-tb['x0']); W('tail', f"꼬리관 Ø{tb['D']:.0f} (껍질 속, x 222~275)", 'str', (tb['x0'], 0, tb['z0']), (275, 0, tz(275)), tb['D']/2, 2, ['plate'])
    W('w_bat', '배터리 → 전원 모듈 선 Ø8', 'wire', (157, -20, 84), (157, -31, 84), 4, 3, ['plate', 'battery']); return Q
def seg(q):      # 기운 것은 잘게 나눠 상자로
    o = []
    if 'a' in q:
        a, b = np.array(q['a']), np.array(q['b']); ax = int(np.argmax(np.abs(b-a))); e = np.full(3, q['r'], float); e[ax] = 0; T = np.linspace(0, 1, 13)
        for u, v in zip(T, T[1:]): A, B = a+u*(b-a), a+v*(b-a); o.append((np.minimum(A, B)-e, np.maximum(A, B)+e))
        return o
    c, d = np.array(q['c']), np.array(q['d']); n = 12 if q['tilt'] else 1
    for u in (np.arange(n)+.5)/n-.5: w = d.copy(); w[0] /= n; k = c+[u*d[0], 0, u*d[0]*np.sin(np.radians(q['tilt']))]; o.append((k-w/2, k+w/2))
    return o
def gap(a, b):
    best = 1e9
    for l1, h1 in seg(a):
        for l2, h2 in seg(b): s = np.maximum(l1-h2, l2-h1); best = min(best, float(np.linalg.norm(np.maximum(s, 0))) if (s > 0).any() else float(s.max()))
    return best
def packing(p):
    Q = parts(p); bad = []; near = []
    for q in Q:
        if q['k'] == 'plate': q.update(clear=2.0, ok=True); continue
        P = cyl(q['a'], q['b'], q['r']) if 'a' in q else tilted(q['c'], q['d'], q['tilt']); v = vclear(P) if np.abs(P[:,1]).max() > 290 or 'a' in q else clear(P); q.update(clear=round(v, 1), ok=bool(v >= q['need']-.05))
    for a, b in itertools.combinations(Q, 2):
        if a['k'] == b['k'] or b['k'] in a['touch'] or a['k'] in b['touch']: continue
        e = 'elec' in (a['kind'], b['kind']); n = 5 if e and 'str' not in (a['kind'], b['kind']) else 1 if e else .5; g = gap(a, b)
        if g < n-.05: bad.append([a['n'], b['n'], round(g, 1), n])
        elif e and g < 8: near.append([a['n'], b['n'], round(g, 1)])
    ok = [x for x in range(60, 101, 2) if max(clear(tilted((x, 0, z), p['bat'], 2)) for z in np.arange(72, 78, 1.)) >= 5]
    return Q, dict(bad=bad, near=near, cowl_d=p['motor_d']+7, battery_x=[ok[0], ok[-1]])
