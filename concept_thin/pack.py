"""속 자리 검사: 부품·플러그·받침·선을 상자와 원통으로 놓고 겉면까지 거리와 서로의 간격을 잼."""
import functools, itertools, numpy as np, geom as G
from scipy.spatial import cKDTree
_c = []
for _y in np.arange(-300, 300.1, 1.5):
    _le, _ch, _tc = G.at(_y); _u = np.linspace(0, 1, 330)**1.3; _a, _b = G.foil(_y, _tc)
    for _q in (_a, _b): _c.append(np.c_[_le+_u*_ch, np.full(330, _y), G.ZW+_ch*np.interp(_u, G.U, _q)])
SKIN = cKDTree(np.vstack(_c))
@functools.lru_cache(None)
def _row(y): le, c, tc = G.at(y); a, b = G.foil(y, tc); return le, c, a, b
def zl(x, y):      # G.zlim 과 같되 y 를 0.5 mm 로 끊어 빠르게
    le, c, a, b = _row(round(abs(y)*2)/2); u = (x-le)/c
    return (np.nan, np.nan) if u < 0 or u > 1 else (G.ZW+c*np.interp(u, G.U, b), G.ZW+c*np.interp(u, G.U, a))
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
        a, b = zl(x, y)
        if not (a <= z <= b): d[i] *= -1
    return float(d.min())
def vclear(pts): return float(min(min(z-zl(x, y)[0], zl(x, y)[1]-z) if not np.isnan(zl(x, y)[0]) else -9 for x, y, z in pts))
def plate_h(x, y=31.5): a, b = zl(x, y); return max(a+4, 46), min(b-4, 98)      # 옆판 아래·위 (껍질 2 + 틈 2)
WIN = [(152, 192, 51, 67)]      # 옆판 창 (x0, x1, z0, z1): 전원선. 가볍게 하던 앞 창 (x 20~120) 은 12-31 에 없앰: 볼트가 당길 때 창 모서리 172 MPa, 없으면 67 (body 계산)
NOTCH = (150, 192)      # 옆판 윗변 홈 (깊이 5, 모서리 R5): 배터리 선과 신호선이 넘어감
OG, IG, CG_ = .30, .30, .20      # 풀 두께: 바깥 덧판, 안쪽 덧판, C45 볼. 옆판 y 30.5~32.5 는 그대로
YI = (round(30.5-IG-2, 2), round(30.5-IG, 2)); YO = (round(32.5+OG, 2), round(35+OG, 2)); YC = round(YI[0]-CG_, 2); YB = round(YO[1]+.2, 2); YD = (round(YO[1]+.1, 2), round(YO[1]+1.1, 2))      # 안쪽 덧판, 바깥 덧판, C45 볼, B8R 풀 면, 원판과 띠
STACK = [dict(k='C45 볼', y=[-YC, YC], glue=CG_, hold='낚싯줄 0.20'), dict(k='안쪽 덧판 2.0', y=YI, glue=IG, hold='낚싯줄 0.30'), dict(k='옆판 2.0', y=(30.5, 32.5), glue=0, hold='기준'), dict(k='앞 바깥 덧판 2.5 (x 135~232)', y=YO, glue=OG, hold='낚싯줄 0.30. 뒤 끝 x 222~232 를 0.3 까지 비스듬히. 임시: 시편을 지나야 확정'), dict(k='뒤 바깥 핀 덧판 2.5 (x 276~342)', y=YO, glue=OG, hold='낚싯줄 0.30. x 276~298 의 앞 끝과 위아래 가장자리만 폭 10 을 0.3 까지 비스듬히, x 298~308 에서 차츰 없애고 그 뒤는 갈지 않음. 임시'), dict(k='뒤 핀 끝 원판 Ø14 × 1', y=YD, glue=.1, hold='얇게 바름.'), dict(k='앞 핀 멈춤 띠 1', y=YD, glue=.1, hold='나사 두 개가 누름'), dict(k='날개 리브 덧판 2.0', y=(111.8, 113.8), glue=.2, hold='낚싯줄 0.20. 리브 안쪽 면 y 114')]      # 붙이는 면마다 진짜 풀 두께 (12-30). 전에는 덧판, 원판, 띠의 풀을 0 으로 그렸다
LIFT = [(93., 119., .5), (243., 269., .3)]      # 옆판 아랫변을 올리는 자리 (x0, x1, 높이): 안장 볼트를 받는 알루미늄 L 발 (12-31 개념 C)
DBL = [(135, 200, 67, 97), (200, 232, 58, 95), (184, 200, 57, 67)]      # 옆판 안쪽 덧판 2 mm (x0, x1, z0, z1)
def keel(p):      # 카본 옆판 한 장의 바깥선과 구멍 (x, z). 좌우 같음. 그림과 CAD 가 같이 씀
    pl = p['plate']; y = pl['y']; xs = np.unique(np.r_[np.arange(pl['x0'], pl['x1'], 4.), pl['x1']]); lo = [q for q in ([float(x), round(float(plate_h(x, y)[0]), 2)] for x in xs) if not 271.5 <= q[0] <= 302.5]; i_ = next(i for i, q in enumerate(lo) if q[0] > 300); lo[i_:i_] = [[271.5, 62.5], [273.5, 60.5], [298.5, 60.5], [302.5, 64.6]]; hi = [[float(x), round(float(plate_h(x, y)[1]), 2)] for x in xs]; a, b = NOTCH; z = [q for q in hi if a <= q[0] <= b]; top = [q for q in hi if q[0] < a]+[[a, float(np.interp(a, xs, [q[1] for q in hi]))]]; d = 5.
    top += [[a+d*np.sin(t), top[-1][1]-d*(1-np.cos(t))] for t in np.linspace(.4, np.pi/2, 4)]+[[b-d*np.sin(t), float(np.interp(b, xs, [q[1] for q in hi]))-d*(1-np.cos(t))] for t in np.linspace(np.pi/2, .4, 4)]+[[b, float(np.interp(b, xs, [q[1] for q in hi]))]]+[q for q in hi if q[0] > b]
    N = [(x, z) for x in (-32., -10.) for z in (57., 77.)]; S1 = [(229., 66.), (229., 86.), (256., 75.5)]      # x 253 의 둘 (z 66, 86) 은 C45 핀 하중에서 구멍 둘레가 1.42 라 가운데 높이 하나로 바꿈 (12-28)
    S2 = [(300., 73.), (320., 71.6)]; hb = p['hoop']['bar_x']; LF = [(246., 66.1), (328.5, 71.9)]; LB = [(hb[0]-36, 54.), (hb[0]+36, 56.3)]+[(hb[0], 54.)]; LR = [(hb[1]-36, 69.)]      # 뒤 받침은 자리마다 하나씩 (끝에서 6 mm = M3 의 2배), x 272 는 뒷다리 앞 볼트 기둥
    H = [dict(k='앞 스파', x=p['spar'][0], z=p['spar'][1], d=20.4), dict(k='뿌리 핀', x=p['pin']['x'], z=p['pin']['z'], d=14.4)]+[dict(k=k, x=x, z=z, d=3.4) for k, L in (('코 받침 M3', N), ('꼬리관 앞 받침 M3', S1), ('꼬리관 뒤 받침 M3', S2), ('L 발 앞 M3', LB), ('C45 앞 받침 겸 M3', LR), ('L 발 뒤 M3', LF)) for x, z in L]
    H += [dict(k='C45 앞 핀 (예정, 확정 전)', x=236., z=76.48, d=8.2), dict(k='C45 뒤 핀 (예정, 확정 전)', x=310., z=73.73, d=8.2)]      # joints 12-30
    from shapely.geometry import Polygon, box      # 아랫변 턱 (x 271.5) 의 뾰족한 오목 모서리에서 0.6 으로 갈라짐: 45도 비탈을 길게, 오목한 곳 R100, 배 껍질 (B2) 까지 0.4 넘게 남음 (cad/plate_edge.py)
    O_ = Polygon([{(273.5, 60.5): (281., 60.5), (298.5, 60.5): (291., 60.5)}.get((q[0], q[1]), q) for q in top+lo[::-1]]); O_ = O_.union(O_.buffer(100, quad_segs=192).buffer(-100, quad_segs=192).intersection(box(255, 50, 330, 72))).simplify(.01)
    for x0, x1, d_ in LIFT:      # L 발이 들어갈 자리 (12-31): 아랫변을 d_ 만큼 올리고 양 끝은 6 mm 에 걸쳐 완만하게
        xx = np.unique(np.r_[np.linspace(x0-6, x0, 13), np.linspace(x0, x1, 27), np.linspace(x1, x1+6, 13)]); lo_x = sorted([(q[0], q[1]) for q in O_.exterior.coords[:-1] if q[1] < 70 and q[0] < 333.9]); zz = np.interp(xx, *zip(*lo_x)); r_ = np.clip(np.minimum(xx-x0+6, x1+6-xx)/6, 0, 1); O_ = O_.difference(Polygon([(xx[0], 30.)]+[(a, z+d_*.5*(1-np.cos(np.pi*r))) for a, z, r in zip(xx, zz, r_)]+[(xx[-1], 30.)]))
    O_ = max(O_.geoms, key=lambda g: g.area) if O_.geom_type != 'Polygon' else O_; top, lo = [list(q) for q in O_.exterior.coords[:-1]], []
    from shapely.geometry import LineString; from shapely.ops import unary_union; LOW = LineString(sorted([(q[0], q[1]) for q in O_.exterior.coords[:-1] if q[1] < 68 and 100 < q[0] <= 334])).buffer(.3, quad_segs=32); rl = lambda P: [[round(float(a), 2), round(float(b), 2)] for a, b in P.exterior.coords[:-1]]
    INN = unary_union([box(a, c, b, d) for a, b, c, d in DBL+[(232, 334, 58, 95)]]).intersection(O_).difference(LOW)      # 안쪽 덧판 아랫변은 옆판보다 0.3 안: 배 껍질 (B2) 까지 0.57 (body 12-30)
    from shapely.geometry import Polygon as PG; lo_ = LineString(sorted([(q[0], q[1]) for q in O_.exterior.coords[:-1] if q[1] < 68 and 255 < q[0] < 296])); A_ = box(276, 55, 300, 84).intersection(O_).difference(lo_.buffer(1., quad_segs=32)); B_ = PG([(296, 63.3), (300, 63.5), (308, 63.9), (314, 65.1), (328, 66.2), (334, 66.6), (342, 67.1), (342, 84), (296, 84)]).intersection(O_.union(box(300, 60, 342, 76.3))); S_ = A_.union(B_); OUTD = S_.buffer(-5, quad_segs=16).buffer(5, quad_segs=16).intersection(box(0, 0, 290, 200)).union(S_.intersection(box(289.99, 0, 400, 200)))      # 바깥 핀 덧판: 앞 아랫변 1 mm 안으로, 앞 모서리 R5 (x 276 의 뾰족한 응력), 뒤 아랫변 비스듬히 (B2 까지 0.32, body 12-30)
    return dict(y=y, t=pl['t'], outline=[[round(float(a), 2), round(float(b), 2)] for a, b in top+lo[::-1]], holes=H, windows=[dict(x=w[:2], z=w[2:], r=5.) for w in WIN], doubler=[dict(x=w[:2], z=w[2:]) for w in DBL], doubler_t=p['keel']['dbl'], doubler_split='안쪽 2.0 + 바깥쪽 2.5', stack=STACK, tail_doubler=dict(x=[232, 334], z=[58, 95], t=2., where='안쪽', edge_in=.3, countersink=dict(holes=[[q[0], q[1]] for q in LF], side='C45 쪽 (안쪽 면)', screw='납작머리 M3', why='머리가 나중에 C45 볼에 덮임'), outline=rl(INN), outline_note='앞 (x 135~232) 까지 한 장의 겉선. 아랫변은 옆판 아랫변보다 0.3 안쪽: 배 껍질까지 0.57 (body 가 잼). 창과 구멍은 뺀 것 아님, 안쪽 모서리 R2 는 body 가', state='두께 2.0 (12-30 계산). C45 를 얼릴 때 같이 확정', one_piece='앞 안쪽 덧판 (x 135~232) 과 이음 없이 한 장: C45 앞 핀 구멍이 x 231.9 까지 옴', why='뿌리 핀 구멍과 뒤 받침 나사 둘레, 그리고 C45 비틀림 때 앞 핀과 뿌리 핀 사이 판의 휨. 판 바깥선에서 자름. C45 옆면은 이만큼 안으로 (y ±%g)' % YC), outer_notch=dict(x=236., z=76.48, d=8.6, why='앞 바깥 덧판 2.5 (x 135~232, 겉면 y %g) 의 뒤 끝을 C45 앞 핀 둘레만 파냄' % YO[1]), pin_stop=dict(x=[224, 233.9], z=[60, 92], y=YD, holes=[[229, 66, 3.4], [229, 86, 3.4]], where='앞 바깥 덧판 위', why='C45 앞 핀이 빠지지 않게 나사 머리 밑에 까는 카본 띠 1 mm (joints 12-30). 이 두 나사는 M3×16'), pin_doubler=dict(x=[276, 342], z=[60.5, 84], t=2.5, outline=rl(OUTD), outline_note='이 겉선을 그대로 쓴다 (12-30). 앞 아랫변은 옆판보다 1 mm 안, 앞 모서리 R5, 뒤 아랫변은 x 314 부터 옆판 아랫변 줄을 따라 (328, 66.2), (342, 67.1). 그 밑이 뒤 L 발 자리 (12-31)', tail=dict(x=[300, 342], z=[63.5, 76.3]), where='바깥쪽', why='뿌리 핀 구멍 둘레 (구멍은 덧판까지 붙인 뒤 Ø14.4 로 한 번에) 와 뒤 L 발의 M3 (328.5, 71.9) 자리. 판 끝 x 334 뒤로 8 나온다. x 337 구멍은 없앰 (12-31)'))
def parts(p):
    """kind: elec 전장 / str 뼈대·받침 / plug 플러그·선 휨 자리. touch = 닿아도 되는 짝, need = 겉면까지 있어야 할 거리. 크기는 parts/parts.json"""
    tb, pn, ou, pl = p['tube'], p['pin'], p['outer'], p['plate']; sx, sz = p['spar']; bx = p['bat_x']; bd = p['bat']; Q = []; zb = p.get('bat_z', 74); tt = 2.5; py = pl['y']; iw = 2*(py-pl['t']/2)
    A = lambda k, n, kind, c, d, tilt=0, need=5, touch=(): Q.append(dict(k=k, n=n, kind=kind, c=[float(v) for v in c], d=[float(v) for v in d], tilt=tilt, need=need, touch=list(touch)))
    W = lambda k, n, kind, a, b, r_, need=2, touch=(): Q.append(dict(k=k, n=n, kind=kind, a=[float(v) for v in a], b=[float(v) for v in b], r=r_, tilt=0, need=need, touch=list(touch)))
    A('battery', '배터리', 'elec', (bx, 0, zb), bd, tt); A('strap', '배터리 끈', 'str', (bx, 0, zb), (100, bd[1]+3, bd[2]+3), tt, 2, ['battery', 'plate', 'tray']); A('tray', '배터리 받침', 'str', (bx, 0, zb-bd[2]/2-2.5), (100, iw, 2), tt, 2, ['battery', 'plate'])
    A('pdb', '나눔판 PDB-HEX', 'elec', (174, 0, 60.3), (40, 49, 6), touch=['cap']); A('pdb_plug', '나눔판 납땜·선 자리', 'plug', (174, 0, 65.3), (44, 59, 14), 0, 3, ['pdb', 'plate', 'cap']); A('cap', '콘덴서', 'elec', (170, 0, 84), (16, 28, 16))
    A('pixhawk', '비행 컨트롤러', 'elec', (142.8, 58, 78), (54.3, 39, 17.5)); A('pix_pwm', '모터·서보 플러그 자리 (25 mm)', 'plug', (182.5, 58, 78), (25, 39, 17.5), 0, 3, ['pixhawk']); A('pix_io', 'SD·USB 여유 (15 mm)', 'plug', (108.2, 58, 78), (15, 39, 17.5), 0, 3, ['pixhawk']); A('pix_side', '옆 플러그 자리 (12 mm)', 'plug', (142.8, 83.5, 78), (54.3, 12, 17.5), 0, 3, ['pixhawk', 'pix_pwm', 'pix_io'])
    A('esc', '앞 모터 ESC', 'elec', (50, -54, 72), (73, 30, 12)); A('esc_f', '앞 ESC 앞 선 자리', 'plug', (3.5, -50, 70), (20, 24, 10), 0, 3, ['esc']); A('esc_r', '앞 ESC 뒤 선 자리', 'plug', (96.5, -54, 72), (20, 30, 12), 0, 3, ['esc'])
    A('xt90', '전원 켜는 플러그 AS150U', 'elec', (163, -62, 85.5), (24, 50, 14)); A('xt90_p', 'AS150U 선 휨 자리', 'plug', (163, -96, 80), (22, 15, 24), 0, 3, ['xt90'])
    A('receiver', '수신기', 'elec', (66, 58, 74), (22, 13, 4)); A('rx_plug', '수신기 선 자리', 'plug', (82, 58, 74), (10, 13, 6), 0, 3, ['receiver']); A('buzzer', '부저', 'elec', (20, 48, 72), (12, 12, 9))
    W('ant1', '안테나 1 (앞뒤 방향)', 'str', (50, 100, 71), (115, 100, 71), 1.5); W('ant2', '안테나 2 (좌우 방향)', 'str', (40, 36, 71), (40, 101, 68), 1.5, 2)
    A('bec', '서보 전원 BEC 8 V', 'elec', (246, -56.5, 75), (35, 24, 5.5), touch=['bec2']); A('bec2', '예비 BEC 7.4 V', 'elec', (246, -56.5, 68.5), (35, 24, 5.5)); A('bec_p', 'BEC 선 자리 (둘레 10 mm)', 'plug', (242, -57, 74), (47, 41, 7), 0, 3, ['bec', 'bec2']); A('diode', 'BEC 합침 다이오드', 'elec', (238, -88.5, 80), (16, 11, 6)); A('airspeed', '속도 센서', 'elec', (246, 57, 75), (20, 20, 10)); A('as_p', '속도 센서 튜브·선 자리', 'plug', (246, 61, 75), (20, 52, 8), 0, 3, ['airspeed'])
    gz = tb['z0']+(p['tail']['z']-tb['z0'])*(p['gps_x']-tb['x0'])/(tb['x1']-tb['x0'])+tb['D']/2; A('gps', 'GPS·나침반', 'elec', (p['gps_x'], 0, gz+2+4.1), (22, 22, 8.2), 0, None)
    for s, n in ((-1, '왼쪽'), (1, '오른쪽')):
        A(f'xt60{s}', f'날개 전원 플러그 XT60 {n}', 'plug', (178, s*132, 68), (17, 40, 10), 0, 3, []); A(f'mpx{s}', f'날개 신호 플러그 6핀 {n}', 'plug', (150, s*132, 68), (22, 34, 11), 0, 3, []);
        A(f'clamp{s}', f'뒤 블록 B8R 의 핀 밑 자리 {n}', 'str', (pn['x'], s*41, 63.2), (22, 17, 8.8), 0, None, ['pin', 'plate', f'hbr{s}', f'hbq{s}']); A(f'rib{s}', f'뿌리 카본 리브 (위아래는 껍질 모양대로) {n}', 'str', (250, s*106, 71), (110, 2, 14), 0, 0, ['pin', 'spar']); A(f'servo{s}', f'에일러론 서보 {n}', 'elec', (297, s*620, 72), (23.5, 16.8, 8), 0, 3)
        W(f'outer{s}', f"바깥 스파 Ø{ou['D']:.0f} {n}", 'str', (ou['a'][0], s*ou['a'][1], ou['a'][2]), (ou['b'][0], s*ou['b'][1], ou['b'][2]), ou['D']/2)
        A('plate', f'카본 옆판 {n}', 'str', (148, s*py, 72), (372, 2, 44), 0, 0, ['battery'])
    # clamp = 진짜 B8R 의 핀 밑 부분 (그물에서 x 275~297 은 z 58.8~67.6). 예전 상자는 핀을 물던 옛 받침이라 핀 위까지 차 있었음. 껍질까지 거리는 진짜 그물로 body 가 봄
    W('pin', '뿌리 뒤 핀 (한 토막)', 'str', (pn['x'], pn['y0'], pn['z']), (pn['x'], pn['y1'], pn['z']), pn['D']/2, 1, ['plate', 'sad2', 'tail']); A('sad1', '꼬리관 받침 블록 앞쪽', 'str', (247, 0, 76), (50, iw-4, 32), 0, None, ['tail', 'plate', 'sad2', 'spar']); A('sad2', '꼬리관 받침 블록 뒤쪽', 'str', (303, 0, 77.7), (62, iw-4, 26.4), 0, None, ['tail', 'plate', 'pin', 'sad1']); A('nosem', '코 모터 받침', 'str', (-28.5, 0, 68), (45, iw, 36), 0, None, ['plate'])
    # 아래 다리 블록 상자는 12-31 에 없앤 PLA 블록 자리 그대로 (전선이 비켜 가게 둠). 진짜 L 발의 겹침은 cad/body/fit_set.py 가 그물로 본다
    hb, hz = p['hoop']['bar_x'], p['hoop']['bar_z']
    for s, n in ((-1, '왼쪽'), (1, '오른쪽')):
        A(f'hbf{s}', f'앞다리 블록 {n}', 'str', (hb[0], s*41, 55), (90, 17, 12), 0, .5, ['plate']); A(f'hbr{s}', f'뒷다리 블록 {n}', 'str', (hb[1]+15, s*41, 69.5), (54, 17, 9), 0, .5, ['plate', 'pin', f'hbq{s}']); A(f'hbq{s}', f'뒷다리 앞 볼트 기둥 {n}', 'str', (hb[1]-36, s*41, 67), (12, 17, 14), 0, .5, ['plate', f'hbr{s}', 'pin'])
    W('barf', 'ㄷ자 가로관 앞', 'str', (hb[0], -106, hz[0]), (hb[0], 106, hz[0]), p['hoop']['bar'][0]/2, 2); Q[-1]['need'] = None; W('barr', 'ㄷ자 가로관 뒤', 'str', (hb[1], -106, hz[1]), (hb[1], 106, hz[1]), p['hoop']['bar'][0]/2, 2, ['plate']); Q[-1]['need'] = None
    W('spar', '안쪽 스파 Ø20', 'str', (sx,-450,sz), (sx,450,sz), 10, 2, ['plate'])
    tz = lambda x: tb['z0']+(p['tail']['z']-tb['z0'])*(x-tb['x0'])/(tb['x1']-tb['x0']); W('tail', f"꼬리관 Ø{tb['D']:.0f} (껍질 속, x 222~275)", 'str', (tb['x0'], 0, tb['z0']), (275, 0, tz(275)), tb['D']/2+1, 2, ['plate']); return Q      # 반지름 +1 = 겉 덧관. 여기 겉면에는 등줄기가 없어 x 275 위쪽이 1.2 로 걸림. B2 메시로는 위쪽은 비어 있고 배 쪽이 좁음 (x 300~330 에서 0.5)
AWG = {10: (5.0, 70.), 12: (4.0, 45.), 14: (3.5, 28.), 16: (3.0, 19.), 20: (1.8, 8.5), 22: (1.5, 5.5), 24: (1.3, 3.7), 26: (1.2, 2.6), 28: (1.0, 1.8)}      # 바깥지름 mm, 무게 g/m (실리콘 전선, 어림)
ESC_OUT = dict(x=(-140., 555.), y=412.9, z=48., size=(68., 8.7, 25.), hole_x=(-95., 515.), hole=(16., 6.), cap_x=(-118., 533.), cap_y=371.)      # 리프트 ESC: 붐 바깥 옆면에 세움, 알루미늄 면이 바깥 (12-28 채택, 감사 통과: audit/boom_esc. 구멍은 관절을 받아 재기 전에 뚫지 않음. 뒤 구멍은 관절 고리에서 2 mm 라 500 → 515 로 옮김)
LEAD = 150     # MN501-S KV360 에 붙어 오는 선: 16 AWG 150 mm, 무게 175 g 에 들어 있음 (ligpower.com 제품 표, 12-28 확인)
def routes(p):
    """선 하나하나. t = power 전원 / signal 신호 / servo 서보 / tube 공기관. P = 지나는 점, n = 가닥 수, extra = 접힘·끼움 여유 mm, ends = 닿는 부품, own = 부품에 붙어 오는 선 (무게를 따로 안 셈), lead = 모터에 붙어 오는 선 mm (모터 무게 175 g 에 들어 있음)"""
    R = []; by, xf, xr = p['boom_y'], p['xf'], p['xr']; bx = p['bat_x']+p['bat'][0]/2; gx = p['gps_x']
    def r(k, a, b, t, awg, n, P, con, ends=(), extra=20, r_=None, own=False, side=0, need=None, lead=0): R.append(dict(k=k, frm=a, to=b, t=t, awg=awg, n=n, P=[[float(v) for v in q] for q in P], con=con, ends=list(ends), extra=extra, lead=lead, r=r_ or (AWG[awg][0]/2 if n < 2 else AWG[awg][0]), own=own))
    r('bat', '배터리', '전원 플러그 AS150U', 'power', 10, 2, [(bx, -12, 90), (149, -14, 96.3), (157, -28, 96.4), (157, -37, 96.4), (157, -42, 90)], 'AS150U (배터리 플러그를 바꿔 납땜)', ['battery', 'xt90', 'cap'], 10, own=True, r_=2.5)
    r('main', '전원 플러그 AS150U', '나눔판', 'power', 10, 2, [(163, -86, 86), (163, -98, 80), (163, -98, 68), (160, -88, 61), (160, -25, 61)], 'AS150U + 납땜', ['xt90', 'pdb', 'plate'])
    for s, n in ((-1, '왼쪽'), (1, '오른쪽')):
        r(f'wp{s}', '나눔판', f'날개 플러그 {n}', 'power', 12, 2, [(180, s*25, 61), (180, s*95, 61), (180, s*113, 67)], '납땜 + XT60H', ['pdb', 'plate'])
        r(f'wq{s}', f'날개 플러그 {n}', f'허브 속 갈래 {n}', 'power', 12, 2, [(178, s*152, 68), (178, s*300, 71), (181, s*355, 71), (181, s*376, 70.5), (180, s*381.5, 70)], 'XT60H + 납땜 갈래', extra=40)
        for q, t, e in (('f', '앞', [(182, s*376.3, 50), (178, s*389, 48), (-85, s*by, 48), (-95, s*404, 48), (-106, s*412.9, 48)]), ('r', '뒤', [(188, s*376.3, 50), (192, s*389, 48), (505, s*by, 48), (515, s*404, 48), (521, s*412.9, 48)])):      # ESC 는 붐 밖 (ESC_OUT). m = 직류 두 가닥, e = 신호·접지. 접이 관절에서 안 자름
            r(f'm{q}{s}', f'허브 속 갈래 {n}', f'{t} 리프트 ESC {n}', 'power', 16, 2, [(180, s*381.5, 70), (184, s*373.5, 69), (185, s*372.8, 56)]+e, '납땜 (ESC 입력, 콘덴서 1000 µF 와 함께)', extra=70); r(f'e{q}{s}', f'허브 속 신호 갈래 {n}', f'{t} 리프트 ESC {n}', 'signal', 26, 2, [(180, s*381.5, 70), (184, s*373.5, 69), (185, s*372.8, 56)]+e, '서보 플러그', extra=70, r_=1.8)
        P0 = [(188, 62, 82), (184, 84, 88), (165, 96, 80), (152, 113, 70)] if s > 0 else [(186, 53, 84), (176, 51, 93.5), (166, 45, 96.2), (164.0, 38, 96.6), (165.4, -39, 96.6), (182.6, -52.4, 95), (181.1, -83.2, 89), (177.7, -106.6, 77.4), (152, -113, 70)]
        r(f'sg{s}', f"비행 컨트롤러 출력 {'7·6·1' if s < 0 else '5·8·2'}", f'날개 신호 플러그 {n}', 'signal', 26, 6, P0, '서보 플러그 + MPX 6핀', ['pixhawk', 'plate'], r_=2.5)
        r(f'es{s}', f'날개 신호 플러그 {n}', f'허브 속 신호 갈래 {n}', 'signal', 26, 3, [(158, s*150, 67), (165, s*240, 70), (167, s*300, 71), (171, s*355, 69), (172, s*367, 67.5), (174.5, s*373.5, 60)], 'MPX 6핀 + 납땜', extra=40, r_=1.8)
        r(f'as{s}', f'날개 신호 플러그 {n}', f'에일러론 서보 {n}', 'servo', 26, 3, [(150, s*150, 71.5), (180, s*160, 82), (207, s*165, 86.2), (235, s*175, 80), (250, s*285, 73.5), (257.5, s*411, 73.5), (289, s*601, 72.5), (287, s*624, 72)], 'MPX 6핀 + 서보 플러그', extra=40, r_=2)
    r('ne', '나눔판', '앞 모터 ESC', 'power', 12, 2, [(170, -25, 61), (170, -40, 61), (166, -47, 71), (140, -50, 71.5), (86, -54, 72)], '납땜', ['pdb', 'esc', 'plate'])
    r('nm', '앞 모터 ESC', '앞 모터', 'power', 14, 3, [(13.5, -50, 72), (-20, -42.3, 69), (-44, -37.3, 69), (-49.7, -22, 68)], '3.5 mm 총알 플러그', ['esc', 'nosem'], own=True)
    r('bi', '나눔판', 'BEC 2개 (7.5 A 퓨즈 하나씩)', 'power', 20, 4, [(189, -25, 60), (189, -44, 60), (207, -50, 60), (222, -52, 62), (238, -56, 72)], '납땜 + 7.5 A 퓨즈', ['pdb', 'bec', 'bec2', 'plate'], r_=1.8)
    r('bo', 'BEC 2개 → 다이오드', '비행 컨트롤러 서보 줄 (8 V)', 'servo', 20, 2, [(230, -84, 82), (214, -81, 87.5), (200, -78, 88), (190, -56, 89), (180, -42, 93.5), (177, -36.5, 95), (170.2, -36, 95), (170.2, -27, 95), (181, -19, 90), (181, 17.5, 88), (168, 20, 88.5), (157, 21, 91), (156.6, 26, 96.6), (156.4, 38, 96.6), (154, 45, 95), (151, 57, 90.3), (160, 69, 90), (183, 70, 90), (191, 64, 87)], '다이오드 합침 + 서보 플러그', ['bec', 'bec2', 'diode', 'pixhawk', 'plate'], extra=60, r_=1.8)
    r('ts', '비행 컨트롤러 출력 9·10', '꼬리 서보 ×2', 'servo', 28, 6, [(189, 44, 86), (180, 40, 93.5), (170, 37, 95), (169.3, 27, 95), (182, 20, 95), (212, 10, 91), (224, 0, 83.4), (236, 0, 83.0), (248.5, 0, 82.45), (282, 0, 82.75), (290, 0, 82.4), (297.5, 0, 80.75), (310, 0, 80.23), (322.5, 0, 79.7), (334, 0, 79.5), (380, 0, 72), (600, 0, 63), (890, 0, 52), (902, 0, 44), (918, 0, 43), (932, 12, 52), (944, 32.8, 74.9)], '서보 플러그', ['pixhawk', 'plate', 'tail', 'sad1', 'sad2'], extra=60, r_=1.5)      # 납작한 선 두 가닥을 포개 높이 3 이하로 묶어 관 천장에 붙임: 핀 (z 73) 위로 0.4 만 뜸 (라이너 Ø22/18 이 들어와 자리가 줄었음, 12-30). 핀을 붙인 뒤에 선을 넣음. Ø5 로 뭉치면 안 됨
    r('gp', '비행 컨트롤러 GPS1', 'GPS·나침반', 'signal', 28, 6, [(150, 80, 80), (160, 92, 88), (200, 76, 91.5), (240, 59, 85.8), (262, 43.5, 83.2), (271, 40.5, 82), (280, 38.6, 83.2), (285.5, 37.6, 83.4), (290, 37.2, 82.8), (292.4, 42, 81.2), (293.5, 48, 80.6), (297, 53, 79.6), (304, 57, 77.5), (325, 56, 74), (355, 54, 68.5), (358, 28, 68.5), (gx-6, 8, 86)], 'JST-GH 10핀 → 6핀', ['pixhawk', 'gps'], extra=30, r_=1.5)      # 핀 위에서 B2 턱과 옆판 덧판 사이 (y 37~38, 양쪽 틈 1.2) 로 지나감. 여섯 가닥 묶음 Ø3
    r('ad', '비행 컨트롤러 I2C', '속도 센서', 'signal', 28, 4, [(136, 80, 78), (140, 91, 86), (200, 78, 88), (236, 50, 82), (240, 46, 76)], 'JST-GH 4핀', ['pixhawk', 'airspeed'], r_=1.5)
    r('tu', '속도 센서', '피토관 (오른쪽 날개 y 660)', 'tube', None, 2, [(246, 70, 75), (232, 82, 83), (212, 90, 88), (191, 93, 86), (189, 118, 83), (189.8, 145, 76), (189.8, 350, 76), (189.5, 405, 72.5), (190, 452, 72.5), (222, 648, 71.5), (212, 660, 70)], '실리콘 튜브 Ø4, 뿌리에서 꽂음', ['airspeed'], extra=60, r_=2)
    r('rx', '수신기', '비행 컨트롤러 TELEM1', 'signal', 28, 4, [(77, 58, 74), (96, 82, 76), (118, 88, 80), (122, 80, 80)], 'JST-GH 6핀', ['receiver', 'pixhawk'], r_=1.5)
    r('pw', '나눔판', '비행 컨트롤러 POWER (5 V·GND·전류·전압 1/21 만)', 'signal', 26, 6, [(156, 23, 62), (155, 40, 60), (148, 90, 64), (146, 91, 76), (146, 80, 78)], '납땜 + POWER 플러그', ['pdb', 'pixhawk', 'plate'], r_=2)
    r('ns', '비행 컨트롤러 출력 3', '앞 모터 ESC', 'signal', 26, 2, [(187, 57, 85), (170, 57, 94), (160, 47, 96.3), (159.9, 38, 96.3), (161.5, -39, 96.3), (157, -47, 97.3), (140, -46, 96), (100, -50, 84), (82, -54, 77)], '서보 플러그 (빨간 선 뺌)', ['pixhawk', 'esc', 'plate'], r_=1.2)
    r('bz', '비행 컨트롤러 GPS1', '부저', 'signal', 28, 2, [(120, 80, 74), (100, 90, 74), (60, 80, 72), (30, 52, 72)], 'GPS1 갈래', ['pixhawk', 'buzzer', 'ant2', 'ant1'], r_=1)
    for q in R:
        P = np.array(q['P']); q['len'] = int(round((np.linalg.norm(np.diff(P, axis=0), axis=1).sum()+q['extra']-q['lead'])/5)*5); q['g'] = 0. if q['own'] or not q['awg'] else round(q['len']/1e3*q['n']*AWG[q['awg']][1], 1)
    return R
def wing_check(p, st=1.5):
    """날개·허브 속 선 (y 112 바깥, 오른쪽) 을 1.5 mm 마다 겉면, 카본 관, ESC, 서로와 견줌. 돌려줌: 선마다 가장 좁은 곳 (mm). 전원 두 가닥은 앞뒤로 나란한 저마다의 선으로 셈"""
    by, bz = p['boom_y'], p['boom_z']; sx, sz = p['spar']; o = p['outer']; pn = p['pin']; T = [('안쪽 스파', (sx, 112, sz), (sx, 450, sz), 10.), ('바깥 스파', o['a'], o['b'], o['D']/2), ('뿌리 핀', (pn['x'], 112., pn['z']), (pn['x'], pn['y1'], pn['z']), pn['D']/2), ('붐관', (p['xf'], by, bz), (p['xr'], by, bz), 12.5), ('붐 덧관', (146, by, bz), (224, by, bz), 14.)]; W = []; out = []
    def dist(S, a, b): a, b = np.array(a, float), np.array(b, float); d = b-a; t = np.clip(((S-a)@d)/(d@d), 0, 1); return np.linalg.norm(S-a-t[:,None]*d, axis=1)
    for r in routes(p):
        b = r['k']
        if b not in ('wq1', 'mf1', 'mr1', 'es1', 'as1', 'tu'): continue
        P = np.array(r['P']); S = np.vstack([a+(c-a)*np.linspace(0, 1, max(2, int(np.linalg.norm(c-a)/st)))[:,None] for a, c in zip(P, P[1:])]); S = S[(S[:,1] > 112) & (S[:,1] < 450)]
        if b in ('mf1', 'mr1'): S = S[S[:,2] > 52.5]      # 그 밖은 옆 구멍 (x 185, 22×7) 과 붐관 속
        for n, dx in ((('a', -2.1), ('b', 2.1)) if b == 'wq1' else (('', 0.),)): W.append((b+n, b, S+[dx, 0, 0], {'wq1': 2., 'mf1': 1.5, 'mr1': 1.5}.get(b, r['r'])))
    for k, b, Q, rad in W:
        f = np.where(Q[:,1] < 355, G.f_wing(Q, (-300., 300.) if Q[:,1].max() < 300 else (100., 470.)), np.where(Q[:,1] > 411, G.f_wing(Q, (100., 470.)), G.f_hub(Q))); i = int(f.argmax()); q = dict(k=k, skin=round(float(-f[i]-rad), 1), skin_at=[round(float(v)) for v in Q[i]])
        for n, a, c, R in T: q[n] = round(float((dist(Q, a, c)-R-rad).min()), 1)
        z = Q[Q[:,2] > 34]; near = [(float(cKDTree(w[2]).query(z)[0].min()-rad-w[3]), w[0]) for w in W if w[1] != b and not {w[1], b} <= {'wq1', 'mf1', 'mr1'}] if len(z) else [(9., '-')]; q['다른 선'] = [round(min(near)[0], 1), min(near)[1]]; q['ok'] = bool(q['skin'] >= 1. and all(q[t[0]] >= .4 for t in T) and q['다른 선'][0] >= 0); out.append(q)
    return out
def wire_mass(p):      # 선 무게와 무게중심 x: 몸통 / 붐·날개 전원 / 에일러론 / 꼬리 서보
    o = {}; grp = lambda k: '붐' if k[:2] in ('wq', 'mf', 'mr', 'ef', 'er', 'es') else '날개' if k[:2] == 'as' else '꼬리' if k == 'ts' else '몸통'
    for r in routes(p):
        P = np.array(r['P']); L = np.linalg.norm(np.diff(P, axis=0), axis=1); s_ = np.linspace(0, L.sum()-r['lead'], 200); x = float(np.interp(s_, np.r_[0, np.cumsum(L)], P[:,0]).mean()); m, mx = o.get(grp(r['k']), (0, 0)); o[grp(r['k'])] = (m+r['g'], mx+r['g']*x)
    return {k: (m, mx/m) for k, (m, mx) in o.items()}
TS = {}      # 꼬리 선이 관 속에서 벽과 핀에서 떨어진 거리
def route_check(p, Q):
    """몸통 속 (|y| < 105) 선이 부품·뼈대·껍질과 부딪히나. 전원선은 전장에서 3 mm, 나머지는 닿지만 않으면 됨. 옆판은 창이나 윗변 위로만 지남"""
    bad = []; py = p['plate']['y']; import shapely; PLATE = shapely.Polygon(keel(p)['outline']).difference(shapely.union_all([shapely.box(a, c, b, d) for a, b, c, d in WIN]))
    for r in routes(p):
        P = np.array(r['P']); S = np.vstack([a+(b-a)*np.linspace(0, 1, max(2, int(np.linalg.norm(b-a)/2)))[:,None] for a, b in zip(P, P[1:])]); S0 = S; S = S[(np.abs(S[:,1]) < 105) & (S[:,0] < (330 if r['k'] == 'ts' else 385))]
        if not len(S): continue
        if r['k'] != 'nm':
            c = min(min(z-zl(x, y)[0], zl(x, y)[1]-z) for x, y, z in (S[S[:,0] < 275] if r['k'] == 'ts' else S)[::3])-r['r']
            if c < 1.95 and r['k'] != 'gp': bad.append([r['k'], '겉면', round(float(c), 1)])
        if r['k'] == 'ts':      # 꼬리관 속: 속벽과 뿌리 핀에 닿지 않나
            tb = p['tube']; T_ = np.vstack([a+(b-a)*np.linspace(0, 1, 200)[:,None] for a, b in zip(P, P[1:])]); T_ = T_[(T_[:,0] > tb['x0']+2) & (T_[:,0] < tb['x1']-10)]; tx = T_[:,0]; ax = tb['z0']+(p['tail']['z']-tb['z0'])*(tx-tb['x0'])/(tb['x1']-tb['x0'])
            Ri = np.where((tx > 223.5) & (tx < 248.5) | (tx > 297.5) & (tx < 322.5), 9., np.where(tx < 325, 11., np.where(tx < 460, 12., 13.)))      # 라이너 Ø22/18 두 토막, 터서 넣은 덧관 속 Ø22, 속관 Ø24, 관 Ø26 (joints 12-30)
            w_ = Ri-np.hypot(T_[:,1], T_[:,2]-ax)-r['r']; pn = p['pin']; q_ = dict(벽=round(float(w_.min()), 2), 벽_x=round(float(tx[w_.argmin()])))
            for n_, X_, Z_, R_ in (('뿌리 핀', pn['x'], pn['z'], pn['D']/2), ('C45 앞 핀', 236., 76.48, 4.), ('C45 뒤 핀', 310., 73.73, 4.)): q_[n_] = round(float((np.hypot(tx-X_, T_[:,2]-Z_)-R_-r['r']).min()), 2)
            TS.update(q_)
            if min(v for n_, v in q_.items() if n_ != '벽_x') < .95: bad.append(['ts', '꼬리관 속', q_])
        y_ = np.maximum(np.abs(np.abs(S0[:,1])-py)-p['plate']['t']/2, 0); k_ = y_ < r['r']+1      # 옆판: 진짜 바깥선과 창으로 잼 (전에는 홈을 네모로 봐서 모서리를 놓침)
        if k_.any():
            d = np.hypot(shapely.distance(PLATE, shapely.points(S0[k_][:,[0,2]])), y_[k_])-r['r']; m = int(d.argmin())
            if d[m] < .3: bad.append([r['k'], '옆판', [round(float(v)) for v in S0[k_][m]], round(float(d[m]), 1)])
        for q in Q:
            if q['kind'] == 'plug' or q['k'] in r['ends'] or q['k'] in ('plate', 'strap', 'tray', 'rib1', 'rib-1'): continue
            d = min((np.linalg.norm(np.maximum(np.maximum(l-S, S-h), 0), axis=1).min() for l, h in seg(q)))-r['r']; n = 3 if r['t'] == 'power' and q['kind'] == 'elec' else 0
            if q['k'] == 'pin': d = float((np.hypot(S[:,0]-q['a'][0], S[:,2]-q['a'][2])+np.maximum(np.abs(S[:,1])-q['b'][1], 0)).min())-q['r']-r['r']; n = .95 if r['k'] == 'ts' else 1.5      # 핀은 둥근 관 그대로. 옆에서 밀어 넣는 길이라 1.5 띄움
            if d < n-.05: bad.append([r['k'], q['n'], round(float(d), 1)])
    return bad
def seg_dist(P, x):      # 꺾은선 P 와 점 x 사이 거리
    P = np.array(P); b = 1e9
    for u, v in zip(P, P[1:]): d = v-u; t = np.clip(((x-u)@d)/(d@d), 0, 1); b = min(b, np.linalg.norm(u+t*d-x))
    return float(b)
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
        if q['k'] == 'plate' or q['need'] is None: q.update(clear=2.0 if q['k'] == 'plate' else None, ok=True); continue
        P = cyl(q['a'], q['b'], q['r']) if 'a' in q else tilted(q['c'], q['d'], q['tilt']); v = vclear(P) if np.abs(P[:,1]).max() > 290 or 'a' in q else clear(P); q.update(clear=round(v, 1), ok=bool(v >= q['need']-.05))
    for a, b in itertools.combinations(Q, 2):
        if a['k'] == b['k'] or b['k'] in a['touch'] or a['k'] in b['touch']: continue
        e = 'elec' in (a['kind'], b['kind']); n = 5 if e and 'str' not in (a['kind'], b['kind']) else 1 if e else .5; g = gap(a, b)
        if g < n-.05: bad.append([a['n'], b['n'], round(g, 1), n])
        elif e and g < 8: near.append([a['n'], b['n'], round(g, 1)])
    ok = lambda d: [x for x in range(60, 96) if max(clear(tilted((x, 0, z), d, 2.5)) for z in (74, 75)) >= 4.95]
    R = routes(p); g = np.array(next(q for q in Q if q['k'] == 'gps')['c']); mag = {r['frm']+' → '+r['to']: round(seg_dist(r['P'], g)) for r in R if r['t'] == 'power'}
    rg = lambda d: [min(ok(d)), max(ok(d))] if ok(d) else None
    return Q, dict(bad=bad, near=near, cowl_d=p['motor_d']+7, battery_x=rg(p['bat']), battery_x_backup=rg(p['bat2']), route_bad=route_check(p, Q), compass_min=min(mag.values()), compass_mm=mag, routes=R, win=WIN, notch=NOTCH, dbl=DBL, keel=keel(p))
