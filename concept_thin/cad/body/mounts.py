"""속 받침: B5 배터리 받침, E1 앞 ESC, E2 비행 컨트롤러, E3 수신기, E4 BEC, E5 속도 센서, E6 GPS, E7 전원 플러그. 자리는 ../../layout.json packing. python ../runjob.py 13 mounts.py"""
from body_lib import *; import occ_lib as K
PK = {q['k']: q for q in LAY['packing']}; TL = np.radians(PK['tray']['tilt'])
def tray_T(): c, s = np.cos(TL), np.sin(TL); return np.array([[c, 0, -s, PK['tray']['c'][0]], [0, 1, 0, 0], [s, 0, c, PK['tray']['c'][2]]])
def B5():
    """제 좌표 (z=0 바닥판 가운데). 바닥판 2, 귀 3.5 (앞다리 블록 M3×20 너트), 끈 자리 2, 앞뒤 멈춤턱"""
    T = tray_T(); Y1 = IF['keel']['y']-IF['keel']['t']/2-.05; Y0 = Y1-3.45; NU = [h for h in IF['keel']['holes'] if h['k'].startswith(('앞다리', 'L 발 앞'))]; bc = ((np.array(PK['battery']['c'])-T[:, 3])@T[:, :3])[0]; lb = PK['battery']['d'][0]/2+1.; q = K.box((-50, -Y1, -1), (50, Y1, 1)); A = []
    for s in (1, -1):
        A += [K.box((-50, min(s*Y0, s*Y1), -1), (50, max(s*Y0, s*Y1), 9)), K.prism([(-50, s*(Y0+.01), .9), (-50, s*(Y0+.01), 1.9), (-50, s*(Y0-.9), .9)], (100, 0, 0))]
        for e in (1, -1): a = lambda u: e*u; l0, l1 = sorted((bc+e*lb, bc+e*(lb+2.5))); x = (min(e*49, l0), max(e*49, l1)); A += [K.box((x[0], min(s*8, s*19), -1), (x[1], max(s*8, s*19), 1)), K.box((l0, min(s*8, s*19), -1), (l1, max(s*8, s*19), 8))]
    q = K.fuse(q, *A); c = []
    for x in (-12., 24.):
        for s in (1, -1): c.append(K.box((x-11, min(s*(Y0-2.2), s*(Y1+1)), -2), (x+11, max(s*(Y0-2.2), s*(Y1+1)), 20)))      # 끈 폭 20 이 지나감
    for x, w in ((-12, 16), (24, 16)): c.append(K.prism([(x-w/2+(0 if abs(u) < 1 else 0), y, -2) for u, y in ((0, -17),)]+[(x+w/2, -17, -2), (x+w/2, 17, -2), (x-w/2, 17, -2)], (0, 0, 4)))
    q = K.cut(q, *c); R = np.linalg.inv(np.vstack([T, [0, 0, 0, 1]])); 
    for h in NU:
        for s in (1, -1):
            p = (R@np.array([h['x'], 0, h['z'], 1]))[:3]; hexa = [(p[0]+3.25*np.cos(t), s*(Y0-1), p[2]+3.25*np.sin(t)) for t in np.arange(6)*np.pi/3+np.pi/6]; q = K.cut(q, K.cyl((p[0], s*(Y0-5), p[2]), (p[0], s*(Y1+1), p[2]), 3.4), K.prism(hexa, (0, s*3.6, 0)), K.box((p[0]-3.25*np.cos(np.pi/6), min(s*(Y0-3.2), s*(Y0+.01)), p[2]-3.3), (p[0]+3.25*np.cos(np.pi/6), max(s*(Y0-3.2), s*(Y0+.01)), 20)))
    return K.one(q)
def man(s): m = K.mesh(s); q = Manifold(Mesh(m.vertices.astype(np.float32), m.faces.astype(np.uint32))); assert q.status() == m3.Error.NoError; return q
def plate(x, y, z, t=2., win=True, m=5.):      # 가운데를 뚫은 얇은 판
    q = box((x[0], y[0], z-t), (x[1], y[1], z)); return q-box((x[0]+m, y[0]+m, z-9), (x[1]-m, y[1]-m, z+9)) if win else q
def IN():      # 배 껍질 속면. B1 뒤 혀 (x 136~163) 와 배 리브 자리는 비킴
    s = lambda x0, x1, y: both(box((x0, y-.8, 30), (x1, y+.8, 66)))-lev(4.4); return lev(1.15)-(box((135, -120, 30), (163.7, 120, 66))-lev(2.5))-s(-40, 140, 56)-s(-40, 140, 80)-s(163, 380, 56)-s(163, 380, 80)
def stand(x, y, z, ys, notch=()):      # 판 + x 방향 세로 벽 두 장이 배 껍질까지. 벽 밑은 껍질 모양
    q = plate(x, y, z)
    for w in ys: q = q+box((x[0], w-.7, 40), (x[1], w+.7, z-1))+(box((x[0], w-2.5, 40), (x[1], w+2.5, z-1))^(IN()-lev(2.4)))
    for a, b, c, d in notch: q = q-box((a, y[0]-9, c), (b, y[1]+9, d))
    return q^IN()
def E1(): c, d = PK['esc']['c'], PK['esc']['d']; z = c[2]-d[2]/2; bt = PK['hbf-1']['c'][2]+PK['hbf-1']['d'][2]/2; q = plate((c[0]-33, c[0]+33), (c[1]-15, -34), z, 2., m=4)+box((c[0]-33, -49, z-2), (c[0]+33, -44, z))+box((c[0]-22, -49, bt+.2), (c[0]+33, -44, z-1))+box((c[0]-22, -39, bt+.2), (c[0]+33, -34, z-1)); return q-both(box((c[0]-10, -47.5, 0), (c[0]-6, -45.5, 200)))
def E2(): c, d = PK['pixhawk']['c'], PK['pixhawk']['d']; z = c[2]-d[2]/2-3; x = (c[0]-25, c[0]+25); return stand(x, (c[1]-18, c[1]+18), z, (c[1]-15, c[1]+15), [(c[0]-1, c[0]+17, 55, z-2.6)])
def E3(): c, d = PK['receiver']['c'], PK['receiver']['d']; z = c[2]-d[2]/2; bt = PK['hbf1']['c'][2]+PK['hbf1']['d'][2]/2; return box((c[0]-11, 46, z-1.6), (c[0]+11, c[1]+6.5, z))+box((c[0]-11, 46, bt+.2), (c[0]+11, 47.6, z))+box((c[0]-11, 41, bt+.2), (c[0]+11, 47.6, bt+1.6))+prism([(41.2, bt+1.5), (46.2, bt+1.5), (46.2, bt+6.5)], 'x', c[0]-11, c[0]+11)
def E4(): c, d = PK['bec2']['c'], PK['bec2']['d']; z = c[2]-d[2]/2; return stand((c[0]-16, c[0]+16), (c[1]-12, c[1]+12), z, (c[1]-9, c[1]+9))
def E5(): c, d = PK['airspeed']['c'], PK['airspeed']['d']; z = c[2]-d[2]/2; q = stand((c[0]-10, c[0]+10), (c[1]-10, c[1]+10), z, (c[1]-7.5, c[1]+7.5)); return q
def legs2(x, y, z, ys, xs, notch=()):      # stand 와 같은데 다리를 xs 구간에만 세움
    q = plate(x, y, z, 2., m=4)
    for w in ys:
        for a, b in xs: q = q+box((a, w-.7, 40), (b, w+.7, z-1))+(box((a, w-2.5, 40), (b, w+2.5, z-1))^(IN()-lev(2.4)))
    return (q-union([Manifold()]+[box(*n) for n in notch]))^IN()
def E8():      # 앞 ESC 받침 (2026-12-31, E1 대신): E1 은 없어진 안장 블록 위에 서 있었음. 배 껍질에 선다
    c, d = PK['esc']['c'], PK['esc']['d']; z = c[2]-d[2]/2; return legs2((c[0]-33, c[0]+33), (c[1]-15, -36.6), z, (-46.5, -62.), ((c[0]-33, c[0]-13), (c[0]+13, c[0]+33)))+box((c[0]-33, -49, z-2), (c[0]+33, -44, z))-both(box((c[0]-10, -47.5, 0), (c[0]-6, -45.5, 200)))
def E9():      # 수신기 받침 (E3 대신)
    c, d = PK['receiver']['c'], PK['receiver']['d']; z = c[2]-d[2]/2; return legs2((c[0]-11, c[0]+11), (46., c[1]+6.5), z, (48., 62.), ((c[0]-11, c[0]+11),))
def E6():
    c, d = PK['gps']['c'], PK['gps']['d']; z = c[2]-d[2]/2; t = next(t for t in IF['tubes'] if t['k'] == 'TAIL'); a, b = np.array(t['a']), np.array(t['b']); q = box((c[0]-11, -11, z-1.8), (c[0]+11, 11, z))+box((c[0]-11, -9.5, z-7), (c[0]+11, 9.5, z-1)); q = q-cyl(a, b, t['OD']+.4)-box((c[0]-2.5, -20, z-5), (c[0]+2.5, 20, z-2.4)); w = next(w for w in IF['wires'] if w['k'] == 'gp')['P']; return q
def E7():
    c, d = PK['xt90']['c'], PK['xt90']['d']; z = c[2]-d[2]/2; yo = -(IF['keel']['y']+IF['keel']['t']/2+2.95); x = (c[0]-12, c[0]+12); q = box((x[0], c[1]-d[1]/2, z-2.4), (x[1], yo-.1, z))-box((x[0]+4, c[1]-d[1]/2+5, 0), (x[1]-4, yo-9, 200)); q = q+box((x[0], yo-3, z-11), (x[1], yo-.1, z))+prism([(yo-2.5, z-2), (yo-2.5, z-9), (yo-9.5, z-2)], 'x', x[0], x[0]+3)+prism([(yo-2.5, z-2), (yo-2.5, z-9), (yo-9.5, z-2)], 'x', x[1]-3, x[1])
    # 2026-12-31: 플러그를 뽑을 때 (위로 60 N 가정) 버티게 고침 (감사: 전에는 전선 자리와 끈 홈이 x 151 쪽 살대를 끊어 0.41). 살대 폭 3 -> 6.5, 다리 1.6 -> 2.6, 살대와 다리 사이 구석을 45도로 채움, 발은 45도로 넓어짐 (한 번에 2.4 튀어나오면 허공 줄), 끈 홈은 다리 뿌리와 전선 자리에서 떨어진 곳으로
    y0 = c[1]-d[1]/2; w_, l_ = 6.5, 2.6; q = q+union([box((a, y0, z-7.4), (a+w_, yo-2, z)) for a in (x[0], x[1]-w_)])
    q = q+(union([box((a, y0, 40), (a+l_, y0+14, z-1))+prism([(y0+13.9, z-7.3), (y0+13.9, z-15.4), (y0+22, z-7.3)], 'x', a, a+l_) for a in (x[0], x[1]-l_)]+[prism([(x[0]+l_-.1, z-7.3), (x[0]+l_-.1, z-7.4-w_+l_), (x[0]+w_, z-7.3)], 'y', y0, y0+14), prism([(x[1]-l_+.1, z-7.3), (x[1]-l_+.1, z-7.4-w_+l_), (x[1]-w_, z-7.3)], 'y', y0, y0+14)]+[box((a if a == x[0] else x[1]-l_-k, y0, 40), (x[0]+l_+k if a == x[0] else x[1], y0+14, z-1))^(IN()-lev(5.-k)) for a in x for k in np.arange(0, 2.41, .3)])^IN()); return q-union([box((x[0]-1, y, z-7.5), (x[0]+1.8, y+4, z+1))+box((x[1]-1.8, y, z-7.5), (x[1]+1, y+4, z+1)) for y in (c[1]-8, c[1]+1)])
def wirecut():      # 전선 자리
    W = {r['k']: 2*r['r'] for r in LAY['packing_info']['routes']}; o = []
    for w in IF['wires']:
        if w['k'] in W: P_ = np.array(w['P'], float); D_ = W[w['k']]+.4; o += [cyl(a, b, D_, n=20) for a, b in zip(P_[:-1], P_[1:]) if np.linalg.norm(b-a) > .1]+[Manifold.sphere(D_/2, 20).translate(tuple(p)) for p in P_]
    return union(o)
if __name__ == '__main__':
    for n in sys.argv[1:] or ['B5', 'E1', 'E2', 'E3', 'E4', 'E5', 'E6', 'E7', 'E8', 'E9']:
        m = man(B5()).transform(tray_T()) if n == 'B5' else globals()[n]()-wirecut(); D = sorted(m.decompose(), key=lambda d: -d.volume()); print(n, 'g', round(m.volume()*RHO, 1), len(D), [round(d.volume(), 2) for d in D[1:5]], np.round(m.bounding_box(), 1).tolist(), flush=True); save(n, D[0])
