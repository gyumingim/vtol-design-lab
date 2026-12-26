"""C1 날개 뿌리 (앞·뒤 두 조각), C2 안쪽 날개, 뿌리 카본 리브. python make_wing.py C1|C2|RIB"""
import sys; from jwing import *; F = C['fit']; wr = {w['k']: w for w in IF['wires']}; SX, SZ = 207., 73.5; PX, PZ = 286., 72.; XS = W['x_split']
def ypts(P, y0, y1):      # 꺾은선에서 y0~y1 만 (끝은 잘라서 이음)
    P = [np.array(q, float) for q in P]; o = []
    for a, b in zip(P[:-1], P[1:]):
        ta, tb = (0, 1) if abs(b[1]-a[1]) < 1e-9 else sorted(((y0-a[1])/(b[1]-a[1]), (y1-a[1])/(b[1]-a[1]))); ta, tb = max(ta, 0), min(tb, 1)
        if abs(b[1]-a[1]) < 1e-9 and not y0 <= a[1] <= y1 or ta >= tb: continue
        for q in (a+(b-a)*ta, a+(b-a)*tb):
            if not o or np.linalg.norm(q-o[-1]) > 1e-6: o.append(q)
    return o
Ly = lambda x, z, y0, y1, d: L.cyl((x, y0, z), (x, y1, z), d); My = lambda x, z, y0, y1, d: cyl((x, y0, z), (x, y1, z), d)
RB = W['rib']; RELY = W['pin_relief']      # 날개 리브: 두 단면 (y 110, 116.1) 안쪽 모두에 드는 겉에서 2.2 안. 핀 구멍은 pin_relief 사이만 Ø15 로 넓혀 핀이 양끝 (리브, 짧은 먼 받침) 에서만 닿게 함. 먼 받침은 일부러 짧음: 길면 핀이 기울 때 안쪽 끝만 세게 눌림 (pin_seat_3d.py)
def seat(y0, y1, dd=0.):      # 먼 받침의 벌어진 구멍: 반지름 틈 = glue/2 + far_flare s + far_crown (2s-1)^2, s 는 안쪽 끝 1, 바깥 끝 0 (pin_tune.py 와 같은 식). 풀 없이 마른 채로 닿음
    n = 12 if W['far_crown'] else 1; Y = np.linspace(y0, y1, n+1); q = (y1-Y)/(y1-y0); D = 14+F['glue']+dd+2*(W['far_flare']*q+W['far_crown']*(2*q-1)**2); return [(Y[i]-(.02 if i else 0), Y[i+1], D[i], D[i+1]) for i in range(n)]
def ramp():      # 먼 받침 앞의 경사 덩어리 (far_ramp): 덩어리가 갑자기 시작하면 앞 모서리에 응력이 몰림
    (ry, rw), (x0, x1, y0, _) = W['far_ramp'], W['far_box']; return m3.Manifold.hull(box((PX-rw/2, ry, 0), (PX+rw/2, ry+.01, 200))+box((x0, y0, 0), (x1, y0+.01, 200)))
def rib_poly(g):
    from shapely.geometry import Polygon, box as sb; S_ = [Polygon(np.vstack([a[:, [0, 2]], b[::-1][:, [0, 2]]])) for a, b in (wsec(110.), wsec(116.1))]
    return np.array(S_[0].intersection(S_[1]).buffer(-RB['inset']).intersection(sb(RB['x'][0], 0, RB['x'][1], 200)).simplify(.03).buffer(g, join_style=2).exterior.coords)[:-1]
def rib_net():      # 플러그 두 개, 선, 스파, 핀 자리를 뺀 진짜 판
    from shapely.geometry import Polygon, Point, box as sb; P = Polygon(rib_poly(0))
    for (x0, x1), (z0, z1) in RB['cut']: P = P.difference(sb(x0, z0, x1, z1))
    for x, z, d in RB['holes']: P = P.difference(Point(x, z).buffer(d/2, 48))
    assert P.geom_type == 'Polygon'; return P
def dow(P, yc): return [Ly(x, z, yc-W['dowel_L']/2-.5, yc+W['dowel_L']/2+.5, W['dowel_D']+F['pin4']) for x, z in P]
def dmod(P, y0, y1, n): return [(f'dow{n}{k}', My(x, z, y0, y1, 9.), 'ring') for k, (x, z) in enumerate(P)]
def wires(y0, y1, right, first): # 선 통로 (OCC)
    o = L.path(ypts(wr['wq1']['P'], y0, y1), 11.)+L.path(ypts(wr['es1']['P'], y0, y1), 6.6)+L.path(ypts(W['ail'], y0, y1) if not first else [np.array(q, float) for q in W['ail'][:7]], W['ail_d'][0 if first else 1])
    if right: o += L.path(ypts([[190.6, 105, 84.4]]+wr['tu']['P'][4:8], y0, y1), 7.)
    return o
def c1():
    O = loft(Y1); bx = lambda q: L.box((q[0][0], 100, q[1][0]), (q[0][1], q[2], q[1][1])); rp = rib_poly(W['rib_gap'])
    base = [Ly(SX, SZ, 100, 160, 20+F['slide']), Ly(PX, PZ, 100, RELY[0], 14+F['glue']), Ly(PX, PZ, RELY[0], 160, 15.), L.prism([(x, 100, z) for x, z in rp], (0, W['rib_floor']-100, 0)), bx(W['xt60']), bx(W['mpx'])]+dow(W['dow155'], 155.)
    mods = [('rib', box((100, 116, 40), (400, 117.3, 100)), 'solid'), ('face155', box((0, 155-W['face'], 0), (400, 155, 200)), 'solid'), ('spar', My(SX, SZ, 116, 155, 26.5), 'wall3'), ('sparF', My(SX, SZ, 116, 120, 25.4), 'solid'), ('sparE', My(SX, SZ, 151, 155, 25.4), 'solid'), ('pin', My(PX, PZ, 116, 123, 19.6), 'solid'), ('pinE', My(PX, PZ, 151, 155, 21.4), 'solid'), ('rim', box((0, 152, 0), (400, 155, 200)), 'wall3'), ('top', box((0, 110, 0), (400, 113, 200)), 'wall3')]+dmod(W['dow155'], 141.5, 155, 'a')
    for s in 'RL':
        b = L.cut(O, *base, *wires(100, 156, s == 'R', True))
        for n, a in (('F', L.box((0, 90, 0), (XS, 170, 200))), ('A', L.box((XS, 90, 0), (500, 170, 200)))):
            q = L.one(L.common(b, a), 5); assert L.valid(q); emit(f'C1{n}_{s}', q, mods, s, 'y')
def c2():
    O = loft(Y2); e0, e1 = osp(W['ospar_y']), osp(360.); d = (e1-e0)/np.linalg.norm(e1-e0)
    base = [Ly(SX, SZ, 150, 360, 20+F['slide']), Ly(PX, PZ, 150, RELY[1]+.02, 15.), *[L.cyl((PX, a, PZ), (PX, b, PZ), d, e) for a, b, d, e in seat(*W['pin_seat'])], Ly(PX, PZ, W['pin_seat'][1]-.02, W['pin_end'], 15.), L.cyl(e0, e1, 16+F['glue'])]+dow(W['dow155'], 155.)+dow(W['dow355'], 355.)
    mods = [('rim', box((0, 155, 0), (400, 158, 200)), 'wall3'), ('rimT', box((0, 352, 0), (400, 355, 200)), 'wall3'), ('face355', box((0, 355-W['face'], 0), (400, 355, 200)), 'solid'), ('face155', box((0, 155, 0), (400, 155+W['face'], 200)), 'solid'), ('pin', My(PX, PZ, 155, 159, 21.4), 'solid'), ('pinB', box((W['far_box'][0], W['far_box'][2], 0), (W['far_box'][1], W['far_box'][3], 200)), 'solid'), ('pinR', ramp(), 'solid'), ('web', box((194, W['far_web'][0], 0), (299, W['far_web'][1], 200)), 'solid'), ('sparA', My(SX, SZ, 155, 160, 25.4), 'solid'), ('sparB', My(SX, SZ, 299, 321, 24.6), 'solid'), ('sparC', My(SX, SZ, 345, 355, 24.6), 'solid'), ('osB', cyl(osp(299.4), osp(321), 22.4), 'solid'), ('osC', cyl(osp(343), osp(355), 22.4), 'solid'), ('ow', box((SX+8, 298, SZ-6), (osp(310)[0], 322, SZ+6)), 'solid'), ('owC', box((SX+8, 343, SZ-6), (osp(350)[0], 355, SZ+6)), 'solid')]+dmod(W['dow155'], 155, 168.5, 'a')+dmod(W['dow355'], 341.5, 355, 'b')
    M0 = brep(O, .015, .08); print('겉 그물', M0.num_tri(), flush=True)
    for s in 'RL':      # STEP 은 CAD 로, STL 그물은 겉·구멍을 따로 그물로 만들어 뺌 (CAD 자른 뒤 그물은 안 닫히는 곳이 있음)
        K = [*base, *wires(154, 356, s == 'R', False)]; q = L.one(L.cut(O, *K), 5); assert L.valid(q); g = one(M0-add(*[brep(k, .01, .05) for k in K]), 5); print('부피 차이 %', round(100*(g.volume()/L.vol(q)-1), 3)); emit(f'C2_{s}', q, mods, s, g)
UP = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0.]]); DN = np.array([[1, 0, 0], [0, 0, 1], [0, -1, 0.]])
def emit(n, q, mods, s, g):      # C1 은 y 155 면이 바닥 (y 가 줄어드는 쪽이 위), C2 는 y 155 면이 바닥 (y 가 느는 쪽이 위)
    c1_ = n.startswith('C1'); R = DN if c1_ == (s == 'R') else UP
    g = g if hasattr(g, 'volume') else brep(q, .015, .08)
    if s == 'L': q = L.mirror_y(q); g = mir(g); mods = [(a, mir(b), c) for a, b, c in mods]
    if not c1_: h = np.sqrt(.5); R = np.array([[h, -h, 0], [h, h, 0], [0, 0, 1]])@R      # 시위 274 는 바닥에서 45도로 놓아야 240 안에 듦
    save(n, g, R, mods, step=q)
def rib():      # 날개 리브 (y 115) 와 몸통 리브 (y 105, 자리만 잡음: 핀 구멍을 넓혀 힘을 안 받게)
    from make_motor import dxf; from shapely.geometry import Polygon; import shapely; o = {}
    P = rib_net(); B = Polygon(IF['root_rib']['outline'])
    for x, z, d in ((SX, SZ, 20.4), (PX, PZ, RB['body_pin_d'])): B = B.difference(shapely.Point(x, z).buffer(d/2, 48))
    for n, q in (('WING_RIB_carbon2', P), ('BODY_RIB_carbon2', B)):
        out = np.array(q.exterior.coords)[:-1]; H_ = RB['holes'] if n[0] == 'W' else [(SX, SZ, 20.4), (PX, PZ, RB['body_pin_d'])]; sq = [np.array(r.coords)[:-1] for r in q.interiors if len(r.coords) < 9]; assert len(H_)+len(sq) == len(q.interiors)
        s = L.cut(L.prism([(x, 0, z) for x, z in out], (0, W['rib_t'], 0)), *[L.cyl((x, -1, z), (x, 5, z), d) for x, z, d in H_], *[L.prism([(x, -1, z) for x, z in c], (0, 6, 0)) for c in sq]); assert L.valid(s); write_step(s, n); dxf([tuple(map(float, c)) for c in out], H_, HERE/f'step/{n}.dxf', [[tuple(map(float, c)) for c in r] for r in sq])
        x0, z0, x1, z1 = q.bounds; X, Z = np.meshgrid(np.arange(x0, x1, .25), np.arange(z0, z1, .25)); k = shapely.contains_xy(q, X, Z); r2 = (X[k]-X[k].mean())**2+(Z[k]-Z[k].mean())**2
        o[n] = dict(g=L.vol(s)*1.55e-3, mesh=arr(brep(s)), area=float(q.area), J=float(r2.sum()/16), r=float(r2.max()**.5), size=[round(x1-x0, 1), round(z1-z0, 1)]); print(n, {k_: v for k_, v in o[n].items() if k_ != 'mesh'})
    pickle.dump(o, open(HERE/'out/rib.pkl', 'wb')); json.dump({n: {k_: v for k_, v in q.items() if k_ != 'mesh'} for n, q in o.items()}, open(HERE/'out/rib.json', 'w'), indent=1)
if __name__ == '__main__': dict(C1=c1, C2=c2, RIB=rib)[sys.argv[1]]()
