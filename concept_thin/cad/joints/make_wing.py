"""C1 날개 뿌리 (앞·뒤 두 조각), C2 안쪽 날개, 뿌리 카본 리브. python make_wing.py C1|C2|RIB"""
import sys; from jwing import *; F = C['fit']; wr = {w['k']: w for w in IF['wires']}; SX, SZ = 207., 73.5; PX, PZ = 286., C['c45']['pin_z']; XS = W['x_split']
def ypts(P, y0, y1):      # 꺾은선에서 y0~y1 만 (끝은 잘라서 이음)
    P = [np.array(q, float) for q in P]; o = []
    for a, b in zip(P[:-1], P[1:]):
        ta, tb = (0, 1) if abs(b[1]-a[1]) < 1e-9 else sorted(((y0-a[1])/(b[1]-a[1]), (y1-a[1])/(b[1]-a[1]))); ta, tb = max(ta, 0), min(tb, 1)
        if abs(b[1]-a[1]) < 1e-9 and not y0 <= a[1] <= y1 or ta >= tb: continue
        for q in (a+(b-a)*ta, a+(b-a)*tb):
            if not o or np.linalg.norm(q-o[-1]) > 1e-6: o.append(q)
    return o
Ly = lambda x, z, y0, y1, d: L.cyl((x, y0, z), (x, y1, z), d); My = lambda x, z, y0, y1, d: cyl((x, y0, z), (x, y1, z), d)
RB = W['rib']; PB, PE = W['pin_bore']; LY, LD = W['lock']; SR0, SR1, SRd = W['spar_relief']; F5 = W['face155']      # 날개 리브는 두 단면 (y 110, 116.1) 모두에 드는 겉에서 2.2 안. 핀 (몸통에 붙은 관) 은 이 리브에만 닿고 그 바깥은 헐거운 막힌 구멍. 스파 구멍은 이음 y 155 둘레를 넓혀 안 닿게 함 (spar_hub_beam.py)
def rib_poly(g):
    from shapely.geometry import Polygon, box as sb; S_ = [Polygon(np.vstack([a[:, [0, 2]], b[::-1][:, [0, 2]]])) for a, b in (wsec(110.), wsec(116.1))]
    return np.array(S_[0].intersection(S_[1]).buffer(-RB['inset']).intersection(sb(RB['x'][0], 0, RB['x'][1], 200)).simplify(.03).buffer(g, join_style=2).exterior.coords)[:-1]
def rib_net():      # 플러그 두 개, 선, 스파, 핀 자리를 뺀 진짜 판
    from shapely.geometry import Polygon, Point, box as sb; P = Polygon(rib_poly(0))
    for (x0, x1), (z0, z1) in RB['cut']: P = P.difference(sb(x0, z0, x1, z1))
    for x, z, d in RB['holes']: P = P.difference(Point(x, z).buffer(d/2, 48))
    assert P.geom_type == 'Polygon'; return P
RW = IF['root_rib']['wing']      # 배치 담당이 정한 것: 핀 둘레 2 mm 덧판, 윗변 올림, 창 모서리 둥글림
def rib_up(g):      # rib_poly 의 윗변을 top.x 에서만 up 만큼 올림 (rib_doubler.py 와 같은 모양)
    from shapely.geometry import Polygon, box as sb; P = Polygon(rib_poly(0)); K = sb(RW['top']['x'][0], 75, RW['top']['x'][1], 100)
    P = P.union(P.intersection(K).buffer(RW['top']['up']).intersection(K)).buffer(0); assert P.geom_type == 'Polygon'; return P.buffer(g, join_style=2).simplify(.01)
def rib_real():      # 자를 판: 윗변을 올리고 플러그 창 모서리를 둥글림
    from shapely.geometry import Point, box as sb; P, r = rib_up(0), RW['win_r']
    for (x0, x1), (z0, z1) in RB['cut']: P = P.difference(sb(x0, z0, x1, z1).buffer(-r).buffer(r, 12))
    for x, z, d in RB['holes']: P = P.difference(Point(x, z).buffer(d/2, 48))
    assert P.geom_type == 'Polygon'; return P
def rib_dbl():      # 핀 둘레 덧판
    from shapely.geometry import Point, box as sb; P = rib_up(0).buffer(-RW['doubler']['inset']).intersection(sb(RW['doubler']['x'][0], 0, RW['doubler']['x'][1], 200)); x, z, d = next(q for q in RB['holes'] if q[0] == PX)
    P = P.difference(Point(x, z).buffer(d/2, 48)); assert P.geom_type == 'Polygon'; return P
def dow(P, yc): return [Ly(x, z, yc-W['dowel_L']/2-.5, yc+W['dowel_L']/2+.5, W['dowel_D']+F['pin4']) for x, z in P]
def dmod(P, y0, y1, n): return [(f'dow{n}{k}', My(x, z, y0, y1, 9.), 'ring') for k, (x, z) in enumerate(P)]
def wires(y0, y1, right, first): # 선 통로 (OCC)
    o = L.path(ypts(wr['wq1']['P'], y0, y1), 11.)+L.path(ypts(wr['es1']['P'], y0, y1), 6.6)+L.path(ypts(W['ail'], y0, y1) if not first else [np.array(q, float) for q in W['ail'][:7]], W['ail_d'][0 if first else 1])
    if right: o += L.path(ypts([[190.6, 105, 84.4]]+wr['tu']['P'][4:8], y0, y1), 7.)
    return o
def c1():
    O = loft(Y1); bx = lambda q: L.box((q[0][0], 100, q[1][0]), (q[0][1], q[2], q[1][1])); rp = np.array(rib_up(W['rib_gap']).exterior.coords)[:-1]
    base = [Ly(SX, SZ, 100, 160, 20+F['slide']), Ly(SX, SZ, SR0, 160, 20+F['slide']+SRd), Ly(PX, PZ, 100, PE, PB), L.cyl((PX, LY, PZ), (PX, LY, 99), LD), L.prism([(x, 100, z) for x, z in rp], (0, W['rib_floor']-100, 0)), bx(W['xt60']), bx(W['mpx'])]+dow(W['dow155'], 155.)
    mods = [('rib', box((100, 116, 40), (400, W['rib_floor']+W['rib_floor_t'], 100)), 'solid'), ('face155', box((0, 155-F5, 0), (400, 155, 200)), 'solid'), ('spar', My(SX, SZ, 116, 155, 26.5), 'wall3'), ('sparF', My(SX, SZ, 116, 120, 25.4), 'solid'), ('sparE', My(SX, SZ, 151, 155, 26.), 'solid'), ('pin', My(PX, PZ, 116, 119, PB+4.6), 'solid'), ('lock', cyl((PX, LY, PZ+PB/2-3), (PX, LY, 99), 12.), 'solid'), ('rim', box((0, 152, 0), (400, 155, 200)), 'wall3'), ('top', box((0, 110, 0), (400, 113, 200)), 'wall3')]+dmod(W['dow155'], 141.5, 155, 'a')
    for s in 'RL':
        b = L.cut(O, *base, *wires(100, 156, s == 'R', True))
        for n, a in (('F', L.box((0, 90, 0), (XS, 170, 200))), ('A', L.box((XS, 90, 0), (500, 170, 200)))):
            q = L.one(L.common(b, a), 5); assert L.valid(q); emit(f'C1{n}_{s}', q, mods, s, 'y')
def c2():
    O = loft(Y2); e0, e1 = osp(W['ospar_y']), osp(360.); d = (e1-e0)/np.linalg.norm(e1-e0)
    base = [Ly(SX, SZ, 150, 360, 20+F['slide']), Ly(SX, SZ, 150, SR1, 20+F['slide']+SRd), L.cyl(e0, e1, 16+F['glue'])]+dow(W['dow155'], 155.)+dow(W['dow355'], 355.)
    mods = [('rim', box((0, 155, 0), (400, 158, 200)), 'wall3'), ('rimT', box((0, 352, 0), (400, 355, 200)), 'wall3'), ('face355', box((0, 355-W['face'], 0), (400, 355, 200)), 'solid'), ('face155', box((0, 155, 0), (400, 155+F5, 200)), 'solid'), ('sparW', My(SX, SZ, *W['spar_wall4'], 24.), 'wall4'), ('sparA', My(SX, SZ, 155, 160, 26.), 'solid'), ('sparB', My(SX, SZ, 299, 321, 24.6), 'solid'), ('sparC', My(SX, SZ, 345, 355, 24.6), 'solid'), ('osB', cyl(osp(299.4), osp(321), 22.4), 'solid'), ('osC', cyl(osp(343), osp(355), 22.4), 'solid'), ('ow', box((SX+8, 298, SZ-6), (osp(310)[0], 322, SZ+6)), 'solid'), ('owC', box((SX+8, 343, SZ-6), (osp(350)[0], 355, SZ+6)), 'solid')]+dmod(W['dow155'], 155, 168.5, 'a')+dmod(W['dow355'], 341.5, 355, 'b')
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
def rib():      # 날개 리브 (y 115) 와 몸통 리브 (y 105, 자리만 잡음: 핀 둘레를 비우려고 x 274 에서 끝냄)
    from make_motor import dxf; from shapely.geometry import Polygon; import shapely; o = {}
    P = rib_real(); D_ = rib_dbl(); B = Polygon(IF['root_rib']['outline']).intersection(shapely.box(0, 0, RB['body_x_end'], 200))
    for x, z, d in ((SX, SZ, 20.4),): B = B.difference(shapely.Point(x, z).buffer(d/2, 48))
    for n, q, H_ in (('WING_RIB_carbon2', P, RB['holes']), ('WING_RIB_DOUBLER_carbon2', D_, [q for q in RB['holes'] if q[0] == PX]), ('BODY_RIB_carbon2', B, [(SX, SZ, 20.4)])):
        out = np.array(q.exterior.coords)[:-1]; sq = [np.array(r.coords)[:-1] for r in q.interiors if all(np.hypot(r.centroid.x-x, r.centroid.y-z) > 1 for x, z, d in H_)]; assert len(H_)+len(sq) == len(q.interiors)
        s = L.cut(L.prism([(x, 0, z) for x, z in out], (0, W['rib_t'], 0)), *[L.cyl((x, -1, z), (x, 5, z), d) for x, z, d in H_], *[L.prism([(x, -1, z) for x, z in c], (0, 6, 0)) for c in sq]); assert L.valid(s); write_step(s, n); dxf([tuple(map(float, c)) for c in out], H_, HERE/f'step/{n}.dxf', [[tuple(map(float, c)) for c in r] for r in sq])
        x0, z0, x1, z1 = q.bounds; X, Z = np.meshgrid(np.arange(x0, x1, .25), np.arange(z0, z1, .25)); k = shapely.contains_xy(q, X, Z); r2 = (X[k]-X[k].mean())**2+(Z[k]-Z[k].mean())**2
        o[n] = dict(g=L.vol(s)*1.55e-3, mesh=arr(brep(s)), area=float(q.area), J=float(r2.sum()/16), r=float(r2.max()**.5), size=[round(x1-x0, 1), round(z1-z0, 1)]); print(n, {k_: v for k_, v in o[n].items() if k_ != 'mesh'})
    pickle.dump(o, open(HERE/'out/rib.pkl', 'wb')); json.dump({n: {k_: v for k_, v in q.items() if k_ != 'mesh'} for n, q in o.items()}, open(HERE/'out/rib.json', 'w'), indent=1)
if __name__ == '__main__': dict(C1=c1, C2=c2, RIB=rib)[sys.argv[1]]()
