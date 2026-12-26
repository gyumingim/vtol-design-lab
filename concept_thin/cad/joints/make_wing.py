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
def rib_poly(g): from shapely.geometry import Polygon; return np.array(Polygon(IF['root_rib']['outline']).buffer(g, join_style=2).exterior.coords)[:-1]
def dow(P, yc): return [Ly(x, z, yc-W['dowel_L']/2-.5, yc+W['dowel_L']/2+.5, W['dowel_D']+F['pin4']) for x, z in P]
def dmod(P, y0, y1, n): return [(f'dow{n}{k}', My(x, z, y0, y1, 9.), 'ring') for k, (x, z) in enumerate(P)]
def wires(y0, y1, right, first): # 선 통로 (OCC)
    o = L.path(ypts(wr['wq1']['P'], y0, y1), 11.)+L.path(ypts(wr['es1']['P'], y0, y1), 6.6)+L.path(ypts(W['ail'], y0, y1) if not first else [np.array(q, float) for q in W['ail'][:7]], W['ail_d'][0 if first else 1])
    if right: o += L.path(ypts([[190.6, 105, 84.4]]+wr['tu']['P'][4:8], y0, y1), 7.)
    return o
def c1():
    O = loft(Y1); bx = lambda q: L.box((q[0][0], 100, q[1][0]), (q[0][1], q[2], q[1][1])); rp = rib_poly(W['rib_gap'])
    base = [Ly(SX, SZ, 100, 160, 20+F['slide']), Ly(PX, PZ, 100, 160, 14+F['glue']), L.prism([(x, 100, z) for x, z in rp], (0, W['rib_floor']-100, 0)), bx(W['xt60']), bx(W['mpx'])]+dow(W['dow155'], 155.)
    mods = [('rib', box((190, 116, 40), (302, 117.3, 100)), 'solid'), ('spar', My(SX, SZ, 116, 155, 26.5), 'wall3'), ('sparE', My(SX, SZ, 151, 155, 25.4), 'solid'), ('pin', My(PX, PZ, 116, 155, 19.6), 'solid'), ('rim', box((0, 152, 0), (400, 155, 200)), 'wall3'), ('top', box((0, 110, 0), (400, 113, 200)), 'wall3')]+dmod(W['dow155'], 141.5, 155, 'a')
    for s in 'RL':
        b = L.cut(O, *base, *wires(100, 156, s == 'R', True))
        for n, a in (('F', L.box((0, 90, 0), (XS, 170, 200))), ('A', L.box((XS, 90, 0), (500, 170, 200)))):
            q = L.one(L.common(b, a), 5); assert L.valid(q); emit(f'C1{n}_{s}', q, mods, s, 'y')
def c2():
    O = loft(Y2); e0, e1 = osp(W['ospar_y']), osp(360.); d = (e1-e0)/np.linalg.norm(e1-e0)
    base = [Ly(SX, SZ, 150, 360, 20+F['slide']), Ly(PX, PZ, 150, W['pin_end'], 14+F['glue']), L.cyl(e0, e1, 16+F['glue'])]+dow(W['dow155'], 155.)+dow(W['dow355'], 355.)
    mods = [('rim', box((0, 155, 0), (400, 158, 200)), 'wall3'), ('rimT', box((0, 352, 0), (400, 355, 200)), 'wall3'), ('face355', box((0, 354.2, 0), (400, 355, 200)), 'solid'), ('pin', My(PX, PZ, 155, 178, 19.6), 'ring'), ('pinB', My(PX, PZ, W['pin_end']-25, W['pin_end']+2, 19.6), 'ring'), ('pinE', box((PX-1.2, 214, 40), (PX+1.2, W['pin_end']+2, 100)), 'solid'), ('sparA', My(SX, SZ, 155, 160, 25.4), 'solid'), ('sparB', My(SX, SZ, 299, 321, 24.6), 'solid'), ('sparC', My(SX, SZ, 345, 355, 24.6), 'solid'), ('osB', cyl(osp(299.4), osp(321), 22.4), 'solid'), ('osC', cyl(osp(343), osp(355), 22.4), 'solid'), ('ow', box((SX+8, 298, SZ-6), (osp(310)[0], 322, SZ+6)), 'solid'), ('owC', box((SX+8, 343, SZ-6), (osp(350)[0], 355, SZ+6)), 'solid')]+dmod(W['dow155'], 155, 168.5, 'a')+dmod(W['dow355'], 341.5, 355, 'b')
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
def rib():
    s = L.prism([(x, 0, z) for x, z in rib_poly(0)], (0, W['rib_t'], 0)); h = IF['root_rib']['holes']; s = L.cut(s, *[L.cyl((q['x'], -1, q['z']), (q['x'], 5, q['z']), q['d']) for q in h]); write_step(s, 'ROOT_RIB_carbon2')
    from make_motor import dxf; dxf([tuple(map(float, q)) for q in rib_poly(0)], [(q['x'], q['z'], q['d']) for q in h], HERE/'step/ROOT_RIB_carbon2.dxf'); g = L.vol(s)*1.55e-3; print('리브', round(g, 2), 'g x4'); pickle.dump(dict(g=g, mesh=arr(brep(s))), open(HERE/'out/rib.pkl', 'wb'))
if __name__ == '__main__': dict(C1=c1, C2=c2, RIB=rib)[sys.argv[1]]()
