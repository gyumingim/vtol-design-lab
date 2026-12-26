"""C5 꼬리관 뒤 받침 (뒤집힌 U), C7 스파 부싱 + 핀 잠금. python make_c5.py C5|C7"""
import sys; from jcom import *; F = C['fit']; ax = lambda x: np.array([x, 0., G.tube_z(x)])
def c5():
    Q = C['c5']; (x0, x1), (z0, z1), Y = Q['x'], Q['z'], Q['y']; r = 14+F['glue']/2; zc = G.tube_z(307.); slab = L.box((x0, -99, 0), (x1, 99, 200)); k = 2.
    cr = [(Y, z0), (Y, 80), (18, z1-1.5), (13, z1), (-13, z1), (-18, z1-1.5), (-Y, 80), (-Y, z0)]; s = L.prism([(x0, y, z) for y, z in cr], (x1-x0, 0, 0)); t = [L.cyl(ax(x0-9), ax(x1+9), 2*r), L.box((x0-1, -10.6, z0-20), (x1+1, 10.6, zc))]
    for m in (1, -1): t += [L.cyl((286, m*20.8, 72), (286, m*40, 72), 14.4)]+[L.cyl((x, m*(Y+1), z), (x, m*17.6, z), F['insert']) for x, z in Q['screws']]
    s = L.one(L.cut(s, *t)); assert L.valid(s); m = brep(s); mods = [('ring', cyl(ax(x0-1), ax(x1+1), 28.3+5.5), 'solid')]+[(f'boss{j}{a}', cyl((x, a*(Y+1), z), (x, a*16.6, z), 9.6), 'solid') for j, (x, z) in enumerate(Q['screws']) for a in (1, -1)]
    v, _ = arr(m); print('몸통 겉까지 최소 mm', round(float(-G.f_center(v).max()), 2)); scr = {f's{j}{a}': cyl((x, a*18.5, z), (x, a*38.5, z), 3) for j, (x, z) in enumerate(Q['screws']) for a in (1, -1)}
    save('C5', m, np.array([[0, 1, 0], [0, 0, -1], [-1, 0, 0.]]), mods, step=s, ref={k_: arr(q) for k_, q in scr.items()})
def c7():
    Q = C['c7']; y0, y1 = Q['y']; sx, sz, px, pz = 207., 73.5, 286., 72.; hz = Q['head_z']; ys = Q['screw_y']; w0, w1 = Q['web']; b = lambda x, z, d: L.cyl((x, y0, z), (x, y1, z), d)
    s = L.fuse(b(sx, sz, Q['spar_OD']), b(px, pz, Q['pin_OD']), L.prism([(sx, y0, w0), (px, y0, w0-1), (px, y0, w1-1), (sx, y0, w1)], (0, y1-y0, 0)), L.prism([(px-5, y0, pz), (px+5, y0, pz), (px+5, y0, hz-1.5), (px+3.5, y0, hz), (px-4, y0, hz), (px-5, y0, hz-1)], (0, y1-y0, 0)))      # 뒤 위 모서리 1.5 깎음 (B2 껍질)
    t = [b(sx, sz, 20+F['slide']), b(px, pz, 14+F['slide']), L.cyl((px, ys, pz), (px, ys, hz+5), F['m3'])]; t = [L.cyl((sx, y0-1, sz), (sx, y1+1, sz), 20+F['slide']), L.cyl((px, y0-1, pz), (px, y1+1, pz), 14+F['slide']), t[2]]
    for x0, x1 in ((224.5, 246.5), (249.5, 272.0)): t.append(L.prism([(x0, y0-1, w0+3.2), (x1, y0-1, w0+3.2), (x1, y0-1, w1-3.8), (x0, y0-1, w1-3.8)], (0, y1-y0-.6, 0)))      # 가벼움 홈 (리브 쪽 1.6 은 막아서 풀칠 넓이로 씀)
    s = L.one(L.cut(s, *t)); assert L.valid(s); m = brep(s); v, _ = arr(m); print('몸통 겉까지 최소 mm', round(float(-G.f_center(v).max()), 2))
    mods = [('sp', cyl((sx, y0-1, sz), (sx, y1+1, sz), 40), 'solid'), ('pn', cyl((px, y0-1, pz), (px, y1+1, pz), 40), 'solid')]; scr = add(cyl((px, ys, hz), (px, ys, hz-12), 3), cyl((px, ys, hz), (px, ys, hz+3), 5.5)); R = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0.]]); save('C7_R', m, R, mods, step=s, ref=dict(screw=arr(scr)))
    save('C7_L', mir(m), np.array([[1, 0, 0], [0, 0, 1], [0, -1, 0.]]), [(a, mir(q), c) for a, q, c in mods], step=L.mirror_y(s))
    d, h = Q['plug_D'], Q['plug_L']; p = L.cut(L.cyl((0, 0, 0), (h, 0, 0), d), L.cyl((h/2, 0, d), (h/2, 0, d/2-7.5), F['insert']), L.cyl((h/2, 0, -d), (h/2, 0, d), 2.5)); save('C7_plug', brep(p), np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0.]]), [('a', box((-1, -9, -9), (20, 9, 9)), 'solid')], step=p)
if __name__ == '__main__': dict(C5=c5, C7=c7)[sys.argv[1]]()
