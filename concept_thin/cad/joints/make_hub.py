"""C3 붐 허브: 겉 = geom.f_hub (날개까지 거리는 단면에서 바로 잼) 와 날개 단면을 합침. y 391 에서 두 쪽 + ESC 뚜껑. python make_hub.py R|L"""
import sys; from jwing import *; H, F = C['hub'], C['fit']; wr = {w['k']: w for w in IF['wires']}; BY, BZ = 391., 48.; My = lambda x, z, y0, y1, d: cyl((x, y0, z), (x, y1, z), d); D = W['dowel_D']+F['pin4']; hl = W['dowel_L']/2+.5
def field(lo, hi, h):      # 거리장을 살짝 흐려서 (표준편차 smooth mm) 허브 겉의 주름·꺾임을 없앰. 날개 자리는 흐리기 전 날개를 따로 합치므로 그대로
    from scipy.ndimage import gaussian_filter; from skimage.measure import marching_cubes
    ax = [np.arange(a, b+h, h) for a, b in zip(lo, hi)]; F = np.empty([len(a) for a in ax], np.float32); Yg, Zg = np.meshgrid(ax[1], ax[2], indexing='ij'); Yg, Zg = Yg.ravel(), Zg.ravel()
    for i, x in enumerate(ax[0]): F[i] = np.clip(J.f_hub(np.c_[np.full(len(Yg), x), Yg, Zg]), -12, 12).reshape(F.shape[1:])
    F = gaussian_filter(F, H['smooth']/h, mode='nearest')-H['puff']; ry = np.clip(np.maximum(ax[1]-403, 363-ax[1])/8, 0, 1)**2; F += 1.6*(ry[:, None]*np.clip((ax[2]-46)/8, 0, 1)[None])[None]      # 이음면 (y 355, 411) 에서는 날개 단면만 남게
    for i, x in enumerate(ax[0]): F[i] = collar(np.c_[np.full(len(Yg), x), Yg, Zg], F[i].ravel()).reshape(F.shape[1:])
    V, T, _, _ = marching_cubes(np.pad(F, 1, constant_values=9.), 0., spacing=(h,)*3); return V-h+np.array(lo), T[:, ::-1] if trimesh.Trimesh(V, T, process=False).volume < 0 else T
def outer():
    y0, y1 = H['y']; w = brep(loft([y0-1, 373, 392, y1-.001]), .012, .06); v, t = field((92, y0-6, 10.), (358.5, y1+6, 93.), H['h']); s = man(v, t); print('겉 그물', s.num_tri(), flush=True); return (w+s)^box((0, y0, 0), (500, y1, 200))
def collar(p, f, k=2.):      # 덧관 (Ø28) 둘레 살이 0.46 까지 얇아지는 앞뒤 끝만 Ø30.4 로 살짝 불림 (매끈하게 합침)
    c = np.maximum(np.hypot(p[:, 1]-BY, p[:, 2]-BZ)-15.2, np.maximum(94.4-p[:, 0], p[:, 0]-355.6)); h = np.clip(.5+.5*(f-c)/k, 0, 1); return np.where(np.abs(f-c) < k, f*(1-h)+c*h-.25*k*h*(1-h), np.minimum(f, c))
def slv(d, g=0.): a = H['sleeve']['L']/2+g; return [cyl((x-a, BY, BZ), (x+a, BY, BZ), d) for x in H['slot_x']]
def bay():      # ESC 칸. 세워 뽑을 때 천장이 되는 옆 모서리는 45도
    (x0, x1), (a, b), (z0, z1), c = H['bay_x'], H['bay_y'], H['bay_z'], 2.4; P = [(a, z0-.01), (b, z0-.01), (b, z1-c), (b-c, z1), (a+c, z1), (a, z1-c)]; m = m3.Manifold.hull_points([(x, BY+y, z) for x in (x0, x1) for y, z in P]); return m-add(*[boss(k, 0) for k in H['screws']])
def boss(k, g): x, y = k; return cyl((x, BY+y, 0), (x, BY+y, 60), 8.6+2*g)^box((x-9, BY-20, H['bay_z'][0]-.02), (x+9, BY+20, 50))
def parts(right):
    y0, y1 = H['y']; O = outer(); P = lambda k: [np.array(q, float) for q in wr[k]['P']]; zc = (H['bay_z'][0]-H['gap'], H['bay_z'][0]); hx0, hx1 = H['hatch_x']; e0, e1 = osp(y0-9), osp(y1+9); d5 = path
    wires = [path(P('wq1')[2:]+[np.array([209, 391, 27.])], 11.), path([np.array([170.5, 350, 69.])]+P('es1')[3:]+[np.array([204, 386, 29.])], 6.6), path(P('mf1')[:5], 9.), path(P('mr1')[:5], 9.), path([np.array(q, float) for q in W['ail'][8:]]+[np.array([257.9, 416, 73.5])], W['ail_d'][1]), path([W['ail'][7], W['ail'][8]], W['ail_d'][1])]+([path([np.array([189.8, 340, 76.]), np.array([189.5, 405, 72.5]), np.array([189.6, 416, 72.5])], 7.)] if right else [])
    z = H['esc_z']; ducts = [cyl((H['bay_x'][0]+3, BY, z), (86, BY, 28.5), H['inlet_d']), cyl((H['bay_x'][1]-3, BY, z), (345, BY, 20.5), H['outlet_d'])]
    tubes = [cyl((60, BY, BZ), (400, BY, BZ), 25+F['glue']), *slv(28+F['glue'], .5), My(207, 73.5, y0-5, 382.01, 20+F['slide']), cyl((207, 382, 73.5), (207, y1+5, 73.5), 20+F['slide'], 20+F['slide']+2*H['spar_flare']*(y1+5-382)/(y1-382)), cyl(e0, e1, 16+F['glue'])]
    ins = [cyl((x, BY+y, 10), (x, BY+y, H['bay_z'][0]+8), F['insert']) for x, y in H['screws']]
    low = box((hx0, y0, 0), (hx1, y1, H['bay_z'][0])); dw = [My(x, q, y0-1, y0+hl, D) for x, q in W['dow355']]+[My(x, q, y1-hl, y1+1, D) for x, q in H['dow411']]+[My(x, q, BY-8.4, BY+8.4, D) for x, q in H['half_dowel']]
    air = box((60, y0+.01, 0), (400, y1-.01, 100))-O; print('살 두께 (통로 → 바깥 공기) mm', [round(float((q^box((60, y0+4, 0), (400, y1-4, 100))).min_gap(air, 9.)), 2) for q in wires], 'ESC 칸', round(float(bay().min_gap(air, 9.)), 2), '덧관 구멍', round(float((add(*slv(28+F['glue'], 0.))^box((97, y0, 0), (353, y1, 100))).min_gap(air, 9.)), 2), flush=True)
    B = O-add(low, bay(), *wires, *ducts, *tubes, *ins, *dw)
    hat = (O^box((hx0+H['gap'], y0, 0), (hx1-H['gap'], y1, zc[0])))-add(*ducts)
    hole = [cyl((x, BY+y, 0), (x, BY+y, 40), F['m3']) for x, y in H['screws']]+[cyl((x, BY+y, 0), (x, BY+y, H['seat_z']), F['head']) for x, y in H['screws']]
    vent = [m3.Manifold.batch_hull([cyl((x, BY+y, 0), (x, BY+y, 40), 3.) for x in (cx-24, cx+24)]) for cx in H['esc_x'] for y in (-5, 0, 5)]      # ESC 바로 밑 바람 틈
    hat = one(hat-add(*hole, *vent), 5); fin = [add(*[box((x, BY+min(0, t), H['bay_z'][0]), (x+16, BY+max(0, t), H['bay_z'][0]+.5)) for x in np.arange(H['bay_x'][0]+3, H['bay_x'][1]-16, 20.)])-add(*[boss(k, .4) for k in H['screws']]) for t in (H['bay_y'][0]-.3, H['bay_y'][1]+.3)]; I, Q = one((B^box((0, y0, 0), (500, BY, 200)))+fin[0], 5), one((B^box((0, BY, 0), (500, y1, 200)))+fin[1], 5)      # fin = 칸 천장 끝을 받치는 0.5 mm 떼어 내는 살 (조립 전에 칼로 뗌)
   
    rg = lambda a, b, d: cyl((a, BY, BZ), (b, BY, BZ), d); mods = [('sp', My(207, 73.5, 382, 409, 26.8), 'solid'), ('os', cyl(osp(380.), e1, 22.6), 'solid'), ('neck', box((198, BY-9, 59), (216, BY+9, 66)), 'solid'), ('seam355', box((0, y0, 0), (500, y0+3, 200)), 'wall3'), ('face355', box((0, y0, 0), (500, y0+W['face'], 200)), 'solid'), ('face391', box((0, BY-.8, 0), (500, BY+.8, 200)), 'solid'), ('seam411', box((0, y1-4, 0), (500, y1, 200)), 'wall4')]+[(f'ring{k}', rg(a, b, H['ring_D'][k]), 'solid') for k, (a, b) in enumerate(H['rings'])]
    mods += [(f'b{k}', boss(q, .2), 'solid') for k, q in enumerate(H['screws'])]+[(f'd{k}', My(x, q, y0, y0+hl+1.5, 9.), 'ring') for k, (x, q) in enumerate(W['dow355'])]+[(f'e{k}', My(x, q, y1-hl-1.5, y1, 9.), 'ring') for k, (x, q) in enumerate(H['dow411'])]+[(f'h{k}', My(x, q, BY-10, BY+10, 9.), 'ring') for k, (x, q) in enumerate(H['half_dowel'])]
    if H.get('band411'):      # y 411 이음 풀이 굽힘을 나눠 받음: 끝 3 mm 의 겉벽 띠를 꽉 채움 (W1 쪽도 같은 띠)
        a, b = wsec(y1-1.5); p = np.vstack([a[:, [0, 2]], b[::-1][:, [0, 2]]]); q = m3.CrossSection([p]); q = q if q.area() > 0 else m3.CrossSection([p[::-1]])
        mods.append(('band411', (q.offset(1.5, m3.JoinType.Miter)-q.offset(-H['band411'], m3.JoinType.Miter)).extrude(3.).rotate([90, 0, 0]).translate([0, y1, 0]), 'solid'))
    if H.get('pad411'): xo = osp(y1)[0]; mods.append(('pad411', box((xo-H['pad411'], y1-H['pad411_t'], 0), (xo+H['pad411'], y1, 200)), 'solid'))      # 바깥 스파 둘레 끝 pad411_t 를 겉벽까지 꽉 채움. 17 x 3 은 한 칸 안전율 1.0 이라 모자람 (ospar_edge3d.py)
    ref = dict(boom=tubes_real(), esc=add(*[box((x-34, BY-12.5, z-4.35), (x+34, BY+12.5, z+4.35)) for x in H['esc_x']]), screws=add(*[add(cyl((x, BY+y, H['seat_z']), (x, BY+y, H['seat_z']+8), 3), cyl((x, BY+y, H['seat_z']-2), (x, BY+y, H['seat_z']), 5.5)) for x, y in H['screws']]))
    return I, Q, hat, mods, ref
def tubes_real():      # 붐 가운데 관 + 덧관, 안쪽 옆 타원 구멍
    fx, md = C['fold']['x'], C['fold']['mid']/2; t = add(cyl((fx[0]+md, BY, BZ), (fx[1]-md, BY, BZ), 25), *slv(28))-cyl((fx[0], BY, BZ), (fx[1], BY, BZ), 23); a, b = H['slot']; return t-add(*[ellip(x, a, b, BY-20, BY) for x in H['slot_x']])
def ellip(x, a, b, y0, y1): return cyl((0, y0, 0), (0, y1, 0), 1.).scale([a, 1, b]).translate([x, 0, BZ])
def jig():      # 구멍 자르는 틀: 덧관에 씌우고 타원 창을 따라 그리고 갈아 냄 (비행기에 안 실림)
    x = H['slot_x'][0]; o = cyl((x-39, BY, BZ), (x+39, BY, BZ), 34)-cyl((x-40, BY, BZ), (x+40, BY, BZ), 28.4); return (o^box((0, BY-30, 0), (500, BY-2, 100)))-ellip(x, *H['slot'], BY-30, BY)
def turn(m, R):      # 바닥에서 돌려 가장 작게 (240 안)
    v = arr(m)[0]@R.T; b = None
    for a in np.radians(np.arange(30, 61, 1.)):
        c, s = np.cos(a), np.sin(a); K = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]]); e = np.ptp(v@K.T, axis=0)[:2].max(); b = (e, K) if b is None or e < b[0] else b
    return b[1]@R
if __name__ == '__main__':
    if sys.argv[1] == 'JIG': save('JIG_slot', jig(), np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0.]]), [], steptol=.02); sys.exit()
    sd = sys.argv[1]; I, Q, h, mods, ref = parts(sd == 'R'); UP = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0.]]); DN = np.array([[1, 0, 0], [0, 0, 1], [0, -1, 0.]]); FL = np.array([[1, 0, 0], [0, -1, 0], [0, 0, -1.]])
    if sd == 'L': I, Q, h = mir(I), mir(Q), mir(h); mods = [(a, mir(b), c) for a, b, c in mods]; ref = {k: mir(v) for k, v in ref.items()}; UP, DN = DN, UP
    save(f'C3I_{sd}', I, turn(I, DN), mods, steptol=.06, ref={k: arr(v) for k, v in ref.items()}); save(f'C3O_{sd}', Q, turn(Q, UP), mods, steptol=.06); save(f'C3H_{sd}', h, FL, [], steptol=.06)
