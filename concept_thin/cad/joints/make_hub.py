"""C3 붐 허브: 겉 = geom.f_hub (날개까지 거리는 단면에서 바로 잼) 에서 ESC 배를 뺀 것 (jgeom.f_hub2) 과 날개 단면을 합침. y 391 에서 두 쪽. python make_hub.py R|L"""
import sys; from jwing import *; H, F = C['hub'], C['fit']; wr = {w['k']: w for w in IF['wires']}; BY, BZ = 391., 48.; My = lambda x, z, y0, y1, d: cyl((x, y0, z), (x, y1, z), d); D = W['dowel_D']+F['pin4']; hl = W['dowel_L']/2+.5
def field(lo, hi, h):      # 거리장을 살짝 흐려서 (표준편차 smooth mm) 허브 겉의 주름·꺾임을 없앰. 날개 자리는 흐리기 전 날개를 따로 합치므로 그대로
    from scipy.ndimage import gaussian_filter; from skimage.measure import marching_cubes
    ax = [np.arange(a, b+h, h) for a, b in zip(lo, hi)]; F = np.empty([len(a) for a in ax], np.float32); Yg, Zg = np.meshgrid(ax[1], ax[2], indexing='ij'); Yg, Zg = Yg.ravel(), Zg.ravel()
    for i, x in enumerate(ax[0]): F[i] = np.clip(J.f_hub2(np.c_[np.full(len(Yg), x), Yg, Zg]), -12, 12).reshape(F.shape[1:])
    F = gaussian_filter(F, H['smooth']/h, mode='nearest')-H['puff']; ry = np.clip(np.maximum(ax[1]-403, 363-ax[1])/8, 0, 1)**2; F += 1.6*(ry[:, None]*np.clip((ax[2]-46)/8, 0, 1)[None])[None]      # 이음면 (y 355, 411) 에서는 날개 단면만 남게
    for i, x in enumerate(ax[0]): F[i] = collar(np.c_[np.full(len(Yg), x), Yg, Zg], F[i].ravel()).reshape(F.shape[1:])
    V, T, _, _ = marching_cubes(np.pad(F, 1, constant_values=9.), 0., spacing=(h,)*3); return V-h+np.array(lo), T[:, ::-1] if trimesh.Trimesh(V, T, process=False).volume < 0 else T
def outer():
    y0, y1 = H['y']; w = brep(loft([y0-1, 373, 392, y1-.001]), .012, .06); v, t = field((J.HX[0]-3, y0-6, 26.), (J.HX[1]+3, y1+6, 93.), H['h']); s = man(v, t); print('겉 그물', s.num_tri(), flush=True); return (w+s)^box((0, y0, 0), (500, y1, 200))
def collar(p, f, k=2.):      # 덧관 (Ø28) 둘레 살이 0.46 까지 얇아지는 앞뒤 끝만 Ø30.4 로 살짝 불림 (매끈하게 합침)
    c = np.maximum(np.hypot(p[:, 1]-BY, p[:, 2]-BZ)-15.2, np.maximum(H['slot_x'][0]-39.6-p[:, 0], p[:, 0]-H['slot_x'][-1]-39.6)); h = np.clip(.5+.5*(f-c)/k, 0, 1); return np.where(np.abs(f-c) < k, f*(1-h)+c*h-.25*k*h*(1-h), np.minimum(f, c))
def slv(d, g=0.): a = H['sleeve']['L']/2+g; return [cyl((x-a, BY, BZ), (x+a, BY, BZ), d) for x in H['slot_x']]
def mouth():      # 바깥 스파 구멍의 y 411 입구를 둥글게 벌림 (반지름 +ospar_flare[0], 길이 [1], 꼴 [2]: 2 = 제곱 곡선. 1 mm 토막 원뿔로 그림): 풀이 없거나 떨어졌을 때 관이 입구 모서리 대신 더 안쪽에 넓게 기댐. 풀이 있으면 풀이 채움
    if not H.get('ospar_flare'): return []
    f, l, n = H['ospar_flare']; y1 = H['y'][1]; d = 16+F['glue']; q = np.linspace(0, 1, int(l)+1); return [cyl(osp(y1-l+a*l-.001), osp(y1-l+b*l), d+2*f*a**n, d+2*f*b**n) for a, b in zip(q[:-1], q[1:])]+[cyl(osp(y1-.01), osp(y1+9), d+2*f)]
def parts(right):
    y0, y1 = H['y']; O = outer(); e0, e1 = osp(y0-9), osp(y1+9); d5 = lambda q: [np.array(v, float) for v in q]
    (cx0, cx1), (cy0, cy1), (cz0, cz1) = H['chamber']; c = 2.; room = m3.Manifold.hull_points([(x, y, z) for x, q in ((cx0, c), (cx0+c, 0), (cx1-c, 0), (cx1, c)) for y, z in ((cy0+3, cz0+q), (cy0+3, cz1-q), (cy0, cz0+q+2), (cy0, cz1-q-2), (cy1+1, cz0+q), (cy1+1, cz1-q))])      # 땜 두 곳이 앉는 상자. 바깥 조각을 덮기 전에 열려 있음
    wires = [path(d5(H['duct']), H['duct_d']), path(d5(H['drop']), H['duct_d']), path(d5(H['sig']), 6.6), path(d5(W['ail'][8:])+[np.array([257.9, 416, 73.5])], W['ail_d'][1]), path([W['ail'][7], W['ail'][8]], W['ail_d'][1])]+([path([np.array([189.8, 340, 76.]), np.array([189.5, 405, 72.5]), np.array([189.6, 416, 72.5])], 7.)] if right else [])
    tubes = [cyl((60, BY, BZ), (400, BY, BZ), 25+F['glue']), *slv(28+F['glue'], .5), My(207, 73.5, y0-5, 382.01, 20+F['slide']), cyl((207, 382, 73.5), (207, y1+5, 73.5), 20+F['slide'], 20+F['slide']+2*H['spar_flare']*(y1+5-382)/(y1-382)), cyl(e0, e1, 16+F['glue']), *mouth()]
    dw = [My(x, q, y0-1, y0+hl, D) for x, q in W['dow355']]+[My(x, q, y1-hl, y1+1, D) for x, q in H['dow411']]+[My(x, q, BY-8.4, BY+8.4, D) for x, q in H['half_dowel']]
    air = box((60, y0+.01, 0), (400, y1-.01, 100))-O; mid = box((60, y0+4, 0), (400, y1-4, 100)); print('살 두께 (통로 → 바깥 공기) mm', [round(float((q^mid).min_gap(air, 9.)), 2) for q in wires], '상자', round(float(room.min_gap(air, 9.)), 2), '덧관 구멍', round(float((add(*slv(28+F['glue'], 0.))^mid).min_gap(air, 9.)), 2), '상자-스파', round(float(room.min_gap(tubes[-3-len(mouth())], 9.)), 2), flush=True)
    B = O-add(room, *wires, *tubes, *dw); I, Q = one(B^box((0, y0, 0), (500, BY, 200)), 5), one(B^box((0, BY, 0), (500, y1, 200)), 5)
    rg = lambda a, b, d: cyl((a, BY, BZ), (b, BY, BZ), d); mods = [('sp', My(207, 73.5, 382, 409, 27.0), 'solid'), ('os', cyl(osp(380.), e1, 22.6), 'solid'), ('neck', box((198, BY-9, 59), (216, BY+9, 66)), 'solid'), ('seam355', box((0, y0, 0), (500, y0+3, 200)), 'wall3'), ('face355', box((0, y0, 0), (500, y0+W['face'], 200)), 'solid'), ('face391', box((0, BY-.8, 0), (500, BY+.8, 200)), 'solid'), ('seam411', box((0, y1-4, 0), (500, y1, 200)), 'wall4')]+[(f'ring{k}', rg(a, b, H['ring_D'][k])+box((a, H['ring_box'][0], 0), (b, y1, H['ring_box'][1])), 'solid') for k, (a, b) in enumerate(H['rings'])]      # 고리 둘레는 겉벽까지 곧게 꽉 채움: 둥근 띠가 겉벽을 비스듬히 만나면 쐐기꼴 빈틈 (노치) 이 생김
    mods += [(f'd{k}', My(x, q, y0, y0+hl+1.5, 9.), 'ring') for k, (x, q) in enumerate(W['dow355'])]+[(f'e{k}', My(x, q, y1-hl-1.5, y1, 9.), 'ring') for k, (x, q) in enumerate(H['dow411'])]+[(f'h{k}', My(x, q, BY-10, BY+10, 9.), 'ring') for k, (x, q) in enumerate(H['half_dowel'])]
    if H.get('band411'):      # y 411 이음 풀이 굽힘을 나눠 받음: 끝 3 mm 의 겉벽 띠를 꽉 채움 (W1 쪽도 같은 띠)
        a, b = wsec(y1-1.5); p = np.vstack([a[:, [0, 2]], b[::-1][:, [0, 2]]]); q = m3.CrossSection([p]); q = q if q.area() > 0 else m3.CrossSection([p[::-1]])
        mods.append(('band411', (q.offset(1.5, m3.JoinType.Miter)-q.offset(-H['band411'], m3.JoinType.Miter)).extrude(3.).rotate([90, 0, 0]).translate([0, y1, 0]), 'solid'))
    if H.get('pad411'): xo = osp(y1)[0]; mods.append(('pad411', box((xo-H['pad411'], y1-H['pad411_t'], 0), (xo+H['pad411'], y1, 200)), 'solid'))      # 바깥 스파 둘레 끝을 겉벽까지 꽉 채움
    return I, Q, mods, dict(boom=tubes_real())
def tubes_real():      # 붐 가운데 관 + 덧관, 안쪽 옆 타원 구멍
    fx, md = C['fold']['x'], C['fold']['mid']/2; t = add(cyl((fx[0]+md, BY, BZ), (fx[1]-md, BY, BZ), 25), *slv(28))-cyl((fx[0], BY, BZ), (fx[1], BY, BZ), 23); a, b = H['slot']; return t-add(*[ellip(x, a, b, BY-20, BY) for x in H['slot_x']])      # 바깥쪽 ESC 구멍 (esc_hole) 은 이 그림 밖
def ellip(x, a, b, y0, y1): return cyl((0, y0, 0), (0, y1, 0), 1.).scale([a, 1, b]).translate([x, 0, BZ])
def jig():      # 붐 구멍 자르는 틀 두 개: 관에 씌우고 타원 창을 따라 그리고 갈아 냄 (비행기에 안 실림)
    x = H['slot_x'][0]; mk = lambda d, sz: ((cyl((x-39, BY, BZ), (x+39, BY, BZ), d+6)-cyl((x-40, BY, BZ), (x+40, BY, BZ), d+.4))^box((0, BY-30, 0), (500, BY-2, 100)))-ellip(x, *sz, BY-30, BY)
    g = add(box((0, 0, 0), (5, 12, 5.5)), box((0, 12, -4), (5, 42, 9.5)), box((0, 42, -.75), (5, 54, 6.25)))-box((-1, 37, -5), (6, 39, -2))      # 잼쇠: 5.5 끝은 들어가야, 7.0 끝 (홈 있는 쪽) 은 안 들어가야 함
    return mk(28, H['slot']), mk(25, H['esc_hole']['size']), g
def turn(m, R):      # 바닥에서 돌려 가장 작게 (240 안)
    v = arr(m)[0]@R.T; b = None
    for a in np.radians(np.arange(30, 61, 1.)):
        c, s = np.cos(a), np.sin(a); K = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]]); e = np.ptp(v@K.T, axis=0)[:2].max(); b = (e, K) if b is None or e < b[0] else b
    return b[1]@R
if __name__ == '__main__':
    if sys.argv[1] == 'JIG': [save(n, m, np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0.]]), [], steptol=.02) for n, m in zip(('JIG_slot', 'JIG_oval', 'JIG_ovalgo'), jig())]; sys.exit()
    sd = sys.argv[1]; I, Q, mods, ref = parts(sd == 'R'); UP = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0.]]); DN = np.array([[1, 0, 0], [0, 0, 1], [0, -1, 0.]])
    if sd == 'L': I, Q = mir(I), mir(Q); mods = [(a, mir(b), c) for a, b, c in mods]; ref = {k: mir(v) for k, v in ref.items()}; UP, DN = DN, UP
    save(f'C3I_{sd}', I, turn(I, DN), mods, steptol=.06, ref={k: arr(v) for k, v in ref.items()}); save(f'C3O_{sd}', Q, turn(Q, UP), mods, steptol=.06)
