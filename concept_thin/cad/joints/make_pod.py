"""C6 V 꼬리 가운데 블록: 가운데 면 (y 0) 에서 좌우로 갈라 각각 갈린 면을 바닥에 놓고 뽑음 (서포트 없음, 관을 조개처럼 감쌈). python make_pod.py"""
from jcom import *; import math, json, shapely.affinity
P, F = C['pod'], C['fit']; T = {k: IF['vtail'][k] for k in ('G', 'xr', 'cr', 'xt', 'ct', 'b', 'z', 'inc')}; g, i = math.radians(T['G']), math.radians(T['inc'])
_R = np.array([[1, 0, 0], [0, math.sin(g), math.cos(g)], [0, -math.cos(g), math.sin(g)]]); _Ry = np.array([[math.cos(i), 0, math.sin(i)], [0, 1, 0], [-math.sin(i), 0, math.cos(i)]]); PV = np.array(IF['vtail']['pivot']); TM = np.c_[_Ry@_R, _Ry@(np.array([0, 0, T['z']])-PV)+PV]      # cad/wingtail 과 같은 식: (앞뒤, 아랫면 쪽, 판 길이) -> 비행기
pan = lambda x, v, w: TM[:, :3]@np.array([x, v, w], float)+TM[:, 3]
X0 = P['profile'][0][0]; X1 = P['x_tube_end']; ax = lambda x: np.array([x, 0., G.tube_z(x)]); clamp = IF['vtail']['clamp']; pin = clamp['pin']; sx = clamp['center'][0]
def screw(t, w=clamp['w']): return pan(T_x, t, w)      # t + = 아래 (바깥) 쪽
T_x = 910.
def bump(p):      # V 판 봉 소켓 입구 위아래 살을 mouth_up 만큼 두껍게. 이음 면 (w 48) 의 턱은 바람 방향과 나란함
    q = (np.asarray(p, float)-TM[:, 3])@TM[:, :3]; a = np.clip(np.abs(q[:, 0]-T_x)/P['mouth_x'], 0, 1); s = np.clip((q[:, 2]-28)/12, 0, 1); return P['mouth_up']*np.cos(np.pi/2*a)**2*s*s*(3-2*s)
def pbox(x0, x1, v0, v1, w0, w1): return m3.Manifold.cube([x1-x0, v1-v0, w1-w0]).translate([T_x+x0, v0, w0]).transform(TM)      # V 판 좌표 상자
def gus(fr=False):      # 카본 V 판 (가셋) 자리: 봉 앞뒤에 한 장씩, 위에서 끼움. 아래 선 = 봉 축에서 아래로 low (소켓 아랫살 속), 가운데는 전선 구멍 위. fr = 앞 판: 꼬리관 뒤 고리 (반지름 ring) 를 덮도록 아래로 둥글게 내려옴 (전선 구멍 있음)
    g_ = P['gusset']; a, b = pan(T_x, g_['low'], 0)[1:], pan(T_x, g_['low'], g_['w1'])[1:]; k = (b[1]-a[1])/(b[0]-a[0]); y0 = (g_['z0']-a[1])/k+a[0]; q = np.array([(0, g_['z0']), (y0, g_['z0']), tuple(b), (b[0], 110), (0, 110)])
    if not fr: return q
    from shapely.geometry import Polygon, Point, box as bx; zc = G.tube_z(T_x-g_['x0']); u = Polygon(q).union(Point(0, zc).buffer(g_['front_r'], 48)).union(bx(0, zc, g_['front_r'], g_['z0']+6)) & bx(0, 0, 100, 200); return np.array(u.exterior.coords[:-1])[::1 if u.exterior.is_ccw else -1]
def slab(x, t, poly): return m3.CrossSection([poly]).extrude(t).transform(np.array([[0, 0, 1, x], [1, 0, 0, 0], [0, 1, 0, 0.]]))
def slots():
    g_ = P['gusset']; x0 = pan(T_x, 0, 20)[0]; return [slab(x0+q, g_['slot'], gus(q < 0)) for q in (g_['x0'], -g_['x0']-g_['slot'])]
def plate(O):      # 가셋 판 겉선 = 홈보다 0.1 작고 겉면보다 0.3 낮음. 앞 (FRONT, 전선 구멍 있음) / 뒤 (REAR) -> DXF
    from make_motor import dxf; from shapely.geometry import Polygon, Point; import shapely; g_ = P['gusset']; x0 = pan(T_x, 0, 20)[0]; res = []
    for nm, q0, fr in (('FRONT', -g_['x0']-g_['slot'], True), ('REAR', g_['x0'], False)):
        S = None
        for x in (x0+q0, x0+q0+g_['slot']): q = O.transform(np.array([[0, 1, 0, 0], [0, 0, 1, 0], [1, 0, 0, 0.]])).slice(x).to_polygons(); q = max((Polygon(c) for c in q), key=lambda a: a.area); S = q if S is None else S & q
        S = S & shapely.box(-.01, 0, 100, 200); S = shapely.union_all([S, shapely.affinity.scale(S, -1, 1, origin=(0, 0))]); a = Polygon(gus(fr)); a = shapely.union_all([a, shapely.affinity.scale(a, -1, 1, origin=(0, 0)), shapely.box(-1, a.bounds[1], 1, 109)]).buffer(-.1, join_style=2); K = a & S.buffer(-.3)
        if fr: K = K-Point(0, wire_z(x0+q0)).buffer(P['wire_d']/2+.4, 48)
        K = K.simplify(.03); K = max(getattr(K, 'geoms', [K]), key=lambda q: q.area); n = f'TAIL_GUSSET_{nm}_carbon1'; dxf([tuple(map(float, c)) for c in K.exterior.coords[:-1]], [(0., float(wire_z(x0+q0)), float(P['wire_d']+.8))] if fr else [], HERE/f'step/{n}.dxf'); o = dict(name=n, count=1, area=round(K.area, 1), g_each=round(K.area*g_['t']*1.55e-3, 2), size=[round(float(K.bounds[2]-K.bounds[0]), 1), round(float(K.bounds[3]-K.bounds[1]), 1)], x=round(float(x0+q0+g_['slot']/2), 1), z=round(float(K.centroid.y), 1)); res.append(o); print(o, flush=True)
    s_ = P['sleeve']; L_ = s_['w'][1]-s_['w'][0]; res.append(dict(name='V 봉 덧관 카본', count=2, L=L_, g_each=round(math.pi/4*(s_['D']**2-s_['d']**2)*L_*1.55e-3, 2))); print(res[-1]); (HERE/'out/gusset.json').write_text(json.dumps(res, ensure_ascii=False), encoding='utf8')
def wire_z(x): w = np.array(P['wire'], float); return float(np.interp(x, w[:, 0], w[:, 2]))
def build():
    v, t, _ = G.mesh(lambda p: J.f_pod(p, T)-bump(p), (X0-3, -6, 26), (1037, 53, 100), P['h'], proj=4); O = man(v, t); K = m3.Manifold.cube([800, 400, 348.]).translate([500, -200, -300]).transform(TM); O = O^K; print('겉', O.num_tri(), flush=True)
    plate(O); rod = [pan(T_x, 0, w) for w in P['rod_w']]; pinp = [pan(pin['x'], 0, w) for w in (pin['w'][0]-.6, 48.5)]
    wire = [np.array(q, float) for q in P['wire']]+[pan(P['wire_panel_x'], -.7, w) for w in (40, 49)]; wire[0][2] = G.tube_z(888)
    ht, hi = P['screw_head_t'], P['insert_t']
    cuts = [cyl(ax(X0-6), ax(X1+.3), 28+F['glue']), cyl(rod[0], rod[1], P['sleeve']['D']+F['glue']), cyl(*pinp, pin['D']+F['pin4']), path(wire, P['wire_d']),
            cyl(screw(ht+.01), screw(-12), F['m3']), cyl(screw(ht), screw(P['head_t_out']+3), F['head']), cyl(screw(hi), screw(-18), F['insert']),
            cyl((P['tube_screw_x'], 0, G.tube_z(P['tube_screw_x'])), (P['tube_screw_x'], 30, G.tube_z(P['tube_screw_x'])), 2.7), cyl((P['tube_screw_x'], 16.6, G.tube_z(P['tube_screw_x'])), (P['tube_screw_x'], 30, G.tube_z(P['tube_screw_x'])), F['head'])]
    cuts += slots(); cuts += [cyl((x, -1, z), (x, P['dowel_half']+.4, z), P['dowel_D']+F['pin4']) for x, z in P['dowels']]
    s0, s1 = (np.array(q, float) for q in P['skid']['ax']); cuts.append(cyl(s0, s1, P['skid']['D']+F['glue']))      # 꼬리 미끄럼 관 (가운데 하나, 갈린 면 사이에 물림)
    e_ = [w_ for w_ in np.linspace(0, 1, 400) if (ball(s0+(s1-s0)*w_, .2)^O).volume() > 0]; print('미끄럼 봉 물림 mm', round(max(e_)*np.linalg.norm(s1-s0), 1), flush=True)
    H = O^box((700, 0, 0), (1200, 100, 150)); R = one(H-add(*cuts))
    e = (s1-s0)/np.linalg.norm(s1-s0); f = np.array([e[2], 0, -e[0]])*13; web = m3.Manifold.hull_points([tuple(s0+e*a+f*b+np.array([0, y, 0])) for a in (-4, 26) for b in (-1, 1) for y in (0, 1.2)])      # 미끄럼 관 힘을 위아래 껍질로 보내는 판 (갈린 면 1.2, 두 쪽 2.4)
    mods = [('skweb', web, 'solid'), ('skid', cyl(s0-(s1-s0)/np.linalg.norm(s1-s0)*1.2, s0+(s1-s0)*.5, P['skid']['D']+3.6), 'solid'), ('tubeA', cyl(ax(X0-1), ax(X0+7), 28+F['glue']+3), 'solid'), ('tubeB', cyl(ax(X1-P['gusset']['ring_L']), ax(T_x-P['gusset']['x0']-P['gusset']['slot']), 2*P['gusset']['ring'])-cyl(ax(X1+.9), ax(T_x), 2*P['gusset']['ring_in']), 'solid'), ('ringtop', box((X1+.9, -P['gusset']['top'][0], P['gusset']['top'][1]), (T_x-P['gusset']['x0']-P['gusset']['slot'], P['gusset']['top'][0], P['gusset']['top'][2]))-cyl(ax(X1), ax(T_x), 2*P['gusset']['ring_in']), 'solid'), ('tscrew', cyl((P['tube_screw_x'], 12, G.tube_z(P['tube_screw_x'])), (P['tube_screw_x'], 20, G.tube_z(P['tube_screw_x'])), 10), 'solid'), ('rodA', pbox(-P['gusset']['rodx'], P['gusset']['rodx'], -P['gusset']['rodA'][2], P['gusset']['rodA'][2], *P['gusset']['rodA'][:2]), 'solid'), ('rodB', pbox(-P['gusset']['rodx'], P['gusset']['rodx'], -P['gusset']['rodB'][2], P['gusset']['rodB'][2], *P['gusset']['rodB'][:2]), 'solid'), ('pin', cyl(pan(pin['x'], 0, pin['w'][0]-3), pan(pin['x'], 0, 50), 4.3+3.8), 'solid'), ('screw', cyl(screw(18), screw(-18), 8.8), 'solid'), ('nose', box((X0-1, 0, 20), (X0+3, 40, 90)), 'solid')]+[(f'dow{k}', cyl((x, 0, z), (x, P['dowel_half']+1.4, z), 7.6), 'solid') for k, (x, z) in enumerate(P['dowels'])]
    return R, mods
if __name__ == '__main__':
    R, mods = build(); L_ = mir(R); up = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0.]]); dn = np.array([[1, 0, 0], [0, 0, 1], [0, -1, 0.]])
    sk = [np.array(q, float) for q in P['skid']['ax']]; ref = dict(skid=cyl(*sk, P['skid']['D'])-cyl(sk[0]-(sk[1]-sk[0]), sk[1]+(sk[1]-sk[0]), P['skid']['d']), rod_R=cyl(pan(T_x, 0, 6), pan(T_x, 0, 239), 10), pin_R=cyl(pan(880, 0, 28), pan(880, 0, 60), 4), tube=cyl(ax(222), ax(X1), 28)-cyl(ax(221), ax(X1+1), 26), screw_R=add(cyl(screw(P['screw_head_t']), screw(P['screw_head_t']-20), 3), cyl(screw(P['screw_head_t']), screw(P['screw_head_t']+3), 5.5)), driver_R=cyl(screw(P['screw_head_t']+3.1), screw(150), 5.0))
    m2 = dict(ref={k: arr(q) for k, q in ref.items()}, TM=TM)
    save('C6_R', R, up, mods, steptol=.05, **m2); save('C6_L', L_, dn, [(n, mir(q), c) for n, q, c in mods], steptol=.05)
