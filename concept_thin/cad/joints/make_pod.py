"""C6 V 꼬리 가운데 블록: 가운데 면 (y 0) 에서 좌우로 갈라 각각 갈린 면을 바닥에 놓고 뽑음 (서포트 없음, 관을 조개처럼 감쌈). python make_pod.py"""
from jcom import *; import math
P, F = C['pod'], C['fit']; T = {k: IF['vtail'][k] for k in ('G', 'xr', 'cr', 'xt', 'ct', 'b', 'z', 'inc')}; g, i = math.radians(T['G']), math.radians(T['inc'])
_R = np.array([[1, 0, 0], [0, math.sin(g), math.cos(g)], [0, -math.cos(g), math.sin(g)]]); _Ry = np.array([[math.cos(i), 0, math.sin(i)], [0, 1, 0], [-math.sin(i), 0, math.cos(i)]]); PV = np.array(IF['vtail']['pivot']); TM = np.c_[_Ry@_R, _Ry@(np.array([0, 0, T['z']])-PV)+PV]      # cad/wingtail 과 같은 식: (앞뒤, 아랫면 쪽, 판 길이) -> 비행기
pan = lambda x, v, w: TM[:, :3]@np.array([x, v, w], float)+TM[:, 3]
X0 = P['profile'][0][0]; X1 = P['x_tube_end']; ax = lambda x: np.array([x, 0., G.tube_z(x)]); clamp = IF['vtail']['clamp']; pin = clamp['pin']; sx = clamp['center'][0]
def screw(t, w=clamp['w']): return pan(T_x, t, w)      # t + = 아래 (바깥) 쪽
T_x = 910.
def bump(p):      # V 판 봉 소켓 입구 위아래 살을 mouth_up 만큼 두껍게. 이음 면 (w 48) 의 턱은 바람 방향과 나란함
    q = (np.asarray(p, float)-TM[:, 3])@TM[:, :3]; a = np.clip(np.abs(q[:, 0]-T_x)/P['mouth_x'], 0, 1); s = np.clip((q[:, 2]-28)/12, 0, 1); return P['mouth_up']*np.cos(np.pi/2*a)**2*s*s*(3-2*s)
def build():
    v, t, _ = G.mesh(lambda p: J.f_pod(p, T)-bump(p), (X0-3, -6, 26), (1037, 53, 100), P['h'], proj=4); O = man(v, t); K = m3.Manifold.cube([800, 400, 348.]).translate([500, -200, -300]).transform(TM); O = O^K; print('겉', O.num_tri(), flush=True)
    rod = [pan(T_x, 0, w) for w in P['rod_w']]; pinp = [pan(pin['x'], 0, w) for w in (pin['w'][0]-.6, 48.5)]
    wire = [np.array(q, float) for q in P['wire']]+[pan(P['wire_panel_x'], -.7, w) for w in (40, 49)]; wire[0][2] = G.tube_z(888)
    ht, hi = P['screw_head_t'], P['insert_t']
    cuts = [cyl(ax(X0-6), ax(X1+.3), 28+F['glue']), cyl(rod[0], rod[1], P['rod_D']+F['slide']), cyl(*pinp, pin['D']+F['pin4']), path(wire, P['wire_d']),
            cyl(screw(ht+.01), screw(-12), F['m3']), cyl(screw(ht), screw(P['head_t_out']+3), F['head']), cyl(screw(hi), screw(-18), F['insert']),
            cyl((P['tube_screw_x'], 0, G.tube_z(P['tube_screw_x'])), (P['tube_screw_x'], 30, G.tube_z(P['tube_screw_x'])), 2.7), cyl((P['tube_screw_x'], 16.6, G.tube_z(P['tube_screw_x'])), (P['tube_screw_x'], 30, G.tube_z(P['tube_screw_x'])), F['head'])]
    cuts += [cyl((x, -1, z), (x, P['dowel_half']+.4, z), P['dowel_D']+F['pin4']) for x, z in P['dowels']]
    s0, s1 = (np.array(q, float) for q in P['skid']['ax']); cuts.append(cyl(s0, s1, P['skid']['D']+F['glue']))      # 꼬리 미끄럼 관 (가운데 하나, 갈린 면 사이에 물림)
    e_ = [w_ for w_ in np.linspace(0, 1, 400) if (ball(s0+(s1-s0)*w_, .2)^O).volume() > 0]; print('미끄럼 봉 물림 mm', round(max(e_)*np.linalg.norm(s1-s0), 1), flush=True)
    H = O^box((700, 0, 0), (1200, 100, 150)); R = one(H-add(*cuts))
    e = (s1-s0)/np.linalg.norm(s1-s0); f = np.array([e[2], 0, -e[0]])*13; web = m3.Manifold.hull_points([tuple(s0+e*a+f*b+np.array([0, y, 0])) for a in (-4, 26) for b in (-1, 1) for y in (0, 1.2)])      # 미끄럼 관 힘을 위아래 껍질로 보내는 판 (갈린 면 1.2, 두 쪽 2.4)
    mods = [('skweb', web, 'solid'), ('skid', cyl(s0-(s1-s0)/np.linalg.norm(s1-s0)*1.2, s0+(s1-s0)*.5, P['skid']['D']+3.6), 'solid'), ('tubeA', cyl(ax(X0-1), ax(X0+7), 28+F['glue']+3), 'solid'), ('tubeB', cyl(ax(X1-10), ax(X1+.9), 28+F['glue']+3), 'solid'), ('tscrew', cyl((P['tube_screw_x'], 12, G.tube_z(P['tube_screw_x'])), (P['tube_screw_x'], 20, G.tube_z(P['tube_screw_x'])), 10), 'solid'), ('rod', cyl(pan(T_x, 0, 3.5), pan(T_x, 0, 50), P['rod_D']+F['slide']+5), 'half'), ('rodA', cyl(pan(T_x, 0, 3.5), pan(T_x, 0, 13), 17.4), 'solid'), ('rodB', cyl(pan(T_x, 0, P['mouth_w']), pan(T_x, 0, 50), P['mouth_D']), 'solid'), ('pin', cyl(pan(pin['x'], 0, pin['w'][0]-3), pan(pin['x'], 0, 50), 4.3+3.8), 'solid'), ('screw', cyl(screw(18), screw(-18), 8.8), 'solid'), ('root', box((800, 0, 0), (1100, 100, 150))^cyl(pan(T_x, 0, 44), pan(T_x, 0, 49), 300), 'mid'), ('nose', box((X0-1, 0, 20), (X0+3, 40, 90)), 'solid')]+[(f'dow{k}', cyl((x, 0, z), (x, P['dowel_half']+1.4, z), 7.6), 'solid') for k, (x, z) in enumerate(P['dowels'])]
    return R, mods
if __name__ == '__main__':
    R, mods = build(); L_ = mir(R); up = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0.]]); dn = np.array([[1, 0, 0], [0, 0, 1], [0, -1, 0.]])
    sk = [np.array(q, float) for q in P['skid']['ax']]; ref = dict(skid=cyl(*sk, P['skid']['D'])-cyl(sk[0]-(sk[1]-sk[0]), sk[1]+(sk[1]-sk[0]), P['skid']['d']), rod_R=cyl(pan(T_x, 0, 6), pan(T_x, 0, 239), 10), pin_R=cyl(pan(880, 0, 28), pan(880, 0, 60), 4), tube=cyl(ax(222), ax(X1), 28)-cyl(ax(221), ax(X1+1), 26), screw_R=add(cyl(screw(P['screw_head_t']), screw(P['screw_head_t']-20), 3), cyl(screw(P['screw_head_t']), screw(P['screw_head_t']+3), 5.5)), driver_R=cyl(screw(P['screw_head_t']+3.1), screw(150), 5.0))
    m2 = dict(ref={k: arr(q) for k, q in ref.items()}, TM=TM)
    save('C6_R', R, up, mods, steptol=.05, **m2); save('C6_L', L_, dn, [(n, mir(q), c) for n, q, c in mods], steptol=.05)
