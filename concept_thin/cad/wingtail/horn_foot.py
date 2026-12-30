"""혼에 겉면 발과 M2 × 8 두 개 (조종면 판은 안 바꿈). python horn_foot.py -> stl/step 의 HORN_*, out/air.pkl 의 혼, out/horn_foot.json (겹침, 움직임, 손 계산)"""
import json, math, pickle, datetime, sys, numpy as np, manifold3d as m3, make_wingtail as K
H, HI = K.HERE, K.HI; M = json.load(open(H/'out/meta.json', encoding='utf8')); D = pickle.load(open(H/'out/air.pkl', 'rb')); O = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), script='horn_foot.py', foot=K.FOOT); bad = []
man = lambda q: m3.Manifold(m3.Mesh(np.asarray(q[0], np.float32), np.asarray(q[1], np.uint32))); vf = lambda m: (np.asarray(m.vertices), np.asarray(m.faces)); ov = lambda a, b: round(float((a^b).volume()), 2)
class S: pass
def rot(m, p, ax, a):
    c, s = math.cos(a), math.sin(a); X = np.array([[0, -ax[2], ax[1]], [ax[2], 0, -ax[0]], [-ax[1], ax[0], 0]]); Q = np.eye(3)+s*X+(1-c)*X@X; return m.transform(np.c_[Q, p-Q@p]), Q
C = json.load(open(H/'check.json', encoding='utf8'))
for k, t, hn, fixed, mov, sv in (('wing', 0, 'HORN_A', ['W1_R', 'W2_R', 'SERVO_HATCH_R'], ['A1_R', 'A2_R'], 'servo_w'), ('tail', 1, 'HORN_T', ['V1_R', 'V2_R', 'TAIL_HATCH_R'], ['D1_R', 'D2_R'], 'servo_t')):
    p0, p1 = (np.array(p) for p in M[k]['hinge']); h = S(); h.F = K.Frame(p0, [1, 0, 0], p1-p0); h.R0, h.R1 = M[k]['R']; z = M[k]['horn_z']; R = h.R0+(h.R1-h.R0)*z/np.linalg.norm(p1-p0); s = K.horn(h, z, R); assert K.valid(s); TM = np.array(M['tail']['TM']) if t else None
    A = {n: man(v) for n, v in D['air'].items() if n in fixed+mov}; mv = D['move'][k]; r = O[hn] = {}
    for side in 'RL':
        a = K.move(s, TM) if t else s; a = K.mirror_y(a) if side == 'L' else a; n = f'{hn}_{side}'; base = (K.mirror_y(s) if side == 'L' else s) if t else a; X, Y, Z = h.F.X, h.F.Y, h.F.Z; Q = np.array([X, Y, Z]); My = np.diag([1, -1, 1.]); Q = My@Q@My if side == 'L' else Q; assert np.linalg.det(Q) > 0
        m = K.mesh(base); m.vertices = m.vertices@Q.T; off = -np.array([*m.bounds.mean(0)[:2], m.bounds[0][2]]); m.apply_translation(off); assert m.is_watertight; low = m.triangles_center[:, 2] < .01; r[n] = dict(size=m.extents.round(1).tolist(), g=round(m.volume*1.24e-3, 2), bed_mm2=round(float(m.area_faces[low & (m.face_normals[:, 2] < -.99)].sum())), overhang_mm2=round(float(m.area_faces[~low & (m.face_normals[:, 2] < -.7)].sum()), 1))
        if '-w' in sys.argv: m.export(H/f'stl/{n}.stl'); K.step(a, n)
        D['air'][n] = vf(K.mesh(a)); D['loc'][n] = (Q, off)
    zm = K.move(h.F.cyl((0, 0, 0), (0, 0, 1), 1), TM) if t else 0; mh = K.mesh(s); cz = np.asarray(h.F.local(mh.vertices))[:, 2]; v = mh.vertices-2*np.outer(cz-z, h.F.Z); other = K.mesh(s); other.vertices = v; other.invert(); w = lambda q: (np.asarray(q.vertices)@TM[:, :3].T+TM[:, 3] if t else np.asarray(q.vertices), np.asarray(q.faces))      # other: 발이 반대쪽 (좌우를 바꿔 끼운 때)
    for nm, q in (('제자리', man(w(mh))), ('바꿔 끼움', man(w(other)))):
        r[f'{nm} 조종면과 겹침 mm3'] = c = {n: ov(q, A[n]) for n in mov}; hit = {}; bad += [f'{hn} {nm}'] if nm == '제자리' and max(c.values()) > .1 else []
        rd = m3.Manifold.cylinder(1, 1, 1, 8); hole, s0, dn, aft, ax = (np.array(mv[i]) for i in ('shaft',)*0) if 0 else (np.array(mv['holes'][1]), np.array(mv['shaft']), np.array(mv['down']), np.array(mv['aft']), np.array(mv['shaft_axis'])); L0 = np.linalg.norm(hole-s0-dn*mv['arm']); arm0 = man(mv['arm0']); E = {}
        for g in range(-30, 31, 5):
            b, QQ = rot(q, np.array(mv['p']), np.array(mv['axis'])/np.linalg.norm(mv['axis']), math.radians(g)); hp = np.array(mv['p'])+QQ@(hole-np.array(mv['p'])); th = min(np.linspace(-1.2, 1.2, 4801), key=lambda u: abs(np.linalg.norm(hp-s0-mv['arm']*(dn*math.cos(u)+aft*math.sin(u)))-L0)); E[g] = th; e = s0+mv['arm']*(dn*math.cos(th)+aft*math.sin(th)); u = (hp-e)/np.linalg.norm(hp-e); sh = ax*1.9
            rod = K.mesh(K.cyl(e+sh, hp+sh, 1.5), .05, .4); T_ = {**{n: A[n] for n in fixed}, 'servo': man(D['ref'][sv]), 'rod': man(vf(rod))}; best = min((rot(arm0, s0, ax/np.linalg.norm(ax), x*th)[0] for x in (1, -1)), key=lambda m_: -ov(m_, m3.Manifold.sphere(1.2, 16).translate(tuple(e)))); T_['arm'] = best
            x_ = {n: ov(b, m_) for n, m_ in T_.items() if ov(b, m_) > .05 and not (n == 'rod')}; g0 = min(float(b.min_gap(m_, 5.)) for n, m_ in T_.items() if n != 'rod'); hit[g] = [x_ or 0, round(g0, 2)]
        r[f'{nm} 각도마다 [겹침, 가장 가까운 틈]'] = hit; bad += [f'{hn} {nm} {g}' for g, (a_, _) in hit.items() if a_ and abs(g) <= 25]
    ang = sorted(E); ra = {g: round(abs(E[g+5]-E[g-5])/math.radians(10), 2) for g in ang[1:-1]}; r['서보 각 / 조종면 각'] = ra; mx = max(ra.values()); T8 = 2.8*.0980665; MM = {'서보 멈춤 6 V, 가운데': 2.2*.0980665*ra[0], '서보 멈춤 8.4 V, 가운데': T8*ra[0], '서보 멈춤 8.4 V, ±25도 안에서 가장 나쁨': T8*mx, '정상 (100 km/h, 25도)': (.169, .125)[t], '감사 어림 공기힘': (.28, .16)[t]}
    cap = (2.3*.169, 2.7*.125)[t]; L_ = 11.0; r['경우'] = {n: dict(Nm=round(q, 3), 풀만=round(cap/q, 2), 나사_N=round(F := q*1e3/L_, 1), 나사뽑힘=round(math.pi*1.8*4.2*11.4/2/F, 1), 발_층사이=round(11.4/(F*2.1/(6*3.5**2/6)), 1)) for n, q in MM.items()}
O['bad'] = bad; (H/'out/horn_foot.json').write_text(json.dumps(O, ensure_ascii=False, indent=1, default=float), encoding='utf8'); print(json.dumps(O, ensure_ascii=False, default=float))
if '-w' in sys.argv: assert not bad, bad; pickle.dump(D, open(H/'out/air.pkl', 'wb'))
