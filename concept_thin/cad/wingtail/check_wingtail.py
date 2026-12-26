"""저장된 STL 과 비행기 자리 그물을 다시 읽어 검사 -> check.json. python check_wingtail.py"""
import sys, json, pathlib, pickle, datetime, math, numpy as np, trimesh, manifold3d as m3
from scipy.spatial import cKDTree
HERE = pathlib.Path(__file__).resolve().parent; sys.path[:0] = [str(HERE), str(HERE.parents[1])]
import geom as G, make_wingtail as K
C = K.C; W, T, HI = C['wing'], C['tail'], C['hinge']; D = pickle.load(open(HERE/'out/air.pkl', 'rb')); R = []
def rec(g, n, v, ok, lim=''): R.append(dict(group=g, name=n, value=v, limit=lim, ok=None if ok is None else bool(ok))); print('  ' if ok is None else 'ok' if ok else '!!', g, '|', n, '|', v, '|', lim, flush=True)
def man(q): m = m3.Manifold(m3.Mesh(np.asarray(q[0], np.float32), np.asarray(q[1], np.uint32))); assert m.status() == m3.Error.NoError, m.status(); return m
def tm(q): return trimesh.Trimesh(np.asarray(q[0]), np.asarray(q[1]), process=False)
MIR = lambda m: m.mirror([0, 1, 0])
A = {k: man(v) for k, v in D['air'].items()}; REF = {k: man(v) for k, v in D['ref'].items()}; ov = lambda a, b: round(float((a^b).volume()), 3)
# ---- 1. 저장된 STL
for f in sorted((HERE/'stl').glob('*.stl')):
    t = trimesh.load(f); e = t.extents; mm_ = man((t.vertices, t.faces)); n = len(mm_.decompose()); rec('STL', f.stem, dict(size=e.round(1).tolist(), cm3=round(t.volume/1000, 2), bodies=n, tris=len(t.faces), bed_mm2=round(float(t.area_faces[(t.triangles_center[:, 2] < .01) & (t.face_normals[:, 2] < -.99)].sum())), overhang_mm2=round(float(t.area_faces[(t.face_normals[:, 2] < -math.cos(math.radians(44))) & (t.triangles_center[:, 2] > .05)].sum()))), t.is_watertight and t.is_winding_consistent and t.volume > 0 and n == 1 and e.max() <= 240, '닫힘, 덩어리 1, 240 이하')
# ---- 2. 부품끼리, 관·봉·서보와 겹침
RR = [k for k in A if not k.endswith('_L')]
bb = {k: np.array(m.bounding_box()).reshape(2, 3) for k, m in {**A, **{'ref:'+k: v for k, v in REF.items()}}.items()}
near = lambda a, b: np.all(bb[a][0] <= bb[b][1]+.1) and np.all(bb[b][0] <= bb[a][1]+.1)
for side in 'RL':
    N = [k for k in A if (k.endswith('_'+side) or (side == 'R' and k.startswith('PITOT')))]; bad = {}
    for i, a in enumerate(N):
        for b in N[i+1:]:
            if near(a, b) and (v := ov(A[a], A[b])) > .3: bad[f'{a}+{b}'] = v
    rec('겹침', f'부품끼리 {side}', bad or 0, not bad, '0.3 mm3 이하'); bad = {}
    for k, m in REF.items():
        if k.startswith('panel_') and not k.endswith(side): continue
        if k.startswith('pitot') and side == 'L': continue
        q = m if side == 'R' else MIR(m)
        for a in N:
            if (v := ov(A[a], q)) > .3: bad[f'{k}+{a}'] = v
    rec('겹침', f'관·봉·서보·피토 ↔ 부품 {side}', bad or 0, not bad, '0.3 mm3 이하')
gapd = lambda a, b: float(a.min_gap(b, 5.))
rec('틈', '안쪽 스파 ↔ 바깥 스파', round(gapd(REF['inner_spar'], REF['outer_spar']), 2), True); rec('틈', '서보 ↔ 날개 1', round(gapd(REF['servo_w'], A['W1_R']), 2), gapd(REF['servo_w'], A['W1_R']) > .25, '> 0.25'); rec('틈', '꼬리 서보 ↔ V1', round(gapd(REF['servo_t'], A['V1_R']), 2), gapd(REF['servo_t'], A['V1_R']) > .25, '> 0.25'); rec('틈', '서보 ↔ 바깥 스파', round(gapd(REF['servo_w'], REF['outer_spar']), 2), True)
# ---- 3. 겉모양: 비틀린 기준 (geom.sec3 가 있으면 그것) 에서 가장 가까운 부품 면까지
ref_src = 'geom.sec3' if hasattr(G, 'sec3') else 'make_wingtail.wsec'; rec('겉모양', '기준', ref_src, None)
def dev(names, pts):
    t = trimesh.util.concatenate([tm(D['air'][n]) for n in names]); o = [];
    for i in range(0, len(pts), 1500): o.append(trimesh.proximity.closest_point(t, pts[i:i+1500])[1])
    return np.concatenate(o)
us = np.r_[.0043, np.linspace(.01, .995, 45)]; hu = lambda y: (y-W['ail'][0])/(W['ail'][1]-W['ail'][0])
def wref(y, s):
    q = G.sec3(y) if hasattr(G, 'sec3') else K.wsec(y); return [np.c_[[np.interp(us, G.U, k[:, i]) for i in range(3)]].T*np.array([1, s, 1]) for k in q]
for side, s in (('R', 1), ('L', -1)):
    P, I = [], []
    for y in np.linspace(411.5, 995, 70):
        if 551 < y < 644: skip = lambda u: (.40 < u) & (u < .73)
        else: skip = lambda u: u < 0
        for k, q in enumerate(wref(y, s)):
            for u, p in zip(us, q):
                hz = W['ail'][0]-2 < y < W['ail'][1]+2 and abs(u-.75) < .07; end = abs(y-W['ail'][0]) < 2 or abs(y-W['ail'][1]) < 2; pit = side == 'R' and 646 < y < 692 and u < .15
                P.append(p); I.append((y, u, k, hz or (end and u > .68), k == 1 and bool(skip(u)), pit))
    d = dev([f'W{i}_{side}' for i in (1, 2, 3)]+[f'A{i}_{side}' for i in (1, 2)]+[f'SERVO_HATCH_{side}'], np.array(P)); I = np.array(I, object); f = ~(I[:, 3].astype(bool) | I[:, 4].astype(bool) | I[:, 5].astype(bool)); j = np.argmax(np.where(f, d, 0)); rec('겉모양', f'날개 {side}: 가장 큰 어긋남 mm (경첩 틈·서보 뚜껑·피토 뺌)', dict(max=round(float(d[f].max()), 3), p99=round(float(np.percentile(d[f], 99)), 3), at=[round(float(v), 2) for v in I[j][:3]], n=int(f.sum())), d[f].max() < .1, '< 0.1'); h = I[:, 4].astype(bool); rec('겉모양', f'서보 뚜껑 자리 {side} (구멍 뺀 90 %)', round(float(np.percentile(d[h], 90)), 2), None)
    # 비틀림 실측: 자른 단면의 앞전-뒷전 선 각도 - 안 비튼 단면의 같은 각도
    t = trimesh.util.concatenate([tm(D['air'][f'W{i}_{side}']) for i in (1, 2, 3)]+[tm(D['air'][f'A{i}_{side}']) for i in (1, 2)])
    from scipy.optimize import least_squares
    for y in (411.2, 700., 995.):      # 자른 단면을 안 비튼 단면에 가장 잘 맞추는 회전각 (모든 겉면 점 사용)
        sec = t.section(plane_origin=[0, s*y, 0], plane_normal=[0, 1, 0]); from_ = [l[:, [0, 2]] for l in sec.discrete]; sg = np.concatenate([np.stack([l[:-1], l[1:]], 1) for l in from_]); q = []
        for x in np.linspace(sg[..., 0].min()+8, sg[..., 0].min()+.66*np.ptp(sg[..., 0]), 90):      # 세로줄마다 가장 위·가장 아래 = 겉면
            h = sg[(sg[:, 0, 0]-x)*(sg[:, 1, 0]-x) < 0]; z = h[:, 0, 1]+(x-h[:, 0, 0])*(h[:, 1, 1]-h[:, 0, 1])/(h[:, 1, 0]-h[:, 0, 0]); q += [[x, z.max()], [x, z.min()]]
        q = np.array(q); le0, c, tc = G.at(y); u_, l_ = G.foil(y, tc); f = np.vstack([np.c_[le0+np.interp(np.linspace(0, 48, 6000), np.arange(49), G.U)*c, 66+c*np.interp(np.linspace(0, 48, 6000), np.arange(49), v)] for v in (u_, l_)]); kd = cKDTree(f); o = K.spar(y)[[0, 2]]
        nn = np.gradient(f[:6000], axis=0), np.gradient(f[6000:], axis=0); nn = np.vstack(nn); nn = np.c_[-nn[:, 1], nn[:, 0]]/np.linalg.norm(nn, axis=1)[:, None]; v = np.zeros(3)
        for it in range(40):      # 면에 수직인 거리로 맞춤 (점 ↔ 선)
            ca, sa = math.cos(v[0]), math.sin(v[0]); X, Z = (q-o-v[1:]).T; p = np.c_[o[0]+X*ca+Z*sa, o[1]-X*sa+Z*ca]; e, i = kd.query(p); r = ((p-f[i])*nn[i]).sum(1); k = np.abs(r) <= max(.05, 3*np.median(np.abs(r))); J = np.c_[(np.c_[p[:, 1]-o[1], -(p[:, 0]-o[0])]*nn[i]).sum(1), -nn[i]]; v += np.linalg.lstsq(J[k], -r[k], rcond=None)[0]
        v = [math.degrees(v[0])]; want = 2*max(0, y-408.75)/591.25; rec('비틀림', f'{side} y {y:g}: 잰 값 / 기준 (도, + = 앞전 내려감)', [round(float(v[0]), 2), round(want, 2)], abs(v[0]-want) < .05, '±0.05')
rec('비틀림', 'y 408.75 는 조각 밖 (이음면 411). 기준식으로 0.00', round(2*max(0, 411-408.75)/591.25, 3), None); rec('비틀림', 'y 1000: 끝 4 mm 는 빗면이라 995 에서 잼. 식을 이으면', 2.0, None)
# V 판
for side, s in (('R', 1), ('L', -1)):
    P, I = [], []
    for w in np.linspace(T['joint']+.5, T['b']-5, 40):
        for q in K.tsec(w):
            for u in np.r_[.003, np.linspace(.01, .99, 40)]:
                p = np.array([np.interp(u, K.UT, q[:, i]) for i in range(3)]); hz = abs(u-T['hinge_u']) < .075; sv = q[10, 1] > 0 and 58 < w < 124 and .3 < u < .7; P.append(K.t2a(p)[0]*[1, s, 1]); I.append((hz or (w < 50 and u > .6), sv, w, u))
    d = dev([f'V{i}_{side}' for i in (1, 2)]+[f'D{i}_{side}' for i in (1, 2)]+[f'TAIL_HATCH_{side}'], np.array(P)); I = np.array(I, float); f = (I[:, 0]+I[:, 1]) == 0; j = np.argmax(np.where(f, d, 0)); rec('겉모양', f'V 판 {side} (뒷전 {T["te"]} mm 로 두껍게 한 기준)', dict(max=round(float(d[f].max()), 3), at=[round(float(v), 2) for v in I[j][2:]]), d[f].max() < .1, '< 0.1')
a_ = K.t2a([[850, 0, 0], [1010, 0, 0]]); rec('꼬리', '붙임각 (도, - = 앞전 내려감), 가운데 시위선 z', [round(math.degrees(math.atan2(a_[0, 2]-a_[1, 2], 160)), 2), a_[:, 2].round(2).tolist()], abs(math.degrees(math.atan2(a_[0, 2]-a_[1, 2], 160))+1) < .01, '-1.0')
# 붙임각을 그물에서 다시 잼: 세운 단면 (y = 일정) 의 앞전-뒷전 가운데 선, 그리고 안 기울인 기준 모양을 y 축 둘레로 돌려 가며 가장 잘 맞는 각
for side, s in (('R', 1), ('L', -1)):
    t = trimesh.util.concatenate([tm(D['air'][f'{n}_{side}']) for n in ('V1', 'V2', 'D1', 'D2')]); sg_, cg_ = math.sin(math.radians(T['G'])), math.cos(math.radians(T['G'])); pv = np.array(T['pivot'], float); q = []
    for w in (150, 230, 300):
        P = np.concatenate(K.tsec(w)); u_ = (P[:, 0]-K.tle(w)[0])/K.tle(w)[1]; P = P[(u_ > .02) & (u_ < .6)]; q.append(np.c_[P[:, 0], P[:, 1]*sg_+P[:, 2]*cg_, T['z']-P[:, 1]*cg_+P[:, 2]*sg_])      # 붙임각 0 인 기준
    q = np.vstack(q); f = lambda a: float(np.sqrt(np.mean(trimesh.proximity.closest_point(t, np.c_[pv[0]+(q[:, 0]-pv[0])*math.cos(a)+(q[:, 2]-pv[2])*math.sin(a), s*q[:, 1], pv[2]-(q[:, 0]-pv[0])*math.sin(a)+(q[:, 2]-pv[2])*math.cos(a)])[1]**2)))
    an = np.radians(np.arange(-1.6, .21, .1)); e = np.array([f(a) for a in an])**2; i = int(np.argmin(e)); k = np.polyfit(an[i-1:i+2], e[i-1:i+2], 2); fit = math.degrees(-k[1]/2/k[0]); ln = []
    for y in (100., 180., 250.):
        v = np.vstack(t.section(plane_origin=[0, s*y, 0], plane_normal=[0, 1, 0]).discrete)[:, [0, 2]]; x0, x1 = v[:, 0].min(), v[:, 0].max(); te = v[v[:, 0] > x1-.02]; tz = (te[:, 1].min()+te[:, 1].max())/2; le_ = v[np.argmin(v[:, 0])]; ln.append(round(math.degrees(math.atan2(le_[1]-tz, x1-x0)), 2))
    n0 = np.array([0, sg_, -cg_]); eff = math.degrees(math.asin(float(K.TM[:, :3]@np.array([1., 0, 0])@n0)))
    rec('꼬리', f'{side} 붙임각을 그물에서 잼: 맞춘 각 / 0도로 둘 때 어긋남 mm / 맞춘 뒤 mm', [round(fit, 2), round(math.sqrt(e[np.argmin(abs(an))]), 3), round(math.sqrt(e.min()), 3)], abs(fit+1) < .05, '-1.0 ±0.05'); rec('꼬리', f'{side} 세운 단면 (y 100 / 180 / 250) 의 앞전 끝 → 뒷전 가운데 선 각', ln, None); rec('꼬리', f'{side} 판에 수직인 방향으로 본 각 (1도 x cos G)', round(-abs(eff), 2), None)
x_, c_ = K.tle(100); h_ = K.thalf(K.UT, c_); n_ = K.yt(K.UT, T['tc'])*c_; rec('꼬리', '뒷전 두껍게 해서 NACA0010 과 달라진 양 (한 면, mm) / 시작 x/c', [round(float((h_-n_).max()), 2), round(float(K.UT[np.argmax(h_-n_ > .05)]), 2)], None)
# ---- 4. 살 두께 (안쪽으로 쏜 선)
rng = np.random.default_rng(0)
for n in RR:
    t = tm(D['air'][n]); p, fi = trimesh.sample.sample_surface(t, 6000, seed=1); nn = t.face_normals[fi]; o = p-nn*1e-3; H_ = [t.ray.intersects_location(o[i:i+400], -nn[i:i+400], multiple_hits=False) for i in range(0, len(o), 400)]; loc, ri, ti = np.vstack([h[0] for h in H_]), np.concatenate([h[1]+400*i for i, h in enumerate(H_)]), np.concatenate([h[2] for h in H_]); dd = np.linalg.norm(loc-o[ri], axis=1); k = (t.face_normals[ti]*(-nn[ri])).sum(1) > .8; dd = dd[k]; q = p[ri][k]
    lo = np.sort(dd); j = int(np.argmin(dd)); rec('살 두께', n, dict(min=round(float(lo[0]), 2), p01=round(float(np.percentile(dd, .1)), 2), under08_pct=round(100*float((dd < .8).mean()), 2), at=q[j].round(1).tolist()), np.percentile(dd, .1) > (.45 if 'HATCH' in n else .75), '0.1 % 분위 > 0.75 (서보 뚜껑은 제조사 귀 구멍 옆이라 0.45 = 벽 한 줄)')
# ---- 5. 움직임
def rot(m, p, ax, a):
    ax = ax/np.linalg.norm(ax); c, s = math.cos(a), math.sin(a); X = np.array([[0, -ax[2], ax[1]], [ax[2], 0, -ax[0]], [-ax[1], ax[0], 0]]); Q = np.eye(3)+s*X+(1-c)*X@X; return m.transform(np.c_[Q, p-Q@p]), Q
for k, fixed, mov, hn, sv in (('wing', ['W1_R', 'W2_R', 'W3_R', 'SERVO_HATCH_R'], ['A1_R', 'A2_R'], 'HORN_A_R', 'servo_w'), ('tail', ['V1_R', 'V2_R', 'TAIL_HATCH_R'], ['D1_R', 'D2_R'], 'HORN_T_R', 'servo_t')):
    M = D['move'][k]; fx = {n: A[n] for n in fixed}; out = {}; link = {}; hole = M['holes'][1]; s0, ax, dn, aft = M['shaft'], M['shaft_axis'], M['down'], M['aft']; pin0 = s0+dn*M['arm']; L0 = np.linalg.norm(hole-pin0); arm0 = man(M['arm0'])
    for a in (-30, -25, -20, -10, 0, 10, 20, 25, 30):
        v = {}
        for n in mov+[hn]:
            q = rot(A[n], M['p'], M['axis'], math.radians(a))[0]
            for g, fm in fx.items():
                if (o := ov(q, fm)) > .05: v[f'{n}+{g}'] = o
        out[a] = v or 0; Q = rot(m3.Manifold(), M['p'], M['axis'], math.radians(a))[1]; h = M['p']+Q@(hole-M['p'])
        # 서보 팔: 막대 길이가 같게 되는 각
        best = min(np.linspace(-1.2, 1.2, 4801), key=lambda b: abs(np.linalg.norm(h-(s0+M['arm']*(dn*math.cos(b)+aft*math.sin(b))))-L0)); e = s0+M['arm']*(dn*math.cos(best)+aft*math.sin(best)); am, _ = rot(arm0, s0, ax, -best if np.linalg.norm(rot(m3.Manifold(), s0, ax, best)[1]@dn-(dn*math.cos(best)+aft*math.sin(best))) > 1e-3 else best)
        d = (h-e)/np.linalg.norm(h-e); sh = ax*1.9; rod = K.mesh(K.cyl(e+sh, h+sh, 1.5), .05, .4); rod = man((rod.vertices, rod.faces)); w = {}
        for g, fm in {**fx, 'servo': REF[sv], 'aileron': rot(m3.Manifold.batch_boolean([A[n] for n in mov], m3.OpType.Add), M['p'], M['axis'], math.radians(a))[0]}.items():
            if (o := ov(am, fm)) > .05 and g != 'servo': w['팔+'+g] = o
            if (o := ov(rod, fm)) > .05: w['막대+'+g] = o
        link[a] = dict(servo_deg=round(math.degrees(best), 1), hit=w or 0)
    lim = [a for a in out if abs(a) <= 25]; rec('움직임', f'{k} 조종면 ±25도 겹침', {a: out[a] for a in out}, all(out[a] == 0 for a in lim), '±25도 까지 0'); rec('움직임', f'{k} 서보 팔·막대 (팔 {M["arm"]}, 혼 {C["horn"]["holes"][1]}, 막대 {L0:.1f} mm)', link, all(link[a]['hit'] == 0 and abs(link[a]['servo_deg']) < 58 for a in lim), '겹침 0, 서보 60도 안')
    mv = m3.Manifold.batch_boolean([A[n] for n in mov], m3.OpType.Add); fxm = m3.Manifold.batch_boolean([A[n] for n in fixed if 'HATCH' not in n], m3.OpType.Add); rec('틈', f'{k} 조종면 ↔ 고정면 (가운데)', round(gapd(mv, fxm), 2), gapd(mv, fxm) > .2, '> 0.2'); wid = []
    rec('조립', f'{k} 조종면을 뒤에서 앞으로 끼움 (봉 없이, 뒤로 0~14 mm)', (z := [ov(mv.translate((np.array(aft)*x).tolist()), fxm) for x in (0, .5, 1, 2, 3, 5, 8, 11, 14)]), max(z) < .3, '겹침 0')
# ---- 6. 조립 길
ds = K.unit(K.SB-K.SA); c = lambda a, b, d: (lambda q: man((q.vertices, q.faces)))(K.mesh(K.cyl(a, b, d), .02, .1)); al = m3.Manifold.batch_boolean([A[n] for n in ('W1_R', 'W2_R', 'W3_R')], m3.OpType.Add); add = lambda *a: m3.Manifold.batch_boolean(list(a), m3.OpType.Add)
rec('조립', '날개 1: 안쪽 스파를 따라 y 로 0~45 mm 끼움', (z := [ov(A['W1_R'].translate([0, d, 0]), REF['inner_spar']+REF['pin_411_0.6']) for d in range(0, 46, 5)]), max(z) < .3, '겹침 0'); rec('조립', '바깥 스파를 날개 1 바깥에서 축 방향으로 밀어 넣음 (늘인 관 겹침)', ov(A['W1_R'], c(K.spar(380), K.spar(1300), 16)), ov(A['W1_R'], c(K.spar(380), K.spar(1300), 16)) < .3, '0')
IF = HERE.parent/'iface.json'
if IF.exists():      # 공용 치수표와 대조
    J = json.load(open(IF, encoding='utf8')); t = {q['k']: q for q in J['tubes']}; o = t['OSPAR']; near_ = lambda a, b, e=.06: bool(np.all(np.abs(np.array(a, float)-np.array(b, float)) < e)); rec('공용표', '바깥 스파 끝점·지름', [o['a'], o['b'], o['OD']], near_(o['a'], W['spar_axis'][0]) and near_(o['b'], W['spar_axis'][1]) and o['OD'] == W['spar_D'], '같음'); i_ = t['SPAR']; rec('공용표', '안쪽 스파', [i_['b'], i_['OD']], near_(i_['b'], [W['inner']['x'], W['inner']['y1'], W['inner']['z']]) and i_['OD'] == W['inner']['D'], '같음')
    v = t['VROD']; rec('공용표', 'V 판 봉 두 끝', [v['a'], v['b']], near_(v['a'], K.t2a([T['rod']['xR'], 0, T['rod']['w0']])[0]) and near_(v['b'], K.t2a([T['rod']['xR'], 0, T['rod']['w1']])[0]), '같음'); f = J['faces']['411']; dw = json.load(open(HERE/'out/meta.json', encoding='utf8'))['pins'][-1]; rec('공용표', '뿌리 면 (y 411) Ø4 맞춤 핀 자리', [f['dowels'], dw], near_(f['dowels'][0], dw, .1), '0.1 안'); rec('공용표', 'V 판 이음 w, 기울기, 붙임각', [J['vtail']['joint_w'], J['vtail']['G'], J['vtail']['inc'], J['vtail']['pivot']], J['vtail']['joint_w'] == T['joint'] and J['vtail']['G'] == T['G'] and J['vtail']['inc'] == T['inc'] and near_([J['vtail']['pivot'][0], J['vtail']['pivot'][-1]], [T['pivot'][0], T['pivot'][2]]), '같음')
    for k, ch in (('as1', 'ch_servo'), ('tu', 'ch_pitot')):
        q, r_ = map(np.array, W[ch][:2]); m = q+(r_-q)*(411-q[1])/(r_[1]-q[1]); w_ = f['wires'].get(k); d = None if w_ is None else round(float(np.hypot(*(np.array(w_)-m)[[0, 2]])), 1); rec('공용표', f'뿌리 면 선 자리 {k}: 공용표 / 내 길 / 차이 mm', [w_, m.round(1).tolist(), d], d is not None and d < 3, '3 안')
P1 = add(REF['outer_spar'], *[v for k, v in REF.items() if k.startswith('pin_645')]); P2 = add(REF['outer_spar'], *[v for k, v in REF.items() if k.startswith('pin_820')])
rec('조립', '날개 2 를 스파 축으로 끼움 (봉 꽂힌 채)', (z := [ov(A['W2_R'].translate((ds*d).tolist()), P1) for d in range(0, 31, 3)]), max(z) < .3, '0'); rec('조립', '날개 3 을 스파 축으로 끼움', (z := [ov(A['W3_R'].translate((ds*d).tolist()), P2) for d in range(0, 31, 3)]), max(z) < .3, '0')
M = D['move']['wing']; e = M['axis']; far = M['p']+e*(math.dist([0], [0])+700); rec('조립', '에일러론 봉 Ø2 를 날개 끝에서 밀어 넣음 (늘인 봉 겹침)', ov(add(al, A['A1_R'], A['A2_R']), c(M['p']+e*6, far, 2.)), ov(add(al, A['A1_R'], A['A2_R']), c(M['p']+e*6, far, 2.)) < .1, '0')
Mt = D['move']['tail']; et = Mt['axis']; vt = add(A['V1_R'], A['V2_R'], A['D1_R'], A['D2_R']); rec('조립', '러더베이터 봉 Ø2 를 판 끝에서', ov(vt, c(Mt['p']+et*4, Mt['p']+et*500, 2.)), ov(vt, c(Mt['p']+et*4, Mt['p']+et*500, 2.)) < .1, '0')
for k, f_, h_, s_ in (('날개', 'W1_R', 'SERVO_HATCH_R', 'servo_w'), ('꼬리', 'V1_R', 'TAIL_HATCH_R', 'servo_t')):
    M = D['move']['wing' if k == '날개' else 'tail']; q = add(A[h_], REF[s_], man(M['arm0'])); z = [ov(q.translate((M['down']*d).tolist()), A[f_]) for d in (0, .5, 1, 2, 4, 7, 10, 14, 20)]; rec('조립', f'{k} 서보+뚜껑+팔을 밑에서 끼움 (0~20 mm)', z, max(z) < .3, '0'); z = [ov(REF[s_].translate((M['shaft_axis']*d).tolist()), A[h_]) for d in (0, 1, 3, 6, 12, 20)]; rec('조립', f'{k} 서보를 뚜껑 기둥 사이로 (축 방향)', z, max(z) < .3, '0')
q = add(A['PITOT_TOP'], A['PITOT_BOT']); z = [ov(q.translate([-d, 0, 0]), A['W2_R']) for d in range(0, 25, 3)]; rec('조립', '피토 꽂이를 앞에서 끼움', z, max(z) < .3, '0')
# 전선·튜브 길
def pathchk(n, pts, d, P): q = add(*[(lambda m: man((m.vertices, m.faces)))(K.mesh(s, .03, .15)) for s in K.path([np.array(p, float) for p in pts], d)]); v = ov(q, P); return v
# 서보 고정 나사 둘레 살 (기둥): 구멍 축에서 바깥으로 쏨
import walls as WL
for k, h_ in (('wing', 'SERVO_HATCH'), ('tail', 'TAIL_HATCH')):
    M = D['move'][k]; an = np.arange(-180, 180, 5)+.3; v = []
    for x, sg in ((-1.5, 1), (25., -1)):      # sg: 몸통이 있는 쪽
        q = np.array([WL.wall(h_+'_R', np.asarray(M['shaft'])+np.asarray(M['aft'])*(x-6.14)+np.asarray(M['down'])*2.5+np.asarray(M['shaft_axis'])*(z-2.6), M['shaft_axis'], np.asarray(M['aft'])*sg, np.radians(an)) for z in np.arange(-6.6, -11, -.4)]); f = np.abs(an) < 60; v.append((round(float(q[:, f].min()), 2), round(float(q[:, ~f].min()), 2)))
    rec('살 두께', f'{h_} 서보 나사 둘레 (몸통 쪽, 나머지) 앞·뒤 기둥', v, all(a > .68 and b >= 1.6 for a, b in v), '나머지 1.6 이상, 몸통 쪽 0.7 (귀 구멍이 몸통에서 1.5 mm)')
plug = math.hypot(7.8, 2.8); a, b = map(np.array, W['ch_servo']); rec('전선', f'날개 서보 플러그 (7.8×2.8, 대각 {plug:.1f}) 길 Ø{W["ch_d"]} 뿌리 → 서보 칸', pathchk('s', [a, b], plug+.2, A['W1_R']), pathchk('s', [a, b], plug+.2, A['W1_R']) < .3, '0'); al_ = add(A['W1_R'], A['W2_R'])
rec('전선', '피토 튜브 Ø4 두 줄 (8 mm 다발) 뿌리 → 피토', (z := pathchk('p', W['ch_pitot'], 8., al_)), z < .3, '0'); rec('전선', '꼬리 서보 플러그 길', (z := pathchk('t', [K.t2a(p)[0] for p in T['ch']], plug+.2, A['V1_R'])), z < .3, '0')
for n, a, b in (('바깥 스파 구멍 ↔ 서보선 길', K.cyl(K.spar(411), K.spar(645), 16.4), K.path([np.array(p) for p in W['ch_servo']], W['ch_d'])[0]), ('안쪽 스파 구멍 ↔ 피토 길', K.cyl(K.V(207, 411, 73.5), K.V(207, 451.2, 73.5), 20.4), K.path([np.array(p) for p in W['ch_pitot']], W['ch_p_d'])[0]), ('안쪽 ↔ 바깥 스파 구멍', K.cyl(K.V(207, 411, 73.5), K.V(207, 451.2, 73.5), 20.4), K.cyl(K.spar(411), K.spar(645), 16.4))): u, v = (man((q.vertices, q.faces)) for q in (K.mesh(a, .02, .1), K.mesh(b, .02, .1))); rec('살', n, round(gapd(u, v), 2), gapd(u, v) > 1., '> 1.0')
# ---- 좌우
for n in ('W3', 'A1', 'A2', 'V1', 'V2', 'D1', 'D2'): v = float((MIR(A[n+'_R'])-A[n+'_L']).volume()+(A[n+'_L']-MIR(A[n+'_R'])).volume()); rec('거울', n, round(v, 2), v < 1, '< 1 mm3')
r = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), geom_reference=ref_src, n=len(R), fail=[f"{q['group']}: {q['name']}" for q in R if q['ok'] is False], checks=R); (HERE/'check.json').write_text(json.dumps(r, ensure_ascii=False, indent=1, default=lambda v: v.item() if hasattr(v, 'item') else str(v)), encoding='utf8'); print('\n실패', len(r['fail']), r['fail'])
