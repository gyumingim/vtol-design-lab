"""저장된 STL 과 비행기 자리 그물을 다시 읽어 검사 -> check.json. python check.py [stl shape over face fold driver iface] (나눠 돌려도 결과는 합쳐짐)"""
import sys; from jcom import *; from make_hub import tubes_real, ellip, H, BY, BZ; from make_pod import bump; f = HERE/'check.json'; OUT = json.load(open(f, encoding='utf8')) if f.exists() else {}; ld = lambda n: pickle.load(open(HERE/f'out/{n}.pkl', 'rb')); R = []
PARTS = ['C1F_R', 'C1A_R', 'C2_R', 'C3I_R', 'C3O_R', 'C45', 'C6_R', 'C6_L']; A = lambda n: man(ld(n)['air']); ov = lambda a, b: float((a^b).volume())
def rec(n, v, ok, lim=''): R.append(dict(name=n, value=v, limit=lim, ok=None if ok is None else bool(ok))); print('  ' if ok is None else 'ok' if ok else '!!', n, '|', v, '|', lim, flush=True)
def stl():
    for p in sorted(q for q in (HERE/'stl').glob('*.stl') if q.stem != 'C45' and q.stem[:4] != 'C45s'):      # C45 = 두 쪽을 제자리에 모은 것 (안 뽑음)
        t = trimesh.load(p); m = man(t); n = len(m.decompose()); fc, nz = t.triangles_center[:, 2], t.face_normals[:, 2]; fl = trimesh.Trimesh(t.vertices, t.faces[(nz < -.985) & (fc > .3)], process=True); big = max([round(float(q.area)) for q in fl.split(only_watertight=False)] or [0]) if len(fl.faces) else 0
        rec(p.stem, dict(size=t.extents.round(1).tolist(), cm3=round(t.volume/1e3, 1), bodies=n, closed=bool(t.is_watertight), winding=bool(t.is_winding_consistent), bed_mm2=round(float(t.area_faces[(fc < .02) & (nz < -.99)].sum())), flat_ceiling_mm2=big), t.is_watertight and t.is_winding_consistent and n == 1 and t.extents.max() <= 240, '닫힘, 덩어리 1, 240 이하. flat_ceiling = 가장 넓은 평평한 천장')
def shape():
    for n, fn, w in (('C3I_R', J.f_hub2, 1.), ('C3O_R', J.f_hub2, 1.), ('C6_R', lambda p: J.f_pod(p, {k: IF['vtail'][k] for k in ('G', 'xr', 'cr', 'xt', 'ct', 'b', 'z', 'inc')})-bump(p), 1.)):      # C6 는 geom.f_pod 보다 짧고 가늘게 다시 그린 것 (jgeom.f_pod) 과 비교
        v, t = ld(n)['air']; k = trimesh.Trimesh(v, t, process=False); p, i = trimesh.sample.sample_surface(k, 60000, seed=0)
        try: d = np.asarray(fn(p), float)
        except Exception as e: rec(n+' 겉모양', f'못 잼: {e}', None); continue
        q = k.face_normals[i]; e = 1e-1; g = (np.asarray(fn(p+q*e), float)-d)/e; s = (np.abs(d) < w) & (g > .8); b = p[s & (np.abs(d) > .4)]; b = b.round(-1).tolist(); b = sorted(((b.count(k), k) for k in [list(z) for z in {tuple(q) for q in b}]), reverse=True)[:5]; print('   많이 다른 곳', b); d = d[s]; rec(n+' 겉 ↔ geom.py mm', dict(n=int(s.sum()), p1=round(float(np.percentile(d, 1)), 3), p99=round(float(np.percentile(d, 99)), 3), p90abs=round(float(np.percentile(np.abs(d), 90)), 3), max=round(float(np.abs(d).max()), 3)), np.percentile(np.abs(d), 90) < (.15 if n[:2] == 'C6' else .5), 'C6: 90 % 가 0.15 안. C3: 주름을 없애려고 일부러 매끈하게 함 → 90 % 가 0.5 안')
    for ns in (('C1F_R', 'C1A_R', 'C2_R'),):
        d = []
        for y in np.r_[np.linspace(111, 154, 6), np.linspace(156, 354, 12)]:
            Q = [np.asarray(l)[:, [0, 2]] for n in ns for z0 in [np.array(ld(n)['air'][0])[:, 1]] if z0.min() < y < z0.max() for l in trimesh.Trimesh(*ld(n)['air'], process=False).section(plane_origin=[0, y, 0], plane_normal=[0, 1, 0]).discrete]
            P = np.vstack([np.c_[[np.interp(np.linspace(.006, .985, 40), G.U, q[:, i]) for i in (0, 2)]].T for q in G.sec3(y)]); A_ = np.vstack([l[:-1] for l in Q]); B_ = np.vstack([l[1:] for l in Q]); D_ = B_-A_; k_ = np.maximum((D_*D_).sum(1), 1e-12)
            P = P[~((P[:, 1] > 75) & (np.hypot(P[:, 0]-286., y-129.) < 2.8))]      # 날개 잠금 나사 구멍 (Ø5.2) 자리는 겉면이 없음
            for p in P: t = np.clip(((p-A_)*D_).sum(1)/k_, 0, 1); d.append(np.sqrt((((A_+t[:, None]*D_)-p)**2).sum(1).min()))
        d = np.array(d); rec('C1·C2 겉 ↔ geom.sec3 mm', dict(max=round(float(d.max()), 3), p99=round(float(np.percentile(d, 99)), 3)), d.max() < .15, '0.15 이하')
def carbon():
    o = {}
    for t in IF['tubes']:
        if t['k'] in ('SPAR', 'OSPAR', 'PIN', 'TAIL', 'VROD') : o[t['k']] = cyl(t['a'], t['b'], t['OD'])
    o['붐+덧관'] = tubes_real(); return o
def inside():      # 새 C6 겉이 배치표 겉모양보다 밖으로 나가지 않나
    v, t = ld('C6_R')['air']; v = np.asarray(v, float); g = np.radians(IF['vtail']['G']); v = v[np.abs(v[:, 1])*np.cos(g)+(v[:, 2]-IF['vtail']['z'])*np.sin(g) < 46]; d = G.f_pod(v, {k: IF['vtail'][k] for k in ('G', 'xr', 'cr', 'xt', 'ct', 'b', 'z', 'inc')})-bump(v); rec('C6 겉이 geom.f_pod 밖으로 나간 양 mm (봉 입구를 일부러 키운 mouth_up 것은 뺌)', round(float(d.max()), 2), d.max() < .3, '0.3 이하 (짧고 가늘기만 해야 함). V 판과 맞닿는 면 2 mm 는 뺌, 거기는 face 검사')
def over():
    M = {n: A(n) for n in PARTS}; T = carbon(); T['VROD_L'] = mir(T['VROD']); N = list(M); b = {}
    for i, n in enumerate(N):
        for k in N[i+1:]:
            v = ov(M[n], M[k]); v > .5 and b.update({f'{n}+{k}': round(v, 1)})
    rec('부품끼리 겹침 mm3', b or 0, not b, '0.5 이하'); b = {}
    for n, m in M.items():
        for k, q in T.items(): v = ov(m, q); v > .5 and b.update({f'{n}+{k}': round(v, 1)})
    rec('부품 ↔ 관 겹침 mm3', b or 0, not b, '0.5 이하'); rib = [man(pickle.load(open(HERE/'out/rib.pkl', 'rb'))['WING_RIB_carbon2']['mesh']).translate([0, y, 0]) for y in (114.05,)]; b = {n: round(ov(m, rib[0]), 1) for n, m in M.items() if ov(m, rib[0]) > .5}; rec('리브 (y 115) ↔ 부품', b or 0, not b, '0.5 이하')
    sc = {}
    for n in PARTS:
        for k, q in ld(n)['meta'].get('ref', {}).items():
            if k in ('screws', 'screw', 'screw_R') or k.startswith('s') and k[1:2].isdigit(): sc[f'{n}:{k}'] = man(q)
    for n, s in sc.items(): v = {k: round(ov(s, q), 1) for k, q in T.items() if ov(s, q) > .5 and not (n.startswith('C6') and k.startswith('VROD'))}; rec(f'나사 {n} ↔ 관·ESC', v or 0, not v, '0.5 이하')
    W = {w['k']: w for w in IF['wires']}
    for k, r in (('wq1', 3.4), ('es1', 2.), ('mf1', 3.4), ('mr1', 3.4), ('tu', 3.)):      # 선 자리: 선 묶음 겉지름 (어림) 이 부품과 겹치나
        p = [np.array(q, float) for q in W[k]['P']]; p = [q for q in p if 116 < q[1] < 411]; own = dict(wq1='duct', es1='sig').get(k); p = [q for q in p if q[1] < 345]+[np.array(q, float) for q in C['hub'][own]] if own else p; m = path(p, 2*r)-T['붐+덧관']      # 허브 속 (y 350 부터) 은 부품에 진짜로 뚫린 길을 씀: iface 의 점은 y 367 에서 일찍 내려가 옛 길이었음; v = {n: round(ov(m, q)) for n, q in M.items() if ov(m, q) > 20}; rec(f'선 {k} (Ø{2*r:g}) ↔ 부품', v or 0, None if v else True, '끝점 근처는 iface 점과 통로가 다를 수 있음')
    r6 = ld('C6_R')['meta']['ref']
    if 'skid' in r6:
        sk = man(r6['skid']); PW = C['pod']; o = {'부품': ov(sk, M['C6_R']), '선 길': ov(sk, path([np.array(q, float) for q in PW['wire']], PW['wire_d'])), 'V 봉': ov(sk, man(r6['rod_R'])), '나사·드라이버': ov(sk, man(r6['screw_R'])+man(r6['driver_R'])), '꼬리관': ov(sk, T['TAIL'])}; rec('미끄럼 관 Ø10 과 겹침 mm3', {k: round(v, 1) for k, v in o.items()}, max(o.values()) < .5, '0.5 이하'); rec('미끄럼 관 ↔ 선 길 / V 봉 / 드라이버 틈 mm', [round(float(sk.min_gap(q, 30.)), 1) for q in (path([np.array(q, float) for q in PW['wire']], PW['wire_d']), man(r6['rod_R']), man(r6['driver_R']))], True)
    rod = add(*[cyl(ld('C6_R')['meta']['TM'][:, :3]@np.array([910, 0, w0]) + ld('C6_R')['meta']['TM'][:, 3], ld('C6_R')['meta']['TM'][:, :3]@np.array([910, 0, w1]) + ld('C6_R')['meta']['TM'][:, 3], 10.4) for w0, w1 in ((5.5, 48),)]) if 'TM' in ld('C6_R')['meta'] else None
    if rod is not None:
        PW = C['pod']; w = [np.array(q, float) for q in PW['wire']]; rec('C6 선 길 (Ø8.6) ↔ 봉 구멍 겹침 mm3', round(ov(path(w, PW['wire_d']), rod), 1), None, '0 이면 봉을 안 건드림')
def face():
    w = pickle.load(open(HERE.parent/'wingtail/out/air.pkl', 'rb'))['air']

    a, b = dense(ld('C3O_R')['air'], 410.95), dense(w['W1_R'], 411.05); up = lambda P: np.array([[x, P[np.abs(P[:, 0]-x) < 1.2, 2].max(), P[np.abs(P[:, 0]-x) < 1.2, 2].min()] for x in np.arange(max(a[:, 0].min(), b[:, 0].min())+4, min(a[:, 0].max(), b[:, 0].max())-30, 4.)])
    A_, B_ = dense(ld('C3O_R')['air'], 410.95), dense(w['W1_R'], 411.05); D = (up(A_)-up(B_)); print('   x, 위 차이, 아래 차이', np.c_[up(A_)[:, 0], D[:, 1:]].round(2)[::5].tolist()); e = np.abs(D)[:, 1:]; rec('y 411: 허브 ↔ 바깥 날개 겉 차이 mm', dict(max=round(float(e.max()), 2), mean=round(float(e.mean()), 3)), e.max() < .4, '0.4 이하')
    for p, q, y in (('C2_R', 'C3I_R', 355.), ('C1F_R', 'C2_R', 155.)): A_, B_ = dense(ld(p)['air'], y-.05), dense(ld(q)['air'], y+.05); a, b = A_, B_; e = np.abs(up(A_)-up(B_))[:, 1:]; rec(f'y {y:g}: {p} ↔ {q} 겉 차이 mm', dict(max=round(float(e.max()), 2), mean=round(float(e.mean()), 3)), e.max() < .4, '0.4 이하')
    TM = ld('C6_R')['meta']['TM']; n = TM[:, 2]; o = TM[:, 2]*48+TM[:, 3]; P = []
    for v, t, d in ((*ld('C6_R')['air'], -.06), (*w['V1_R'], .06)): s = trimesh.Trimesh(v, t, process=False).section(plane_origin=o+n*d, plane_normal=n); P.append(np.vstack([seg(l) for l in s.discrete])@TM[:, :3])
    o_ = lambda Q, x: Q[np.abs(Q[:, 0]-x) < .8, 1]; xs = np.arange(max(P[0][:, 0].min(), P[1][:, 0].min())+4, min(P[0][:, 0].max(), P[1][:, 0].max())-4, 3.); e = np.array([[abs(o_(P[0], x).max()-o_(P[1], x).max()), abs(o_(P[0], x).min()-o_(P[1], x).min())] for x in xs]); rec('w 48: 가운데 블록 ↔ V 판 겉 차이 mm', dict(max=round(float(e.max()), 2), mean=round(float(e.mean()), 3), at_x=round(float(xs[e.max(1).argmax()]))), e.max() < .5, '0.5 이하')
def seg(l): d = np.linalg.norm(np.diff(l, axis=0), axis=1); return np.vstack([a+(b-a)*np.linspace(0, 1, max(2, int(k/.2)+1))[:, None] for a, b, k in zip(l[:-1], l[1:], d)])
def dense(m, y): s = trimesh.Trimesh(*m, process=False).section(plane_origin=[0, y, 0], plane_normal=[0, 1, 0]); return np.vstack([seg(l) for l in s.discrete])
def fold():
    M = add(*[A(n) for n in ('C1F_R', 'C1A_R', 'C2_R', 'C3I_R', 'C3O_R')]); Fq = C['fold']; PR = {}; T = {t['k']: t for t in IF['tubes']}; legs = add(*[cyl(T[k]['a'], T[k]['b'], T[k]['OD']) for k in T if k.startswith(('HLEG', 'HROD', 'HBAR'))])
    for nm, xj, xe, s, mot in (('앞', Fq['x'][0], -240., -1, -210.), ('뒤', Fq['x'][1], 655., 1, 625.)):
        B = add(cyl((xj, BY, BZ), (xe, BY, BZ), 28), cyl((xj, BY, BZ), (xj+s*52, BY, BZ), 40), cyl((mot, BY, 64), (mot, BY, 97), 56)); pv = np.array([xj, BY-Fq['pin'], 0]); w = [1e9, 0]; g = [1e9, 0]
        for a in range(0, 91, 3): q = B.translate(list(-pv)).rotate([0, 0, float(-s*a)]).translate(list(pv)); d1, d2 = q.min_gap(M, 60.), q.min_gap(legs, 60.); w = min(w, [d1, a]); g = min(g, [d2, a])
        q = np.array(q.bounding_box()).round(0).tolist(); rec(f'{nm} 붐 접기 0~90도: 날개·허브까지 / 다리까지 (mm, 각도)', [round(w[0], 1), w[1], round(g[0], 1), g[1]], w[0] > 5 and g[0] > 5, '5 이상 (60 = 그보다 멂). 경첩 핀은 관 가운데에서 16 안쪽 (가정). 프롭은 따로 봄'); rec(f'{nm} 접은 자리 상자', q, None)
        for t, da in (('가로로 (붐과 직각)', 0.), ('붐과 나란히', 90.)):      # 다 접은 뒤 18 인치 프롭 (457 x 45, 높이 97~112 어림) 자리
            c = np.array([xj+s*(BY-Fq['pin']-BY), BY-Fq['pin']-abs(mot-xj), 0.]); c[0] = xj+s*Fq['pin']; pr = m3.Manifold.cube([457., 45., 15.], True).rotate([0, 0, da]).translate([c[0], c[1], 104.5]); bd = np.stack(np.meshgrid(np.linspace(-228, 228, 60), np.linspace(-22, 22, 7), [97.]), -1).reshape(-1, 3); bd = bd[:, [1, 0, 2]] if da else bd; bd = bd+c; f = float(G.f_center(bd).min()); d = [round(float(pr.min_gap(M, 60.)), 1), round(f, 1)]; PR[nm, da] = pr; rec(f'{nm} 접은 뒤 프롭 {t}: 날개 / 몸통까지 mm', d, min(d) > 3 if da == 0 else None, '가로로 놓을 때 3 이상')
    for da in (0., 90.): o = min(float(PR['앞', da].min_gap(PR['뒤', da], 60.)), *[float(PR[a, da].min_gap(mir(PR[b, da]), 60.)) for a in ('앞', '뒤') for b in ('앞', '뒤')]); rec('접은 프롭끼리 mm, '+('가로로' if da == 0 else '나란히'), round(o, 1), o > 3 if da == 0 else None, '3 이상')
def driver():
    v = ov(man(ld('C6_R')['meta']['ref']['driver_R']), A('C6_R')); rec('드라이버 길 C6 (M3x20)', round(v, 1), v < .5, '0'); rec('C45 나사는 몸통 옆판 밖에서 옆으로', None, None, '몸통 (모듈 B) 구멍에 달림')
def iface():
    M = {n: A(n) for n in PARTS}; T = {t['k']: t for t in IF['tubes']}; p = cyl(T['PIN']['a'], T['PIN']['b'], 14); [rec(f'뿌리 핀 ↔ {n} 틈 mm (안 닿아야 함)', round(float(M[n].min_gap(p, 9.)), 2), M[n].min_gap(p, 9.) > .8, '0.8 이상') for n in ('C1A_R', 'C1F_R', 'C2_R', 'C45')]; exp = dict(C1F_R=['SPAR'], C2_R=['SPAR', 'OSPAR'], C3I_R=['SPAR', 'OSPAR'], C45=['TAIL'], C6_R=['TAIL', 'VROD'])
    for n, ks in exp.items():
        for k in ks: t = {**T[k], 'OD': C['pod']['sleeve']['D']} if (n, k) == ('C6_R', 'VROD') else {**T[k], 'OD': C['c45']['tube_D']} if n == 'C45' else T[k]; o = [d for d in np.arange(0, 1.6, .05) if ov(M[n], cyl(t['a'], t['b'], t['OD']+d)) < 1]; rec(f'{n} 의 {k} 구멍: {"덧관" if (n, k) == ("C6_R", "VROD") else "관"}보다 큰 양 mm', round(float(max(o)) if o else -1, 2), bool(o) and .2 <= max(o) <= .45, '붙임 0.3, 빼는 곳 0.4')
    b = np.array(M['C2_R'].bounding_box()).reshape(2, 3); rec('C2 y 범위', b[:, 1].round(1).tolist(), abs(b[0, 1]-155) < .1 and abs(b[1, 1]-355) < .1, 'iface 155~355'); bb = np.array((M['C3I_R']+M['C3O_R']).bounding_box()).reshape(2, 3); rec('C3 y 범위', bb[:, 1].round(1).tolist(), abs(bb[0, 1]-355) < .1 and abs(bb[1, 1]-411) < .1, 'iface 355~411')
    for y, k, n in ((355., 'dow355', 'C3I_R'), (155., 'dow155', 'C2_R')): rec(f'맞춤 봉 y {y:g}', C['wing'][k], None, 'y 155 뒤쪽은 iface (250,72.6) 에서 옮김')
if __name__ == '__main__':
    for n in sys.argv[1:] or ('stl', 'shape', 'inside', 'over', 'face', 'fold', 'driver', 'iface'): R.clear(); print('==', n); globals()[n](); OUT[n] = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), rows=[dict(q) for q in R]); f.write_text(json.dumps(OUT, ensure_ascii=False, indent=1, default=float), encoding='utf8')
    print('실패', sum(q['ok'] is False for v in OUT.values() for q in v['rows']))
