"""부품 검사 -> check.json. python ../runjob.py 13 check.py [static|motion]
static: 한 덩어리, 크기, 겉면 차이, 겹침 (부품·카본·전장·선), 나사 길. motion: 뼈대 넣기, 조각 끼우기, 덮개·배터리 빼기."""
from body_lib import *; import keel, slice_all as SA, datetime; from scipy.spatial.transform import Rotation as Ro
P = json.load(open(HERE/'params.json', encoding='utf8')); BODY = ['B0', 'B1', 'B2', 'B3', 'CF', 'CR', 'HB', 'HA']; INNER = [n for n in ('B4', 'B5', 'E8', 'E2', 'E9', 'E4', 'E5', 'E6', 'E7') if (OUT/f'{n}.npz').exists()]; BODY = [n for n in BODY if (OUT/f'{n}.npz').exists()]
R = []
def ck(k, val, lim, ok): R.append(dict(check=k, value=val, limit=lim, ok=bool(ok))); print('OK ' if ok else '**NG**', k, val, lim, flush=True)
def bb(m): b = m.bounding_box(); return np.array(b[:3]), np.array(b[3:])
def ov(a, b):
    (l, h), (p, q) = bb(a), bb(b)
    return 0. if (np.maximum(l, p) >= np.minimum(h, q)).any() else (a^b).volume()
def where(a, b): return [np.round(bb(d)[0], 1).tolist()+np.round(bb(d)[1], 1).tolist() for d in sorted((a^b).decompose(), key=lambda d: -d.volume())[:2]]
def pbox(q): t = np.radians(q.get('tilt') or 0); c, s = np.cos(t), np.sin(t); d = np.array(q['d']); return box(-d/2, d/2).transform(np.array([[c, 0, -s, q['c'][0]], [0, 1, 0, q['c'][1]], [s, 0, c, q['c'][2]]]))
def pipe(P_, d): P_ = np.array(P_, float); return union([cyl(a, b, d, n=20) for a, b in zip(P_[:-1], P_[1:]) if np.linalg.norm(b-a) > .1]+[Manifold.sphere(d/2, 20).translate(tuple(p)) for p in P_])
def carbon():
    o = {}
    for t in IF['tubes']:
        if t['k'] in ('SPAR', 'PIN', 'TAIL', 'HBAR_F', 'HBAR_R'): m = cyl(t['a'], t['b'], t['OD']); o[t['k']] = both(m) if t['mirror'] else m
    import body as BO_; o['꼬리관 겉 덧관'] = BO_.sleeve()
    for k, m in keel.solids().items(): o[k] = both(m)
    r = IF['root_rib']; c = keel.cs(r['outline']); y = min(r['y']); c = c^CrossSection.square((78, 200)).translate((196, 0)); o['뿌리 리브'] = both(c.extrude(2).transform(np.array([[1, 0, 0, 0], [0, 0, -1, y+1], [0, 1, 0, 0]], float))); return o
def comps(): return {q['k']: pbox(q) for q in LAY['packing'] if 'c' in q and q['kind'] in ('elec', 'plug') and not q['k'].startswith(('servo', 'xt60', 'mpx'))}
LEG = [n for n in ('B7F', 'B7R', 'B9F', 'B9R') if (OUT/f'{n}.npz').exists()]
def leg(n): m = load(n); return m if n[:2] == 'B7' else both(m)
def feet(): import legparts as LG; return {f'L 발 {x:g}': both(LG.alfoot(x)) for x in LG.FEET}      # 알루미늄 L 발 (2026-12-31, B8 블록 대신)
def nylon():      # 안장 볼트 M4×16, 머리 Ø7 × 3 (산 치수)
    import legparts as LG; return {f'안장 볼트 {x:g}': both(cyl(LG.bax(x, LG.seatw(x)), LG.bax(x, LG.seatw(x)+LG.BO['len']), 4.)+cyl(LG.bax(x, LG.seatw(x)-3.), LG.bax(x, LG.seatw(x)), 7.)) for x in LG.FEET}
def cparts(): return {n: load('ref_'+n) for n in ('C45',)}
WD = {r['k']: 2*r['r'] for r in LAY['packing_info']['routes']}
def wires(): return {w['k']: pipe([p for p in w['P']], WD.get(w['k'], w['channel_d'])) for w in IF['wires'] if w['k'][:2] not in ('wq', 'eb', 'mf', 'mr', 'es', 'as')}
def static():
    L = {n: load(n) for n in BODY+INNER}
    for n, m in L.items(): D = [d for d in m.decompose() if abs(d.volume()) > .02]; e = np.ptp(np.array(bb(m.transform(SA.POSE[n]))), axis=0); ck(f'{n} 한 덩어리·크기', [len(D), *np.round(e, 1).tolist(), round(m.volume()*RHO, 1)], '1, <=240', len(D) == 1 and e.max() <= 240)
    for n in LEG+['B10', 'B11']: m = load(n); D = [d for d in m.decompose() if abs(d.volume()) > .02]; q = SA.posed(n); e = np.ptp(np.array(bb(q)), axis=0); ck(f'{n} 한 덩어리·크기', [len(D), *np.round(e, 1).tolist(), round(m.volume()*RHO, 1)], '1, <=240', len(D) == 1 and e.max() <= 240)
    import body; pr = 0; pb = 0; ar = 0      # B3 는 끝을 고리로 넓힌 제 겉모양 (body.ridge_f) 과 견줌
    for n in BODY:
        q = L[n].to_mesh(); v, t = q.vert_properties[:, :3].astype(float), q.tri_verts; c = v[t].mean(1); a = np.linalg.norm(np.cross(v[t[:,1]]-v[t[:,0]], v[t[:,2]]-v[t[:,0]]), axis=1)/2; F_ = body.ridge_f if n == 'B3' else F; f = F_(c); fv = F_(v); bl = (n == 'B2') & (np.abs(np.abs(v[:, 1])-37.5) < 4.) & (v[:, 0] > 299.) & (v[:, 0] < 345.); pb = max(pb, float(fv[bl].max(initial=0.))) ; pr = max(pr, float(fv[~bl].max())); ar += a[np.abs(f) < .1].sum()
    x0, x1 = body.B['sleeve'][3], body.B['sleeve'][1]; v = ov(body.sleeve(33.-.06)^box((x0, -99, 0), (x1, 99, 200)), L['B2']); ck(f'겉 덧관과 배 껍질 사이 1.5 mm (x {x0}~{x1})', round(v, 2), '0', v < .5)
    o = outer()^box((-200, -109.8, 0), (600, 109.8, 200)); ck('겉면보다 튀어나온 곳 (mm)', round(pr, 3), '<=0.12', pr <= .12); ck('일부러 부풀린 곳: 뒤 L 발 바깥 모서리 밑, x 299~345, y 33.5~41.5 (mm)', round(pb, 3), '<=0.75, 안장과 틈 1.0', pb <= .75); ck('겉면을 덮은 넓이 비율', round(float(ar/(o.surface_area())), 3), '참고 (모터 구멍·옆 끝·나사·바람 구멍 빼고 약 1)', True)
    L.update({n: leg(n) for n in LEG}); N = list(L); bad = [(a, b, round(v, 2), where(L[a], L[b])) for i, a in enumerate(N) for b in N[i+1:] if (v := ov(L[a], L[b])) > .5]; ck('부품끼리 겹침', bad, '없음', not bad)
    WI = wires()
    for nm, S in (('카본', carbon()), ('전장·플러그 자리', comps()), ('알루미늄 L 발', feet()), ('안장 볼트', nylon()), ('C 모듈 부품', cparts()), ('전선·튜브 (껍질 속)', {k: m^lev(1.) for k, m in WI.items()})):
        bad = [(a, k, round(v, 1), where(L[a], m)) for a in N for k, m in S.items() if (v := ov(L[a], m)) > .5]; ck(nm+' 와 겹침', bad, '없음', not bad)
    ck('참고: 배치도의 선이 겉껍질 1 mm 를 파고드는 곳 (선을 안쪽으로 눕힘)', [(k, round((m^outer()-lev(1.)).volume())) for k, m in WI.items() if k in ('gp', 'ad', 'bo', 'sg1', 'sg-1', 'nm') and (m^outer()-lev(1.)).volume() > 1], '참고', True)
    import body; allm = {n: L[n] for n in BODY}; bad = []
    for s in body.bodyscrews()+[body.hb_screw(), body.ha_screw()]: m = s.c(6.2, s.z-s.hd+.05, s.z+80); bad += [(round(s.x), s.y, n) for n in allm if ov(allm[n], m) > .2]
    import nose; x3, y3, z3 = body.tail_screw()
    for x, y, z, p in [(*a, P['nose']['pad_t']-P['nose']['pad_t']+P['nose']['head_h']) for a in nose.screws()]+[(x3, y3, z3, 1.6)]: m = both(cyl((x, y-p+.05, z), (x, y+80, z), 6.2)); bad += [(x, y, z, n) for n in allm if ov(allm[n], m) > .2]
    r = P['nose']['motor']['bolt_circle']/2/np.sqrt(2); zt = IF['nose']['thrust_z']; x0 = P['nose']['motor_x']+P['nose']['plate_t']+.05; bad += [('모터 나사', n) for n in L for sy in (r, -r) for sz in (r, -r) if ov(L[n], cyl((x0, sy, zt+sz), (x0+110, sy, zt+sz), 6.2)) > .2]
    ck('나사 머리까지 곧은 드라이버 길 Ø6.2×80', bad, '없음', not bad)
def legs_():
    import legparts as LG; bad = []; g = []; H, TU, SP = LG.H, LG.TU, LG.Q['spring']; hs = H['stroke']
    for i, c in enumerate('FR'):
        T_ = LG.tubes(i); u, L = LG.axis(i)[2:]; el = load(f'B9{c}'); fix = {k: T_[k] for k in ('가로관', '속관', '다리관', '부싱')}; fix.update(꺾쇠=el, 마개=LG.cap(i)); mv = {k: T_[k] for k in ('봉', '위고리', '멈춤고리', '오링', '발핀', '글라이드')}; mv['발'] = LG.foot(i)
        pairs = lambda A: [(c, a, b, round(v, 1)) for a in A for b in A if a < b and (v := ov(A[a], A[b])) > 1.]; bad += pairs(fix)+pairs(mv)
        for s in np.linspace(0, hs, 8): bad += [(c, round(s), a, b, round(v, 1)) for a, m in mv.items() for b, k in fix.items() if (v := ov(m.translate(tuple(-u*s)), k)) > 1.]
        lip = TU['leg_h']-LG.Q['cap']['lip']-hs-H['crush']; top = TU['rod_h']-H['crush']; sp = SP['s1']-hs-TU['leg_s0']; out = L-TU['leg_h']-LG.Q['bush']['L']-LG.Q['stop']['oring']-.1
        g.append((c, '다 눌림: 마개 턱 높이', lip, '찌그러진 발 맨 위', top, '스프링 자리', sp, '스프링 다 눌린 길이', SP['solid'], '멈춤 고리 아래 끝 s', round(out, 1), '다리관', round(L-TU['leg_h']-TU['leg_s0'], 1), '봉', round(L-TU['rod_h']-TU['rod_s0'], 1))); bad += [(c, '끝까지 눌림', lip, top, sp)] if lip < top+.5 or sp < SP['solid']+1 else []
        for n in BODY+[k for k in LEG if k[:2] in ('B7',)]: m = load(n); bad += [(c, n, a, round(v, 1)) for a, k in list(T_.items())+[('꺾쇠', el)] if (v := ov(m, k)) > 1.]
    ck('다리: 관·부싱·발·꺾쇠 겹침 (눌림 0~63), 끝까지 눌림', bad[:12], '없음', not bad); ck('다리 길이', g, '참고', True); d = {k: (v, HOOP.get(k)) for k, v in H.items() if k in HOOP and HOOP.get(k) != v}; ck('다리 값이 layout.json 과 같음', d, '없음 (배치 담당이 새 값을 올리기 전에는 다름)', not d)
def frame():
    c = carbon(); b = feet(); L = {k: c[k] for k in c if k.startswith(('옆판', '덧판'))}; L.update(b); L['B4'] = load('B4')
    if (OUT/'B5.npz').exists(): L['B5'] = load('B5')
    return L
def motion():
    Fr = frame(); b1 = load('B1'); bad = []
    def pose(dx, dz, th, piv=(-40., 0, 75.)): R_ = Ro.from_euler('y', -th, degrees=True).as_matrix(); p = np.array(piv); return np.c_[R_, p-R_@p+[dx, 0, dz]]
    best = None
    S = P['insert']; key = [np.array(k, float) for k in S]; poses = [a+(b-a)*u for a, b in zip(key[:-1], key[1:]) for u in np.linspace(0, 1, 9)]
    for q in poses:
        M = pose(*q)
        for k, m in Fr.items():
            v = ov(m.transform(M), b1)
            if v > 1.: bad.append((np.round(q, 1).tolist(), k, round(v, 1), where(m.transform(M), b1)[0]))
    ck('뼈대를 B1 에 넣기 (dx, dz, 기울임) '+str(S), bad[:8], '겹침 없음', not bad); bad = []
    b2 = load('B2'); T = carbon(); T = T['TAIL']+T['꼬리관 겉 덧관']; C_ = cparts(); still = dict(Fr, B1=b1, TAIL=T, C45=C_['C45'])
    for dx in (0, 1, 2, 3, 4, 5, 6, 8, 10, 12, 13, 14, 15, 16, 18, 20, 22, 25, 28, 32, 40, 60, 80, 110, 140, 170, 200, 240):      # 1 mm 낮춘 채 밀다가 마지막 16 mm 에서 올림 (뒤 L 발 밑으로 지나감)
        d = (dx, 0, -.0371*max(dx-13, 0)-float(np.clip((dx-12)/4, 0, 1))); bad += [(dx, k, round(v, 1), where(b2.translate(d), m)[0]) for k, m in still.items() if (v := ov(b2.translate(d), m)) > .5]
    ck('B2 를 꼬리관을 따라 앞으로 끼우기', bad[:8], '겹침 없음', not bad); bad = []
    b3 = load('B3'); g_ = comps()['gps']
    for dx in (0, 3, 6, 10, 20, 40, 80, 120): bad += [('B3', dx, k, round(v, 1)) for k, m in (('B2', b2), ('TAIL', T), ('gps', g_)) if (v := ov(b3.translate((dx*.9993, 0, -dx*.0371)), m)) > 1.]
    c0 = load('B0'); z = IF['nose']['thrust_z']; mot = cyl((-94, 0, z), (-51, 0, z), 43)+cyl((-119, 0, z), (-94, 0, z), 22)
    for dx in (0, 1, 3, 6, 10, 20, 40, 70): bad += [('B0', dx, k, round(v, 1)) for k, m in (('B1', b1), ('B4', Fr['B4']), ('모터', mot)) if (v := ov(c0.translate((-dx, 0, 0)), m)) > 1.]
    ck('B3 관을 따라 뒤로, B0 앞으로 빼기', bad[:8], '겹침 없음', not bad); bad = []
    cf, cr, hb, ha = (load(n) for n in ('CF', 'CR', 'HB', 'HA')); bat = comps()['battery']; st = {'B1': b1, 'B2': b2}
    def seq(nm, m, path, S):
        for p in path: bad.extend([(nm, p, k, round(v, 1), where(m.translate(p), s)[0]) for k, s in S.items() if (v := ov(m.translate(p), s)) > 1.])
    up = lambda n, dx=0: [(dx, 0, z) for z in n]; import body
    def turn(m, y, s, q): p = np.array([150., y, body.zskin(150., y)-1.1]); R_ = Ro.from_euler('y', s*q[2], degrees=True).as_matrix(); return m.transform(np.c_[R_, p-R_@p+[-s*q[0], 0, q[1]]])
    HP = [(.1, 0, 1), (.3, 0, 3), (.6, .1, 6), (1.2, .3, 10), (2, .5, 14), (4, 1.2, 18), (6, 3, 20), (7, 4.5, 20), (10, 8, 20), (12, 15, 20), (12, 40, 20)]; HQ = HP[:5]+[(4, .6, 18), (6, 1, 20), (8.5, 1.5, 20), (11, 6, 20), (12, 15, 20), (12, 40, 20)]      # 뒤로 물러난 거리, 들기, 기울임
    for nm, m, y, s in (('배터리 뚜껑', hb, 0., 1), ('플러그 뚜껑', ha, -62., -1)): S = dict(st, CF=cf, CR=cr); bad.extend([(nm, q, k, round(v, 1), where(turn(m, y, s, q), o)[0]) for q in (HP if s > 0 else HQ) for k, o in S.items() if (v := ov(turn(m, y, s, q), o)) > 1.])
    seq('배터리', bat, up((2, 5, 10, 20, 30, 45)), dict(st, CF=cf, CR=cr)); seq('뒤 덮개', cr, up((1, 3, 6, 12, 30)), dict(st, CF=cf)); seq('앞 덮개 (뒤 덮개 뺀 뒤)', cf, up((1, 3, 6, 12, 30)), st); seq('넣기 esc', comps()['esc'], [(0, 0, 1), (5, 0, 2), (10, 0, 4), (15, 0, 6), (20, 0, 10), (30, 0, 14), (30, 0, 40)], st)
    for k in ('pixhawk', 'airspeed', 'receiver', 'xt90'): seq('넣기 '+k, comps()[k], up((3, 8, 15, 25, 40)), st)
    seq('넣기 bec2', comps()['bec2'], [(-3, 0, z) for z in (3, 8, 15, 25, 40)], st)
    ck('덮개·뚜껑·배터리·전장이 위로 빠짐', bad[:12], '겹침 없음', not bad)
if __name__ == '__main__':
    w = sys.argv[1] if len(sys.argv) > 1 else 'static'; globals()[{'legs': 'legs_'}.get(w, w)](); f = HERE/'check.json'; J = json.load(open(f, encoding='utf8')) if f.exists() else {}; J[w] = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), iface=IF['made'], fails=sum(not r['ok'] for r in R), rows=R); f.write_text(json.dumps(J, ensure_ascii=False, indent=1, default=str), encoding='utf8'); print(w, '실패', J[w]['fails'], '/', len(R))
