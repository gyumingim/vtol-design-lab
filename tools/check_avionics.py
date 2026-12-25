"""12-25 전장 받침 (45~49), 비행 제어기·전원 부품 자리, 꼬리 덮개 (50·51) 검사. check_v3 가 부름: run(ok, R, p, V3, env)."""
import numpy as np, trimesh, make_v3 as M, avionics as A, tail_cover as TC, vtail as V, pitot as PI
def run(ok, R, p, V3, env, raw, wing):
    FP, COL, *_ = M.fuselage(p, M.SRC); P = A.parts(p, M.add(*FP), M.add(*COL)); sen, cr = A.rangef(raw); bx = {n: m for n, (m, _, _) in A.boxes().items()}; al = {**P, **bx}; out = {}
    for n, m in {**P, '49_거리센서_꽂이': cr, **TC.parts()}.items():
        t = trimesh.load(next(V3.glob(n+'*.stl'))); ok(f'{n}: 저장 STL = 설계, 닫힘, 한 덩어리', abs(t.volume-m.volume()) < 1 and t.is_watertight and len(m.decompose()) == 1, f'{np.round(t.extents, 1)} {t.volume/1000:.2f} cm3')
    K = list(al)
    for i, n in enumerate(K):
        h = {k: round((al[n]^e).volume(), 2) for k, e in env.items()}; h.update({k: round((al[n]^al[k]).volume(), 2) for k in K[i+1:]}); h = {k: v for k, v in h.items() if v > .05}; g = {k: round(al[n].min_gap(env[k], 15), 1) for k in ('배터리 (움직이는 자리)', '폰', '클램프')}
        out[n] = dict(겹침=h, 틈=g); ok(f'전장: {n} ↔ 몸통·배터리·폰·클램프·커넥터·끈·뚜껑·선·다른 전장 겹침 0', not h, f'{h or ""} 틈 {g}')
    T_ = M.TRIM; e2 = {**env, **al, '배터리 (움직이는 자리)': M.box(T_['x'], T_['x']+T_['L'], -T_['W']/2, T_['W']/2, M.BAT['z0'], M.BAT['z0']+T_['H'])}; L = A.leads()      # 배터리 선은 배터리와 같이 움직이므로 놓인 자리 하나로 봄
    for n, m in L.items(): h = {k: round((m^e).volume(), 1) for k, e in e2.items() if (m^e).volume() > .05}; v = sum(h.values()); ok(f'전원선 Ø6 {n}: 뚜껑 구멍으로 나감, 겹침 0', v < .05, f'{h}')
    ok('배터리 선 ↔ 기체 전원선 겹침 0', (L['배터리 선 2']^L['기체 전원선 2']).volume() < .05)
    xb = A.bcon(); v = (xb^M.add(env['몸통'], env['뚜껑'])).volume(); vw = {}
    for h in ('M', 'F'):      # 반쪽을 세워 뚜껑 선 구멍으로 (뚜껑을 들 때)
        q = A.bcon(h); b = q.bounding_box(); q = q.translate([-(b[0]+b[3])/2, 0, -(b[2]+b[5])/2]).rotate([0, 90, 0]); a, c = M.BCON['hole'][h == 'F']
        vw[h] = (max(round((q.translate([(a+c)/2, 0, z])^env['뚜껑']).volume(), 3) for z in range(50, 125, 5)), round(q.translate([(a+c)/2, 0, 85]).min_gap(env['뚜껑'], 5), 2))
    ok('AS150U 반쪽이 뚜껑 선 구멍을 지나감 (선을 안 풀고 뚜껑을 뗌), 틈 1 mm 이상', max(v_[0] for v_ in vw.values()) < .01 and min(v_[1] for v_ in vw.values()) >= 1, str(vw))
    # 뽑는 길 (12-25 밤): 물린 깊이 약 16 (도면 그림에서 어림). 곧게 28 mm 까지 비어야 하고 (물린 깊이 + 12), 빠진 뒤에는 5 mm 들며 60 mm 까지. 기준을 바꾼 기록: 처음에는 '곧게 40 mm' 로 적었고 실패했음 (뚜껑 등과 168 mm3, 곧게는 30 mm 까지만 빔). 커넥터는 약 16 mm 에서 빠지므로 40 은 필요보다 컸음 → '곧게 28 + 그 뒤 들기' 로 바꿈. 검사자: 물린 깊이 16 이 실물과 맞는지 볼 것
    e_ = M.add(env['뚜껑'], env['몸통'], env['뒤 뚜껑']); f_ = A.bcon('F'); go = next((d for d in range(0, 61) if (f_.translate([d, 0, 0])^e_).volume() > .01), 61)-1; ok('AS150U 배터리 쪽을 뒤로 곧게 28 mm 뽑는 길 겹침 0 (물린 깊이 약 16)', go >= 28, f'곧게 {go} mm 까지 빔')
    dl = max((f_.translate([d, 0, 5*min(1, max(0, d-16)/6)])^e_).volume() for d in range(0, 61, 2)); ok('AS150U 배터리 쪽: 빠진 뒤 5 mm 들며 60 mm 까지 겹침 0', dl < .01, f'{dl:.3f}')
    ok('AS150U (뚜껑 밖 윗면, 제조사 도면 폭·높이, 길이는 도면에서 어림) ↔ 뚜껑·몸통·전원선 겹침 0, 뚜껑에서 3 mm 안', v < .01 and xb.min_gap(env['뚜껑'], 10) < 3, f"{v:.3f}, 틈 {xb.min_gap(env['뚜껑'], 10):.1f}")
    cv = PI.cover(raw); kit = M.add(*[m for _, m, _ in PI.kit()]); q = M.add(sen, cr); v = {'날개': round((q^wing).volume(), 3), '덮개 27': round((q^cv).volume(), 3), '피토 부품': round((q^kit).volume(), 3), '꽂이 ↔ 센서': round((sen^cr).volume(), 3)}; ok('거리 센서·꽂이 ↔ 날개·덮개·피토 부품 겹침 0, 덮개에 닿음 (접착)', max(v.values()) < .05 and cr.min_gap(cv, 5) < .15, f'{v}, 접착 틈 {cr.min_gap(cv, 5):.2f}')
    T = TC.parts(); VP = V.parts(); tb = M.cyl((p['L']-p['tbIn'], 0, TC.ZT), (V.VT['x1T'], 0, TC.ZT), 22); hd = M.add(*[m for s in (1, -1) for m in V.hard(s).values()]); e = M.add(env['몸통'], tb, hd, *VP.values())
    for n, m in T.items(): ok(f'꼬리 덮개 {n} ↔ 몸통·관·블록·판·봉 겹침 0', (m^e).volume() < .05, f'{(m^e).volume():.3f}')
    w = {}; g = 99
    for s in (1, -1):
        r = V.rudder(s)
        for a in range(-30, 31, 5): q = V.place(r.translate([-V.XH, 0, 0]).rotate([0, 0, a]).translate([V.XH, 0, 0]), s); w[s, a] = (q^M.add(*T.values())).volume(); g = min(g, q.min_gap(T['51_꼬리끝_마무리'], 10))
    ok('꼬리 덮개 ↔ 러더베이터 ±30도 (5도 간격, 좌우) 겹침 0, 틈 1 mm 넘음', max(w.values()) < .01 and g > 1, f'{max(w.values()):.3f}, 가장 작은 틈 {g:.2f}')
    v = max((V.place(V.panel_fixed(s).translate([0, 0, d]), s)^M.add(*T.values())).volume() for s in (1, -1) for d in range(0, 41, 4)); ok('판을 판 길이 방향으로 뺄 때 꼬리 덮개와 겹침 0', v < .05, f'{v:.3f}')
    v = max((T['51_꼬리끝_마무리'].translate([d, 0, 0])^e).volume() for d in (0, 2, 4, 6, 8, 12, 20)); ok('꼬리 끝 마무리 51 을 판이 꽂힌 채 뒤로 빼는 길 겹침 0', v < .05, f'{v:.3f}')
    R['전장'] = out; return al
