"""12-23 V 꼬리 검사 (check_v3 가 부름: run(ok, R, V3, BD, p)). 저장된 STL = 설계인지 보고, 비행기 자리 설계 도형으로 조립·끼우기·나사·선·프롭 틈을 잰다.
관·봉은 실제 지름으로 따로 만듦. 합격 기준은 다른 검사와 같은 값 (겹침 < 0.001 mm3, 관은 구멍보다 0.5~5 mm 짧게, 살 1.2 mm 넘게)."""
import math, numpy as np, trimesh, manifold3d as m3
import make_v3 as M, vtail as VT
def run(ok, R, V3, BD, p):
    V = VT.VT; un = lambda l: m3.Manifold.batch_boolean(list(l), m3.OpType.Add); vol = lambda a, b: (a ^ b).volume()
    # ---- 저장된 STL = 설계 (부피·크기)
    L = M.vtail_local()
    for k, (m, ax) in L.items():
        t = trimesh.load(V3/M.VT_FILES[k]); e = np.sort(np.ptp((M.tm(m).vertices@np.array(ax, float).T), 0)); ok(f'V 꼬리 STL = 설계: {k}', abs(t.volume-m.volume()) < 2 and np.allclose(np.sort(t.extents), e, atol=.05), f'{t.volume/1000:.2f} cm3 {np.round(t.extents, 1)}')
    PT = VT.parts(); B = PT['V 꼬리 가운데 블록']; sJ = V['sJ']
    pan = {s: un([PT[f'V 판 {n} 고정 뿌리'], PT[f'V 판 {n} 고정 끝']]) for s, n in ((1, '오른쪽'), (-1, '왼쪽'))}; rv = {s: un([PT[f'러더베이터 {n} 뿌리'], PT[f'러더베이터 {n} 끝']]) for s, n in ((1, '오른쪽'), (-1, '왼쪽'))}
    HD = {s: VT.hard(s) for s in (1, -1)}; zt = V['ZT']; T0 = p['L']-p['tbIn']
    tube = M.cyl((T0, 0, zt), (V['x1T'], 0, zt), 22); tubei = tube-M.cyl((T0-1, 0, zt), (V['x1T']+1, 0, zt), 20)
    # 플러그 하우징 (가정 7.8 x 2.8 x 15): 판 = 암 (이음 면 밖으로 6.5), 블록 = 수 (그 안쪽 15)
    cw, ct, cl, co = V['con']; cu = VT.XL+V['conX']*V['c']
    fem = {s: VT.place(VT.lbox(cu-cw/2, cu+cw/2, -ct/2, ct/2, sJ-co, sJ-co+cl), s) for s in (1, -1)}; mal = {s: VT.place(VT.lbox(cu-cw/2, cu+cw/2, -ct/2, ct/2, sJ-co-cl, sJ-co), s) for s in (1, -1)}
    for s, n in ((1, '오른쪽'), (-1, '왼쪽')):
        P_, H_ = un([pan[s], rv[s]]), un(HD[s].values())
        ok(f'V 판 {n} ↔ 블록 겹침 0 (다 끼운 자리)', vol(P_, B) < 1e-3, f'{vol(P_, B):.4f} mm3, 이음 면 틈 {pan[s].min_gap(B, 3):.3f}')
        ok(f'V 판 {n} 이음 면이 블록에 닿음 (틈 0.05 아래)', pan[s].min_gap(B, 3) < .05, f'{pan[s].min_gap(B, 3):.3f}')
        for k, h in HD[s].items(): ok(f'{n} {k} ↔ 판·블록 겹침 0', vol(h, un([pan[s], rv[s], B])) < 1e-3, f'{vol(h, un([pan[s], rv[s], B])):.4f}')
        ok(f'{n} 플러그: 암 ↔ 판, 수 ↔ 블록 겹침 0, 같은 축', vol(fem[s], un([pan[s], B])) < 1e-3 and vol(mal[s], B) < 1e-3 and vol(fem[s], mal[s]) < 1e-3, f'{vol(fem[s], un([pan[s], B])):.4f} / {vol(mal[s], B):.4f}')
        # 끼우기: 판 (+ 관·봉·암 플러그) 을 판 길이 방향으로 0~60 mm, 1 mm 씩
        es = np.array([0, s*VT.CG_, VT.SG_]); mv = un([P_, H_, fem[s]]); ob = un([B, mal[s], tube, pan[-s], rv[-s], un(HD[-s].values()), fem[-s]])
        q = [vol(mv.translate(list(es*d)), ob) for d in np.arange(0, 61, 1.)]; ok(f'V 판 {n} 끼우고 빼기 (관·봉·플러그 붙은 채, 반대쪽 판 끼운 채, 1 mm 씩 60 mm)', max(q) < 1e-3, f'최대 {max(q):.4f} mm3')
        # 러더베이터 ±25도 (힌지 축 둘레)
        ax0, ax1 = VT.at(s, VT.XH, 0, 0), VT.at(s, VT.XH, 0, 1); a_ = ax1-ax0
        def rot(m, deg):
            c, si = math.cos(math.radians(deg)), math.sin(math.radians(deg)); k_ = a_/np.linalg.norm(a_); K = np.array([[0, -k_[2], k_[1]], [k_[2], 0, -k_[0]], [-k_[1], k_[0], 0]]); Rm = np.eye(3)+si*K+(1-c)*K@K
            return m.transform(np.c_[Rm, ax0-Rm@ax0])
        hit = {d: round(vol(rot(rv[s], d), un([pan[s], B, HD[s]['V 판 카본관 Ø10/8'], HD[s]['V 판 맞춤 봉 Ø4']])), 3) for d in (-25, -12, 12, 25)}; ok(f'러더베이터 {n} ±25도 돌 때 겹침 0', max(hit.values()) < 1e-3, hit)
        # 나사 M3x12 접시머리: 축 = 블록 인서트, 머리 윗면은 쐐기 (0.3) 만큼 밑면 밖
        sx, sw, sd = V['scr']; us, ws = VT.XL+sx, sJ+sw; vs = VT.half(us); top = vs+.6-.3      # 판 접시 자리 (Ø6.4 이 밑면 밖 0.6) 보다 0.3 밖 = 머리 윗면 (판이 0.3 덜 들어감)
        head = m3.Manifold.cylinder(1.65, 1.5, 3.0, 64).transform(np.array([[1, 0, 0, us], [0, 0, 1, top-1.65], [0, -1, 0, ws]], float)); shank = VT.lcyl_v(us, ws, top-12, top-1.6, 3.0); scw = VT.place(head+shank, s)
        ov = vol(scw, pan[s]); ok(f'{n} 나사 머리가 판 접시 자리 안쪽 벽을 누름 (쐐기, 판을 블록 쪽으로 당김)', 0 < ov < 3, f'겹침 {ov:.3f} mm3 (= 누르는 자리), 판 구멍 축이 바깥으로 {sd} mm')
        ok(f'{n} 나사 ↔ 블록 (인서트 구멍만 지남) · 관·봉 겹침 0', vol(scw, B) < 1e-3 and vol(scw, H_) < 1e-3, f'{vol(scw, B):.4f}')
        eng = min(top-1.6, V['tongue'][2]/2)-max(top-12, -V['tongue'][2]/2); tip_ = top-12; ok(f'{n} 나사 물림 (혀 두께 6, 인서트 5.7) 5 mm 넘음, 끝이 판 윗면을 안 뚫음', eng >= 5 and tip_ > -vs+.5, f'물림 {eng:.1f}, 끝 ↔ 윗면 {tip_+vs:.2f} mm')
        sp = VT.place(VT.lbox(VT.XL+V['srvP'][1]*V['c'], VT.XL+V['srvP'][1]*V['c']+V['srv'][2], VT.half(VT.XL+V['srvP'][1]*V['c']+V['srv'][2])-8.3, VT.half(VT.XL+V['srvP'][1]*V['c']+V['srv'][2])-.3, sJ+V['srvP'][0], sJ+V['srvP'][0]+V['srv'][0]), s)
        ok(f'{n} 서보 KST X08 (23.5 x 8 x 16.8) 주머니 안, 관까지 1 mm 넘음', vol(sp, pan[s]) < 1e-3 and sp.min_gap(H_, 5) > 1, f'관까지 {sp.min_gap(H_, 5):.1f} mm')
        # 선 길: 블록 (관 속 → 블록 밑 → 수 플러그 뒤) Ø6 선, 판 (암 플러그 뒤 → 서보 주머니) Ø3 선
        wp = VT.wire_path(s); wire = un([m3.Manifold.batch_hull([m3.Manifold.sphere(3, 24).translate(list(a)), m3.Manifold.sphere(3, 24).translate(list(b))]) for a, b in zip(wp[:-1], wp[1:])])
        ok(f'{n} 서보 선 Ø6: 꼬리관 속 → 블록 → 플러그 (블록·관·봉 겹침 0)', vol(wire, un([B, H_, un(HD[-s].values()), tubei])) < .05, f'{vol(wire, un([B, H_, un(HD[-s].values()), tubei])):.3f}, 관·봉까지 {wire.min_gap(un([H_, un(HD[-s].values())]), 9):.1f} mm')
        ch = un([m3.Manifold.batch_hull([m3.Manifold.sphere(4.25+1.2, 24).translate(list(a)), m3.Manifold.sphere(4.25+1.2, 24).translate(list(b))]) for a, b in zip(wp[1:-1], wp[2:])])
        outer = un([M.hull(*[M.cyl((x, 0, zt), (x+.01, 0, zt), 2*r) for x, r in ((V['xB0'], 13.5), (848, 20), (906, 20), (V['xB1']-.01, 9))]), VT.place(VT.ext(VT.foil(x1=V['xB1']), 0, sJ), 1), VT.place(VT.ext(VT.foil(x1=V['xB1']), 0, sJ), -1)])
        sk = (ch-outer).volume(); ok(f'{n} 블록 선 길 Ø8.5 둘레 살 1.2 mm (겉으로 안 뚫림)', sk < .5, f'밖으로 나온 부피 {sk:.2f} mm3')
        pw = VT.place(VT.lcyl_w(cu, 0, sJ+cl-co, sJ+V['srvP'][0], 4.5+2.4), s); sk2 = (pw-VT.place(VT.ext(VT.foil(), sJ, V['bv']), s)).volume(); ok(f'{n} 판 선 길 Ø4.5 둘레 살 1.2 mm', sk2 < .5, f'{sk2:.2f} mm3')
    # 끼우는 차례: 관 → 혀 → 맞춤 봉 → 플러그 (판이 블록에서 떨어진 거리에서 처음 들어가는 것)
    od = dict(관=sJ-V['rod'][4]-.6, 혀=V['tongue'][3], 맞춤봉=V['pin'][4]-.6, 플러그=V['con'][3]); R['V 판 끼우는 차례 (mm)'] = od
    ok('V 판 끼우는 차례: 관 → 혀 → 맞춤 봉 → 플러그 (날개와 같이 힘 받는 것이 먼저)', od['관'] > od['혀'] > od['맞춤봉'] > od['플러그'] > 2, od)
    ok('꼬리관 Ø22 ↔ 블록 겹침 0, 관 끝이 블록 턱에 닿음', vol(tube, B) < 1e-3 and vol(tube.translate([1, 0, 0]), B) > 1, f'{vol(tube, B):.4f}')
    ok('꼬리관 굵게 Ø22.3 으로도 블록', vol(M.cyl((T0, 0, zt), (V['x1T'], 0, zt), 22.3), B) < .05)
    # 자를 길이: 관·봉 길이 ↔ 저장 도형의 빈 길이 (판 + 블록 합친 것)
    R['V 꼬리 자를 길이'] = {}
    for k, (a, b, d) in VT.rods_local(1).items():
        Pq = un([VT.panel_fixed(1), VT.rudder(1), VT.block().transform(np.linalg.inv(np.r_[VT.T(1), [[0, 0, 0, 1]]])[:3])])
        sh = (VT.lcyl_w(a[0], a[1], -60, 500, d+.1)-VT.lcyl_w(a[0], a[1], -61, 501, d-1))-Pq; g = [q.bounding_box() for q in sh.decompose() if q.volume() > 2]; mid = (a[2]+b[2])/2
        seg = [(q[2], q[5]) for q in g if q[2] < mid < q[5]]; h0, h1 = max(seg, key=lambda q: q[1]-q[0]); Lr = b[2]-a[2]
        if '힌지' in k: h0, h1 = max(h0, sJ+V['hgap']), min(h1, V['bv'])      # 끝까지 뚫린 구멍은 판 안까지만
        R['V 꼬리 자를 길이'][k] = dict(봉=round(Lr, 1), 자를길이=math.floor(Lr), 구멍=[round(h0, 1), round(h1, 1)])
        ok(f'{k}: 봉이 구멍보다 짧음 (0.5~5 mm), 구멍 안', a[2] >= h0+.2 and b[2] <= h1-.2 and .5 <= (h1-h0)-Lr <= 5 if '힌지' not in k else a[2] >= h0 and b[2] <= h1, f'봉 {Lr:.1f}, 구멍 {h1-h0:.1f}')
    # 뒤 리프트 프롭 (18", 원판 두께 ±6) 과 틈: 위에서 본 (평면) 틈 + 3D.
    Y, BZ = p['boomY'], p['boomZ']; xr_ = p['liftX'][1]; Rp = 18*25.4/2; zp = BZ+17.5+33.9
    tailall = un(list(PT.values())); pts = np.asarray(M.tm(tailall).vertices); gp = min(np.hypot(pts[:, 0]-xr_, np.abs(pts[:, 1])-Y))-Rp
    disc = un([M.cyl((xr_, s*Y, zp-6), (xr_, s*Y, zp+6), 2*Rp) for s in (1, -1)]); R['V 꼬리 ↔ 뒤 리프트 프롭'] = {'위에서': round(float(gp), 1), '3D': round(tailall.min_gap(disc, 200), 1), '프롭면높이': round(zp, 1)}
    ok('V 꼬리 ↔ 뒤 리프트 프롭 원판 (위에서 봄 = 호버 바람 기둥 밖) 틈 > 0', gp > 0 and vol(tailall, disc) < 1e-3, R['V 꼬리 ↔ 뒤 리프트 프롭'])
    return R
