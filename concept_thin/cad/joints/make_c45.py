"""C45 꼬리관 받침 한 덩어리 (옆판 사이, x 222~334) 와 꼬리관 구멍 틀. python make_c45.py C45|JIG
관을 감싸는 상자, x 284 부터는 밑이 트인 U. 볼 전체를 옆판에 접착: 옆판 두 장이 거꾸로 비틀리는 것 (대각 모터 100/0) 을 이 상자가 막음. x 222 면을 바닥에 세워 뽑음. 뿌리 핀 관이 x 286 을 가로지름 (구멍 Ø16, 안 닿음)."""
import sys; from jcom import *; Q, F = C['c45'], C['fit']; [Q.update(json.loads((HERE/f'alt_{q[4:]}.json').read_text())) for q in sys.argv if q[:4] == 'alt=']; ax = lambda x: np.array([x, 0., G.tube_z(x)]); PX, PZ = 286., next((float(q[3:]) for q in sys.argv if q.startswith('pz=')), Q.get('pin_z', 72.)); TD = Q['tube_D']+F['glue']
PN = Q.get('pins') if 'old' not in sys.argv else None; NAME = next((q[5:] for q in sys.argv if q.startswith('name=')), 'C45')
for q in sys.argv[2:]:
    if q[:4] == 'top=': PN['top_x'] = float(q[4:])      # 견줄 안: 지붕 앞 끝 자리
def c45():
    a, b, Y0, Y1 = Q['front'], Q['rear'], Q['y_free'], Q['y_plate']; (z0, z1), (w0, w1) = Q['front_z'], Q['rear_z']; r = Q['ring']/2; k = 2.; n = Q['notch']; cr = [(Y1, w0), (Y1, Q['shoulder']), (18, w1-1.5), (13, w1), (-13, w1), (-18, w1-1.5), (-Y1, Q['shoulder']), (-Y1, w0)]
    fr = [(Y0-k, z0), (Y0, z0+k), (Y0, z1-k), (Y0-k, z1), (k-Y0, z1), (-Y0, z1-k), (-Y0, z0+k), (k-Y0, z0)];
    s = L.fuse(L.prism([(a[0], y, z) for y, z in fr], (a[1]-a[0], 0, 0)), L.prism([(b[0], y, z) for y, z in cr], (b[1]-b[0], 0, 0)))
    XT = next((float(q[4:]) for q in sys.argv if q.startswith('tap=')), Q.get('taper'))
    if XT:      # x 273 의 바깥 턱 (윗모서리 90.5 -> 82) 을 x XT 까지 비탈로: 층을 벌리는 힘이 턱 한 줄에 몰리지 않게
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakePolygon, BRepBuilderAPI_MakeFace, BRepBuilderAPI_Sewing, BRepBuilderAPI_MakeSolid; from OCP.TopoDS import TopoDS
        for m in (1, -1):
            x0 = b[0]-1.; A, C_, B = (x0, m*Y1, 81.), (x0, m*17.9, z1), (x0, m*Y1, z1); A1, C1 = (XT, m*Y1, 81.), (XT, m*17.9, z1); w = BRepBuilderAPI_Sewing(1e-5)
            for g in ((A, B, C_), (B, C1, C_), (B, A1, C1), (A, A1, B), (A, C_, C1, A1)): w.Add(BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakePolygon(*[L.P3(q) for q in g[:3]], True).Wire() if len(g) == 3 else BRepBuilderAPI_MakePolygon(*[L.P3(q) for q in g], True).Wire(), True).Face())
            w.Perform(); q = BRepBuilderAPI_MakeSolid(TopoDS.Shell_s(w.SewedShape())).Solid(); L.vol(q) < 0 and q.Reverse(); s = L.fuse(s, q)
    t = [L.cyl(ax(a[0]-9), ax(b[1]+9), TD), L.box((Q['slot_x'], -Q['slot'], 0), (b[1]+1, Q['slot'], G.tube_z(309.))), L.cyl((PX, -40, PZ), (PX, 40, PZ), Q['pin_d'])]
    if Q.get('bevel'):      # 옆판 위 끝선을 따라 볼을 0.6 깎아 풀이 두꺼워지게 (판 모서리가 살을 찍지 않게)
        from OCP.BRepOffsetAPI import BRepOffsetAPI_ThruSections; from OCP.BRepBuilderAPI import BRepBuilderAPI_MakePolygon; from OCP.gp import gp_Pnt; o = np.array(IF['keel']['outline'], float); o = o[:int(np.argmax(o[:, 0]))+1]; bd, bw = Q['bevel']
        for m in (1, -1):
            u = BRepOffsetAPI_ThruSections(True, True, 1e-5)
            for x in (290., 335.):
                T_ = float(np.interp(min(x, 334.), o[:, 0], o[:, 1])); w_ = BRepBuilderAPI_MakePolygon(); [w_.Add(gp_Pnt(x, m*y, z)) for y, z in ((Y1, T_-bw), (Y1-bd, T_), (Y1-bd, 95.), (Y1+2, 95.), (Y1+2, T_-bw))]; w_.Close(); u.AddWire(w_.Wire())
            u.Build(); q = L.solids(u.Shape())[0]; L.vol(q) < 0 and q.Reverse(); t.append(q)
    if w1 > 90.8: t.append(L.box((323, -8, 90.8), (b[1]+1, 8, 99)))      # B2 뒤 뚜껑 나사 기둥 (334, 0) 자리
    if Q.get('lip'): x_, zl, zh = Q['lip']; t += [L.box((x_, -40, zh), (b[1]+1, 40, 120)), L.box((x_, -40, 0), (b[1]+1, 40, zl))]      # 앞 볼만 키운 안 (alt_sT): x_ 뒤는 전 높이로
    for m in (1, -1): t += [L.prism([(a[0]-1, m*Y1, 0), (n, m*Y1, 0), (n+2.4, m*(Y0+.3), 0), (a[0]-1, m*(Y0+.3), 0)], (0, 0, 200))]+[L.cyl((x, m*(Y0+1), z), (x, m*yt, z), F['insert']) for (x, z), yt in zip(Q['screws'], Q['tip'])]
    if PN:      # 가로 핀 (관·속관을 꿰뚫음, 끝은 옆판이 막음) + 관 앞쪽 위아래 얇은 살을 터서 좌우를 가름
        for x, hd in zip(PN['x'], PN['hole']): c = ax(x)[2]; t.append(L.cyl((x, -40, c), (x, 40, c), hd)); fd, fl = PN.get('flare', (0, 1)); t += [L.cyl((x, m*12., c), (x, m*(13+fl), c), hd+2*fd*(fl+1)/fl, hd) for m in (1, -1) if fd]      # 관 쪽 입구 나팔꼴: 핀이 휠 때 구멍 모서리를 안 찍게
        t += [L.box((a[0]-1, -PN['slit'], 0), (Q['slot_x']+1, PN['slit'], ax(253.)[2])), L.box((a[0]-1, -PN.get('slit_top', PN['slit']), ax(253.)[2]), (PN['top_x'], PN.get('slit_top', PN['slit']), 200)), L.box((a[0]-1, -PN['top_r'], ax(253.)[2]+8.5), (PN['top_x'], PN['top_r'], 200)), L.cyl((PN['top_x'], 0, ax(253.)[2]), (PN['top_x'], 0, 200), 2*PN['top_r'])]      # 지붕 앞 끝은 둥글게: 모서리에 힘이 안 몰리게
        if PN.get('gap'): t.append(L.box((a[0]-1, -PN['gap'], ax(286.)[2]), (b[1]+1, PN['gap'], 200)))      # 좌우 두 쪽으로 가르는 틈
    s = L.cut(s, *t); s = s if PN and PN.get('split') else L.one(s); assert L.valid(s); m = brep(s); v, _ = arr(m); d = -G.f_center(v); print('몸통 겉까지 mm (x 앞에서부터 14 씩)', [(x0, round(float(d[(v[:, 0] >= x0-.1) & (v[:, 0] < x0+14)].min()), 2)) for x0 in range(222, 334, 14) if ((v[:, 0] >= x0-.1) & (v[:, 0] < x0+14)).any()], flush=True)
    mods = [('ring', cyl(ax(a[0]-1), ax(b[1]+1), TD+2*Q['ring_wall']), 'solid')]+[(f'boss{j}{"LR"[q > 0]}', cyl((x, q*32, z), (x, q*Q['boss_in'], z), Q['boss'][j]), 'solid') for j, (x, z) in enumerate(Q['screws']) for q in (1, -1)]+[(f'blend{j}{"LR"[q > 0]}', box((bx[0], min(q*by[0], q*by[1]), bz[0]), (bx[1], max(q*by[0], q*by[1]), bz[1])), 'solid') for j, (bx, by, bz) in enumerate(Q.get('blend', [])) for q in (1, -1)]
    scr = {f's{j}{"LR"[q > 0]}': cyl((x, q*(Y1-9.5), z), (x, q*(Y1+3), z), 3) for j, (x, z) in enumerate(Q['screws']) for q in (1, -1)}; mods += [(f'pin{j}', cyl((x, -40, ax(x)[2]), (x, 40, ax(x)[2]), PN['hole'][j]+2*PN['wall']), 'solid') for j, x in enumerate(PN['x'])] if PN and PN['wall'] else []; save(NAME, m, np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0.]]), mods, step=s, ref={k_: arr(q) for k_, q in scr.items()})
    if PN and PN.get('split'):      # 따로 뽑는 두 쪽
        so = L.solids(s); assert len(so) == 2, len(so)
        for q in so:
            mq = brep(q); sd = 'R' if arr(mq)[0][:, 1].mean() > 0 else 'L'; save(f'{NAME}_{sd}', mq, np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0.]]), mods, step=q, ref={k_: arr(w) for k_, w in scr.items() if k_[-1] == sd})
def jig():      # 꼬리관 핀 구멍 틀 네 가지. 관 축 = x', 관 앞 끝 = 0, 구멍은 축에서 dz 만큼 (밑이 -). 구멍 틀: 밑이 트여 M3 두 개로 조임, 앞 끝 위의 2 mm 금 = 위, 속 덧관의 터진 쪽을 맞춤
    u = ax(PX)-ax(222.); u /= np.linalg.norm(u); w = np.array([PX, 0, PZ])-ax(222.); d, dz = float(w@u), float(w@np.array([-u[2], 0, u[0]])); J_ = Q['jig']; R = J_['D']/2; X1 = d+J_['tail']; xs = (10., X1-10.); Yp = R+4; print('구멍 틀: 관 앞 끝에서', round(d, 2), '축에서', round(dz, 2), flush=True)
    # 귀와 옆 토막의 밑은 45도 경사 (받침대 없이 뽑기, 앞 귀는 바닥까지)
    m = add(cyl((-3, 0, 0), (X1, 0, 0), 2*R), box((d-13, -Yp, dz-12), (d+13, Yp, dz+12)), *[box((x-6, -10, -R-9), (x+6, 10, -R+3)) for x in xs], box((-3, -10, -R-9), (xs[0], 10, -R+3)), m3.Manifold.batch_hull([box((d-13.01, -Yp, dz-12), (d-12.9, Yp, dz+12)), box((d-25, -12, dz-12), (d-24.9, 12, dz+12))]), m3.Manifold.batch_hull([box((xs[1]-6.01, -10, -R-9), (xs[1]-5.9, 10, -R+3)), box((xs[1]-16, -10, -R+1), (xs[1]-15.9, 10, -R+3))]))-add(cyl((0, 0, 0), (X1+1, 0, 0), J_['d']), cyl((-4, 0, 0), (1, 0, 0), 20.), cyl((d, -60, dz), (d, 60, dz), J_['side']), box((-4, -1.5, -60), (X1+1, 1.5, 0)), box((-4, -1, 0), (6, 1, 60)), *[cyl((x, -20, -R-4.5), (x, 0, -R-4.5), 3.4) for x in xs], *[cyl((x, 0, -R-4.5), (x, 20, -R-4.5), 4.) for x in xs])
    up = np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0.]]); save('JIG_pin', one(m), up, []); y0 = np.sqrt((J_['d']/2)**2-min(J_['side']/2+abs(dz), 14)**2+0j).real; L_ = Yp-np.sqrt((J_['d']/2)**2-dz**2)-.6      # 안내 토막: 관에 닿기 0.6 앞까지
    save('JIG_bush', cyl((0, 0, 0), (3, 0, 0), 21.)+cyl((0, 0, 0), (3+L_, 0, 0), J_['side']-.3)-cyl((-1, 0, 0), (40, 0, 0), J_['guide']), up, []); D, Lp = J_['plug']; save('JIG_plug', cyl((0, 0, 0), (Lp, 0, 0), D)-cyl((-1, 0, 7.8), (Lp+1, 0, 7.8), 2.6), up, []); a, b = J_['gauge']      # 받침 마개: 뚫린 뒤에도 위쪽 살이 남아 실로 뽑힘
    save('JIG_gauge', add(cyl((0, 0, 0), (22, 0, 0), b), cyl((22, 0, 0), (22.5, 0, 0), b, a), cyl((22.5, 0, 0), (44, 0, 0), a), cyl((44, 0, 0), (45, 0, 0), a, a-2)), up, [])
if __name__ == '__main__': dict(C45=c45, JIG=jig)[sys.argv[1]]()
