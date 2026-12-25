"""12-25 조종면 움직임 검사 (check_v3 가 부름, 혼자 돌리면 python tools/check_surf.py [STL 폴더] [결과 json]).
진짜 서보 모양 (몸통·귀·전선 턱·축) + 팔 + 막대 + 선 + 뚜껑을 놓고, 조종면을 끝에서 끝까지 1도씩 돌리며 겹침을 잰다. 막대 길이는 그대로 두고 팔 각도를 풂 (4절 링크).
넣고 빼는 길, 뚜껑, 플러그가 지나가는 길, 힌지 힘 ↔ 서보 힘도 본다. 저장한 STL 이 있으면 설계 도형 대신 그 STL 로 잰다."""
import sys, math, json, pathlib, numpy as np, trimesh, manifold3d as m3
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M, vtail as V, surf as S
vol = lambda a, b: (a ^ b).volume(); E = 1e-3
def rot(m, deg, p0, p1):      # p0 -> p1 축 둘레
    k = np.subtract(p1, p0); k = k/np.linalg.norm(k); c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg)); K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]]); Q = np.eye(3)+s*K+(1-c)*K@K; return m.transform(np.c_[Q, np.array(p0)-Q@np.array(p0)])
def link(B, uH, vH, deg):
    """조종면 각 deg (축 +w 둘레) -> 팔 각, 막대 양 끝, 팔에 걸리는 힘 비 (힌지 모멘트 / 서보 모멘트)."""
    r, rh, us, v0 = B['S']['r'], B['rh'], S.ushaft(B), B['v0']; A0, B0 = np.array([us, v0+r]), np.array([uH, vH+rh]); L = np.linalg.norm(B0-A0)
    b = lambda d: np.array([uH-rh*math.sin(math.radians(d)), vH+rh*math.cos(math.radians(d))])
    a = lambda t: np.array([us-r*math.sin(math.radians(t)), v0+r*math.cos(math.radians(t))])
    def solve(d):
        q = b(d); t = np.linspace(-75, 75, 3001); f = np.array([np.linalg.norm(q-a(x))-L for x in t]); i = np.where(np.sign(f[:-1]) != np.sign(f[1:]))[0]; assert len(i), ('막대가 안 닿음', d); j = min(i, key=lambda k: abs(t[k]-d*rh/r)); return t[j]-f[j]*(t[j+1]-t[j])/(f[j+1]-f[j])
    th = solve(deg); return th, a(th), b(deg), abs(solve(deg+.5)-solve(deg-.5)), L
def rod(B, pa, pb, wa, wb):      # 막대 + 양 끝 꺾은 다리. wa, wb = (다리 끝 w)
    w = S.wrod(B); d = S.ROD_D; ball = lambda p, q: m3.Manifold.sphere(d/2, 24).translate([float(p[0]), float(p[1]), q]); return M.add(M.hull(ball(pa, w), ball(pb, w)), M.hull(ball(pa, w), ball(pa, wa)), M.hull(ball(pb, w), ball(pb, wb)))
def run_one(ok, R, nm, B, fixed, surf, cover, hard, p0, p1, wB, wire, step=1.0):
    """fixed = 고정판/날개, surf = 조종면 (자리 좌표, 중립), hard = 관·봉들, p0 p1 = 힌지 축, wB = 막대 다리가 혼을 지난 끝 w, wire = 서보 선."""
    sv = S.servo_solid(B); lim = B['throw']; uH, vH = p0[0], p0[1]; ws = S.wrod(B); k = (ws-p0[2])/(p1[2]-p0[2]); uH, vH = p0[0]+k*(p1[0]-p0[0]), p0[1]+k*(p1[1]-p0[1])
    wA = S.wtop(B)+B['S']['arm'][0]-S.KEEP[1]-.2; st = M.add(fixed, cover); rb, rc = S.ribs(B); fs, cs = fixed-rb, cover-rc; ss = M.add(fs, cs)      # fs, cs = 뭉개지는 갈비를 뺀 것 (서보와 견줄 때만)
    ok(f'{nm} 서보 ({B["S"]["name"]}) 진짜 모양 ↔ 판·뚜껑 겹침 0', vol(sv, ss) < E, f'{vol(sv, ss):.4f} mm3, 갈비 뺀 뚜껑까지 {sv.min_gap(cs, 3):.2f}, 판까지 {sv.min_gap(fs, 3):.2f} mm')
    pu, pv = B['S']['crush']; ok(f'{nm} 뭉개지는 갈비가 서보를 앞뒤로 묾', vol(sv, rb) > .2 and pu > S.TOL['u'], f"가장 큰 서보에서 한쪽 {pu-S.TOL['u']:.2f} mm 눌림, 길이가 {2*(pu-S.TOL['u']):.1f} 짧은 서보까지 놀음 0")
    ok(f'{nm} 서보·선 ↔ 관·봉 겹침 0', vol(M.add(sv, wire), hard) < E, f'관까지 {sv.min_gap(hard, 9):.2f} mm'); ok(f'{nm} 선이 서보에서 플러그까지 (판·뚜껑 겹침 0)', vol(wire, st) < E, f'{vol(wire, st):.4f}')
    ok(f'{nm} 뚜껑 ↔ 판 겹침 0', vol(cover, fixed) < E, f'{vol(cover, fixed):.4f}')
    T = []; worst = dict(면_고정=0., 팔=0., 막대=0., 면_봉=0.); gap = dict(면_고정=9., 팔=9., 막대=9., 면_봉=9.)
    for d in np.arange(-lim, lim+.01, step):
        th, a, b, ratio, L = link(B, uH, vH, d); sf = rot(surf, d, p0, p1); ar = S.arm_solid(B, th); rd = rod(B, a, b, wA+S.ROD_D/2, wB+S.ROD_D/2)+keeper(B, a)+keeper_h(B, b); allst = M.add(st, sv, hard, wire); T.append((float(d), round(float(th), 2), round(float(ratio), 3)))
        for key, q, o in (('면_고정', sf, M.add(st, sv)), ('팔', ar, M.add(st, hard, wire, sf)), ('막대', rd, M.add(allst, sf)), ('면_봉', sf, hard)): worst[key] = max(worst[key], vol(q, o)); gap[key] = min(gap[key], q.min_gap(o, 9) if int(round(d)) % 5 == 0 else 9.)
    ok(f'{nm} ±{lim:.0f}도 (1도씩) 조종면 ↔ 판·뚜껑·서보 겹침 0, 틈 0.4 넘음', worst['면_고정'] < E and gap['면_고정'] > .4, f"{worst['면_고정']:.4f} mm3, 가장 가까운 틈 {gap['면_고정']:.2f}"); ok(f'{nm} ±{lim:.0f}도 조종면 ↔ 힌지 봉·관 겹침 0 (봉 구멍 놂)', worst['면_봉'] < E, f"{worst['면_봉']:.4f} mm3, 틈 {gap['면_봉']:.2f}")
    ok(f'{nm} ±{lim:.0f}도 팔 ↔ 모두 겹침 0', worst['팔'] < E, f"{worst['팔']:.4f} mm3, 틈 {gap['팔']:.2f}"); ok(f'{nm} ±{lim:.0f}도 막대 ↔ 모두 겹침 0 (혼·팔 구멍 놂 0.05)', worst['막대'] < E, f"{worst['막대']:.4f} mm3, 틈 {gap['막대']:.2f}")
    retain(ok, R, nm, B, surf, uH, vH, L)
    am = max(abs(t[1]) for t in T); ok(f'{nm} 팔 각이 서보 ±60도 안 (55 아래)', am < 55, f'최대 {am:.1f}도, 막대 길이 (구멍 ~ 구멍) {L:.1f} mm'); R[nm+' 링크'] = dict(막대_mm=round(float(L), 1), 각도표=[t for t in T if abs(t[0]) % 10 == 0], 틈={k_: round(float(v), 2) for k_, v in gap.items()})
    # 넣고 빼기: 뚜껑을 떼고 서보 + 팔 (중립) 을 밑면 쪽으로 곧게 40 mm
    q = [vol(M.add(sv, S.arm_solid(B)).translate([0, x, 0]), M.add(fs, surf, hard)) for x in np.arange(0, 40.1, .5)]; ok(f'{nm} 서보 + 팔 넣고 빼기 (뚜껑만 떼고, 0.5 씩 40 mm)', max(q) < E, f'최대 {max(q):.4f}')
    rd = rod(B, *link(B, uH, vH, 0)[1:3], wA+S.ROD_D/2, wB+S.ROD_D/2); ln = B['S']['arm'][1]+S.KEEP[1]+3; q = [vol(rd.translate([0, 0, x]), M.add(fixed, surf, cover, S.arm_solid(B))+sv) for x in np.arange(0, 20.1, .5)]; ok(f'{nm} 막대 끼우고 빼기 (다 조립한 채, 멈춤 튜브만 빼고 w + 쪽으로 곧게)', max(q) < E, f'최대 {max(q):.4f}')
    q = [vol(cs.translate([0, x, 0]), M.add(fixed, surf, sv, S.arm_solid(B))) for x in np.arange(0, 20.1, .5)]; ok(f'{nm} 뚜껑 떼고 붙이기 (막대만 뺀 채)', max(q) < E, f'최대 {max(q):.4f}')
    for w_ in (-1, 1): ok(f'{nm} 서보가 판 길이 방향으로 안 빠짐 (귀 홈, {w_:+d} mm)', vol(sv.translate([0, 0, w_]), fixed) > .5, '걸림')
    for u_ in (-1, 1): ok(f'{nm} 서보가 앞뒤로 안 밀림 ({u_:+d} mm)', vol(sv.translate([u_, 0, 0]), fixed) > .5, '걸림')
    ok(f'{nm} 뚜껑이 서보를 누름 (0.3 mm 밖으로 못 나감)', vol(sv.translate([0, .3, 0]), cover) > 5, f'닿는 넓이 약 {vol(sv.translate([0, .3, 0]), cover)/.28:.0f} mm2')
def keeper(B, a): w = S.wtop(B)+B['S']['arm'][0]; return S.wcyl(float(a[0]), float(a[1]), w-S.KEEP[1]-.1, w-.1, S.KEEP[0])
HK = 8.6      # 혼 바깥 면에서 둘째 튜브 시작까지 (45도 받침이 끝나는 곳)
def keeper_h(B, b): w = S.wrod(B)-S.ROD_D/2-.4-HK; return S.wcyl(float(b[0]), float(b[1]), w-S.KEEP[1], w, S.KEEP[0])
def retain(ok, R, nm, B, surf, uH, vH, L):
    """막대가 빠지나: 튜브 하나가 없어졌을 때, 남은 쪽 구멍 놂으로 막대가 기운 만큼 + 다리 방향 놂 (0.5) < 물린 길이. 구멍이 1.7 로 닳은 경우. 막대 휨은 빼고 (휘려면 에일러론에서 약 2 N/mm)."""
    h = link(B, uH, vH, 0)[2]; q = vol(keeper_h(B, h), surf); ok(f'{nm} 혼 쪽 멈춤 튜브 자리가 비어 있고 다리가 튜브 밖으로 1 mm 넘게 나옴', q < E and HORN_LEG-S.ROD_D/2-.4-HK-S.KEEP[1] > 1., f'겹침 {q:.4f}, 튜브 밖 {HORN_LEG-S.ROD_D/2-.4-HK-S.KEEP[1]:.2f} mm')
    ta = B['S']['arm'][1]; tip = lambda d, l: L*(d-S.ROD_D)/l+.5; eh = HORN_LEG-S.ROD_D/2-.4; ea = ta+S.KEEP[1]+.2; o = {}
    for d in (S.HOLE, 1.7): o[d] = dict(혼튜브빠짐=(round(float(tip(d, ta)), 1), round(eh, 1)), 팔튜브빠짐=(round(float(tip(d, 5.)), 1), round(ea, 1)), 예전_혼다리짧음=(round(float(tip(d, ta)), 1), 3.4))      # (움직일 수 있는 mm, 빠지려면 필요한 mm). 혼 구멍은 둘레가 다 찬 5 mm 만 침
    R[nm+' 막대 빠짐'] = o; ok(f'{nm} 튜브 하나가 빠져도 막대가 안 빠짐 (구멍이 1.7 로 닳아도)', all(o[d][k][0] < o[d][k][1] for d in o for k in ('혼튜브빠짐', '팔튜브빠짐')), str(o))
def hinge_moment(ch, c, L, lim, T, V_=88/3.6):
    """어림: H = q · c² · L · Ch, Ch = 0.012/도 x 각 + 0.06 (받음각 몫). 바람 앞에서 매끈한 틈 있는 단순 조종면의 흔한 값, 재지 않음."""
    q = .5*1.225*V_**2; return q*c*c*L*(ch*lim+.06)*100      # N·cm
def stl(d, name, ax):      # 저장 STL (출력 자세, 구석이 0) -> 설계 자리: 축만 되돌림 (이동은 부르는 쪽)
    t = trimesh.load(d/name); t.vertices = t.vertices@np.array(ax, float); return t
def fit(t, ref):      # 구석 맞춤
    t.apply_translation(np.array(ref.bounding_box()[:3])-t.bounds[0]); return M.man(t)
def wire_solid(p, d): return M.add(*[M.hull(*[m3.Manifold.sphere(d/2, 20).translate([float(x) for x in q]) for q in s]) for s in zip(p[:-1], p[1:])])
def tail(ok, R, d=None):
    B = S.tailB(); w0 = V.VT['sJ']; cw, ct, cl, co = V.VT['con']; cu = V.XL+V.VT['conX']*V.VT['c']; cov0 = S.tail_bay()[1]
    for s, n in ((1, '오른쪽'), (-1, '왼쪽')):
        F, Rv, cov = V.panel_fixed(s), V.rudder(s), cov0
        if d is not None:
            f = (lambda m: m) if s > 0 else (lambda m: m.mirror([0, 1, 0])); g = lambda name, ref, ax: f(fit(stl(d, name, ax), f(ref))); lo, hi = M.box(0, 2000, -100, 100, -10, V.SPLIT), M.box(0, 2000, -100, 100, V.SPLIT, 1000); I = np.eye(3)
            F = M.add(g(f'12_V판_{n}_고정_1of2_뿌리_세움.stl', F ^ lo, I), g(f'12_V판_{n}_고정_2of2_끝_세움.stl', F ^ hi, I)); Rv = M.add(g(f'13_러더베이터_{n}_1of2_뿌리_세움.stl', Rv ^ lo, I), g(f'13_러더베이터_{n}_2of2_끝_세움.stl', Rv ^ hi, I)); cov = g(f'44_V꼬리서보_뚜껑_{n}_PLA100.stl', cov0, M.UP_C)
        hard = M.add(*[M.cyl(a, b, dd) for a, b, dd in V.rods_local(s).values()]); ue = B['u0']+19.; wb = B['wb']-B['S']['bump'][2]
        wire = wire_solid([(ue, 0, wb-1.8), (ue-4, 0, wb-5), (cu, 0, B['wc']+2), (cu, 0, w0+cl-co+.2)], 3.0)
        run_one(ok, R, f'V 꼬리 {n}', B, F, Rv, cov, hard, (V.XH, 0, 0), (V.XH, 0, 100), S.wrod(B)-ROD_LEG(B, -1), wire)
        h = M.box(cu-ct/2, cu+ct/2, -cw/2, cw/2, 0, cl)      # 플러그 하우징을 90도 돌린 것
        q = [vol(h.translate([0, 0, z]), M.add(F, hard)) for z in np.arange(w0-cl-2, B['wc']+.6, .5)]+[vol(h.translate([0, y, B['wc']+.5]), F) for y in np.arange(0, 20, .5)]; ok(f'V 꼬리 {n} 서보 플러그가 뿌리 → 선 길 → 서보 칸 → 밖으로 지나감 (서보 뺀 뒤, 90도 돌려서)', max(q) < E, f'최대 {max(q):.4f}')
        seat = M.box(cu-cw/2, cu+cw/2, -ct/2, ct/2, w0-co, w0+cl-co); ok(f'V 꼬리 {n} 플러그가 칸 바닥 턱에 멈춤 (꽂을 때 안 밀림)', vol(seat, F) < E and vol(seat.translate([0, 0, .5]), F) > 3, f'턱 넓이 {vol(seat.translate([0, 0, .5]), F)/.5:.0f} mm2' if vol(seat.translate([0, 0, .5]), F) else '')
        cap = min((F ^ M.box(u-.05, u+.05, -20, B['v0']-B['S']['T']/2, w-.05, w+.05)).bounding_box()[4]-(F ^ M.box(u-.05, u+.05, -20, B['v0']-B['S']['T']/2, w-.05, w+.05)).bounding_box()[1] for u in np.linspace(*S.span(B), 6) for w in (74, 80, 87)); ok(f'V 꼬리 {n} 서보 뒤 윗면 살 0.8 넘음', cap > .8, f'가장 얇은 곳 {cap:.2f} mm')
    torque(ok, R, 'V 꼬리', B, V.VT['hf']*V.VT['c'], V.VT['bv']-w0-V.VT['hgap'], 22., 'X08 6.0 V 멈춤 22 N·cm (제조사 표)', V.XH, 0., 6.3)
HORN_LEG = 13.0      # 12-25 혼 쪽 다리 (막대 가운데 ~ 끝). 혼 판 3 + 45도 받침을 지나 둘째 멈춤 튜브 자리까지. 예전 4.55 는 튜브 자리가 없어 팔 쪽 튜브 하나로만 잡혔음
def ROD_LEG(B, s): return HORN_LEG if s < 0 else -HORN_LEG
def wing(ok, R, d=None):
    import v3_params; p = v3_params.read(); D = M.design(p); B, O = S.ailB(); raw = S._raw(); X, Z = p['sparX'], p['sparZ']; cut, cov0 = S.wing_bay(); ys = [M.CUTS[2], M.CUTS[3], 1000.]; hw, ha = S.hinges(-1), S.hinges(1)
    rods = lambda e: M.add(*[M.cyl((M.ROD[0], c-15+e, M._midz(raw, c)), (M.ROD[0], c+15-e, M._midz(raw, c)), M.ROD[1]-.2*(e > 0)) for c in M.CUTS[2:]]); W0 = (raw ^ M.box(0, 600, 560, 1000, -50, 200))-M.add(D['bores'], D['wires'], cut, S.hinge_slots(-1), rods(0)); A0 = M.aileron(M.SRC); L = S.W2L; spar = M.cyl((X, 500, Z), (X, 905, Z), 14)+rods(.5)
    for s, n in ((1, '오른쪽'), (-1, '왼쪽')):
        W, A, cov = W0, M.add(*A0), cov0
        if d is not None:
            m_ = (lambda m: m) if s > 0 else M.mir; ax = (M.UP_R, M.UP_L) if s > 0 else (M.UP_L, M.UP_R); q = []
            for i, (y0, y1) in ((4, ys[:2]), (5, ys[1:])): ref = m_(raw ^ M.box(0, 600, y0, y1, -50, 200)); q.append(m_(fit(stl(d, f'02_날개조각_{n}_{i}of5_세움_x0.75.stl', ax[0] if i == 4 else ax[1]), ref)))
            W = M.add(*q); A = M.add(*[m_(fit(stl(d, f'03_에일러론조각_{n}_{k}_세움_x0.75.stl', ax[0]), m_(a))) for k, a in zip(('안쪽', '바깥쪽'), A0)]); cov = m_(fit(stl(d, f'43_에일러론서보_뚜껑_{n}_PLA100.stl', M.UP_C), m_(cov0)))
        ok(f'에일러론 {n} CA 경첩 {len(S.HINGE["y"])}개 ↔ 날개·에일러론 홈 겹침 0, 스파·맞춤 봉 겹침 0', vol(hw, W) < E and vol(ha, A) < E and vol(hw+ha, spar) < E, f'{vol(hw, W):.4f} / {vol(ha, A):.4f}')
        w = S.wrod(B); y0, y1 = 560., 960.; up = M.add(*[S.arm_solid(B, t).translate([0, 0, q]) for t in (-27, 0, 27) for q in (-1., 1.5)])      # 팔 높이가 서보마다 다름
        P = [(S.axis(y)[0], -S.axis(y)[1], y) for y in (y0, y1)]; zs, xs = M.W_SIG[1], M.W_SIG[0]; e = B['dir']; ub = B['u0']+e*3
        wire = wire_solid([(xs, -zs, 545.), (xs, -zs, 570.), (246., B['v0']+3.5, 575.), (258., B['v0']+3.5, 576.), (267.5, B['v0'], 579.), (267.5, B['v0'], B['wb']+1.5)], 3.0)-S.servo_solid(B)
        q = vol(up, M.add(W.transform(L), cov.transform(L))); ok(f'에일러론 {n} 팔이 1 mm 낮거나 1.5 mm 높아도 (±27도) 판·뚜껑 겹침 0', q < E, f'{q:.4f}')
        if s > 0:
            path = plug_path(W.transform(L)+(M.box(200, 280, -90, -40, 530, 560)-S.wcyl(xs, -zs, 520, 561, 9.)), xs, -zs); ok('에일러론 서보 플러그 (7.6 x 2.6 x 14) 가 신호 길 → 칸 → 밖으로 돌아 나옴', path is not None, '길 찾기: '+str(path))
        run_one(ok, R, f'에일러론 {n}', B, W.transform(L), A.transform(L), cov.transform(L), spar.transform(L), P[0], P[1], S.wrod(B)-ROD_LEG(B, -1), wire, 1.0)
        if s > 0: import pitot as PI; pc = PI.cuts(raw); ok('에일러론 서보 칸 ↔ 피토 칸·선 길 겹침 0 (오른쪽)', vol(cut, pc) < E, f'틈 {cut.min_gap(pc, 60):.1f} mm')
    b = A0[0].bounding_box(); torque(ok, R, '에일러론', B, 350.6-P[0][0], 417., 15.7, '9 g 급 (SG90 1.6 kgf·cm 4.8 V, 흔한 값), 상표 모름, 산 것으로 다시', P[0][0], -S.axis(S.wrod(B))[1])
def plug_path(ob, u0, v0, dims=(7.6, 2.6, 14.0)):
    """플러그를 1 mm / 10도 걸음으로 옮기고 돌려 밖 (밑면) 까지 가는 길을 찾음 (겹침 0.2 mm3 아래, 밖에 가까운 쪽부터). 되면 걸음 수. 신호 길 속 선은 아직 당길 수 있다고 봄."""
    import heapq; base = m3.Manifold.cube(dims, True); C = {}; st = (0, 0, 0, 0, 0); ob = ob ^ M.box(u0-14, u0+24, v0-10, v0+22, 540, 604)
    def free(q):
        if q not in C: C[q] = (base.rotate([0, 0, 15.*q[4]]).rotate([10.*q[3], 0, 0]).translate([u0+q[0], v0+q[1], 553+q[2]]) ^ ob).volume() < .2
        return C[q]
    if not free(st): return None
    Q = [(0, 0, st)]; D = {st: 0}
    while Q and len(C) < 60000:
        q = heapq.heappop(Q)[2]
        if q[1] >= 19: return D[q]
        for i in range(5):
            for d in (1, -1):
                t = list(q); t[i] += d; t = tuple(t)
                if t in D or not -8 <= t[0] <= 18 or t[1] < -7 or not 0 <= t[2] <= 34 or abs(t[3]) > 9 or abs(t[4]) > 6: continue
                if free(t): D[t] = D[q]+1; heapq.heappush(Q, (-3*t[1]-abs(t[3])-min(t[2], 22), len(D), t))
    return None
def torque(ok, R, nm, B, c, L, Ts, src, uH, vH, cont=None):
    lim = B['throw']; H = hinge_moment(.012, c/1e3, L/1e3, lim, Ts); H10 = hinge_moment(.012, c/1e3, L/1e3, 10, Ts); r = link(B, uH, vH, lim)[3]; r1 = link(B, uH, vH, 10)[3]; need = H*1/(1/r) if 0 else H/r
    o = dict(힌지모멘트_최대각_Ncm=round(H, 1), 서보에서_Ncm=round(need, 1), 서보힘=src, 안전율=round(Ts/need, 2), 열도_서보에서_Ncm=round(H10/r1, 1), 연속허용_Ncm=cont, 가정='88 km/h, Ch = 0.012/도 + 0.06, 마찰·막대 기울기 빼고. 추정'); R[nm+' 힌지 힘'] = o; ok(f'{nm} 서보 힘 ÷ 필요한 힘 (88 km/h, 끝까지) 1.5 넘음', Ts/need > 1.5, f"필요 {need:.1f} N·cm, 안전율 {Ts/need:.2f} (추정)")
def run(ok, R, d=None): tail(ok, R, d); wing(ok, R, d)
if __name__ == '__main__':
    sys.stdout.reconfigure(encoding="utf8"); import psutil; psutil.Process().cpu_affinity([0, 1, 2, 3, 4, 5]); psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    C = []; R = {}
    def ok(n, c, v=''): C.append(bool(c)); print('OK  ' if c else 'FAIL', n, '|', v, flush=True)
    run(ok, R, pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1] != '-' else None); print(json.dumps(R, ensure_ascii=False)); print(len(C), '항목, 실패', C.count(False))
    if len(sys.argv) > 2: json.dump(dict(결과=R, 항목=len(C), 실패=C.count(False)), open(sys.argv[2], 'w', encoding='utf8'), ensure_ascii=False, indent=1)
