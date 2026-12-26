"""바깥 날개 (y 411 ~ 1000), 에일러론, V 꼬리 판, 러더베이터: 실제 출력용 CAD.
python make_wingtail.py [-n 이름일부]  ->  step/*.step, stl/*.stl (출력 자세), out/air.pkl (비행기 자리 그물, 검사용), out/meta.json
좌표 = concept_thin 보기 좌표 (x 뒤, y 오른쪽, z 위, mm). 오른쪽을 만들고 왼쪽은 y 거울."""
import sys, json, pathlib, pickle, datetime, math, numpy as np
HERE = pathlib.Path(__file__).resolve().parent; CT = HERE.parents[1]; sys.path[:0] = [str(HERE), str(CT)]
import geom as G; from wt_lib import *
C = json.load(open(HERE/'params.json', encoding='utf8'))
W, T_, SV, HI, HN, PT = (C[k] for k in ('wing', 'tail', 'servo', 'hinge', 'horn', 'pitot'))
# ---------------------------------------------------------------- 날개 단면 (비틀림 포함)
SA, SB = map(np.array, W['spar_axis'])
def twist(y): return W['washout']*max(0., (abs(y)-W['twist_y0'])/(1000-W['twist_y0']))
def spar(y): return SA+(SB-SA)*(y-SA[1])/(SB[1]-SA[1])
def tw(P, y, a=None):      # 앞전이 내려가는 쪽으로 바깥 스파 축 둘레 회전
    a = np.radians(twist(y) if a is None else a); o = spar(y); X, Z = P[:, 0]-o[0], P[:, 1]-o[2]; return np.c_[o[0]+X*np.cos(a)-Z*np.sin(a), np.full(len(P), float(y)), o[2]+X*np.sin(a)+Z*np.cos(a)]
def wsec(y, k=1., a=None):      # 위, 아래 (앞전 -> 뒷전). k = 두께 배율 (끝 빗면)
    le, c, tc = G.at(y); up, lo = G.foil(y, tc); u = G.U.copy(); up, lo = up.copy(), lo.copy(); up[-1], lo[-1] = up[-2], lo[-2]      # 원본은 마지막 0.16 mm 에서 두께 0 으로 닫힘 -> 잘린 뒷전으로
    m, h = (up+lo)/2, (up-lo)/2; f = np.clip(k+(1-k)*np.clip((u-.6)/.35, 0, 1), 0, 1); return [tw(np.c_[le+u*c, G.ZW+c*(m+s*h*f)], y, a) for s in (1, -1)]
def wat(y, u):      # 겉면 위·아래 점
    return [np.array([np.interp(u, G.U, s[:, i]) for i in range(3)]) for s in wsec(y)]
def dist_axis(S, p): q = S[(S[:, 0] > p[0]-30) & (S[:, 0] < p[0]+30)]; t = np.linspace(0, 1, 400); r = np.vstack([a+(b-a)*t[:, None] for a, b in zip(q[:-1], q[1:])]); return np.linalg.norm(r-p, axis=1).min()
# ---------------------------------------------------------------- V 판 단면 (판 자리: u = x, v = 아랫면 쪽 +, w = 판 길이)
def yt(x, tc): return 5*tc*(.2969*np.sqrt(x)-.126*x-.3516*x**2+.2843*x**3-.1036*x**4)
UT = (1-np.cos(np.linspace(0, np.pi, 61)))/2
def tle(w): s = w/T_['b']; return T_['xr']+(T_['xt']-T_['xr'])*s, T_['cr']+(T_['ct']-T_['cr'])*s
def thalf(u, c):      # 뒷전은 T_['te'] 두께로 (끝 0 은 못 뽑음), 매끈하게 이음
    a, b, k = yt(u, T_['tc'])*c, T_['te']/2, .25; h = np.maximum(k-np.abs(a-b), 0)/k; return np.where(u < .3, a, np.maximum(a, b)+h**3*k/6)
def tsec(w, k=1.):
    x, c = tle(w); h = thalf(UT, c)*np.clip(k+(1-k)*np.clip((UT-.6)/.35, 0, 1), 0, 1); return [np.c_[x+UT*c, s*h, np.full(len(UT), float(w))] for s in (-1, 1)]      # 위 (v -), 아래 (v +)
_g = math.radians(T_['G']); _i = math.radians(T_['inc'])
_R = np.array([[1, 0, 0], [0, math.sin(_g), math.cos(_g)], [0, -math.cos(_g), math.sin(_g)]]); _Ry = np.array([[math.cos(_i), 0, math.sin(_i)], [0, 1, 0], [-math.sin(_i), 0, math.cos(_i)]])      # inc -1: 앞쪽 (x 작은 쪽) 이 내려감
_pv = np.array(T_['pivot'], float); TM = np.c_[_Ry@_R, _Ry@(np.array([0, 0, T_['z']])-_pv)+_pv]
def t2a(P): return np.atleast_2d(P)@TM[:, :3].T+TM[:, 3]
# ---------------------------------------------------------------- 경첩
class Hinge:
    """Ø2 봉 경첩. 움직이는 면 = 둥근 앞코 (원뿔), 고정 면 = 오목 홈, 마디는 45도 빗면이라 세워 뽑아도 안 처짐."""
    def __init__(s, p0, p1, R0, R1, knuck, slab, lim): s.L = np.linalg.norm(p1-p0); s.F = Frame(p0, [1, 0, 0], p1-p0); s.R0, s.R1, s.kn, s.slab, s.lim = R0, R1, knuck, slab, lim; s.p0, s.p1 = p0, p1
    def R(s, z): return s.R0+(s.R1-s.R0)*z/s.L
    def cone(s, d, z0=-20, z1=20): a, b = z0, s.L+z1; return s.F.cyl((0, 0, a), (0, 0, b), 2*(s.R(a)+d), 2*(s.R(b)+d))
    def behind(s, k, z0=-30, z1=30):      # 축 뒤 (X > -k R) 전부
        a, b = z0, s.L+z1; return s.F.poly_xz([(-k*s.R(a), a), (-k*s.R(b), b), (150, b), (150, a)], -60, 60)
    def hw(s, X): return HI['knuckle_half']-X
    def knuckle(s, z):
        R = s.R(z); rk = R-HI['rk']; x0 = -R-HI['gap']-3; pr = s.F.poly_xz([(x0, z-s.hw(x0)), (rk, z-s.hw(rk)), (rk, z+s.hw(rk)), (x0, z+s.hw(x0))], -30, 30)
        q = rk*.45; core = s.F.poly_xy([(x0, -rk), (0, -rk), (q, -rk*.89), (rk*.89, -q), (rk*.89, q), (q, rk*.89), (0, rk), (x0, rk)], z-40, z+40); return common(pr, core)
    def notch(s, z):
        R = s.R(z); rk = R-HI['rk']; x0, x1, e = -R-2, rk+HI['notch_x'], HI['notch_z']; return s.F.poly_xz([(x0, z-s.hw(x0)-e), (x1, z-s.hw(x1)-e), (x1, z+s.hw(x1)+e), (x0, z+s.hw(x0)+e)], -30, 30)
    def bore(s, z0, z1, d): return s.F.cyl((0, 0, z0), (0, 0, z1), d)
    def solidzone(s, z): R = s.R(z); return s.F.box(-R-HI['gap']-5, R+3, -12, 12, z-9, z+9)
# ---------------------------------------------------------------- 서보 칸
class Bay:
    """KST X08 V6 를 눕힌 칸. X 뒤, Y 아래(밖), Z 길이 방향. 원점 = 뚜껑 바깥 면 위, 몸통 앞 끝, 몸통 윗면 (축 쪽) 높이."""
    def __init__(s, lower, Z, zt):      # lower(x) -> 아랫면 점 (z = zt 에서)
        xs = SV['x']; q = np.linspace(xs-6, xs+30, 25); P = np.array([lower(x) for x in q]); n = np.polyfit(np.linalg.norm(P-P[0], axis=1), np.zeros(25), 1); c = P.mean(0); d = np.linalg.svd(P-c)[2][0]; d = d*np.sign(d[0]); f = Frame(c, d, Z); off = ((np.array([lower(xs)])-f.o)@f.X)[0]
        s.F = Frame(f.p(off, 0, 0), f.X, Z); s.dev = float(np.abs((P-c)@f.Y).max())
    def b(s, x0, x1, d0, d1, z0, z1): return s.F.box(x0, x1, -d1, -d0, z0, z1)
    def scr(s): return [(0., SV['zs0']), (23.5, SV['zs0']), (0., SV['zs1']), (23.5, SV['zs1'])]
    def cuts(s):
        t, g = SV['hatch_t'], .2; x0, x1, z0, z1 = -5.2, 28.7, -25.4, SV['z_out']; ch = 5.; D = t+.3+8+.6
        pocket = s.F.poly_xz([(x0, z0), (x1, z0), (x1, z1-ch), (x1-ch, z1), (x0+ch, z1), (x0, z1-ch)], -D, 8)
        rec = s.b(-8.4-g, 31.9+g, -8, t+.1, SV['zs0']-4.5-g, SV['zs1']+4.0+g)
        return [fuse(pocket, rec)]+[s.F.cyl((x, 0, z), (x, -SV['scr_deep'], z), SV['scr_pilot']) for x, z in s.scr()]
    def hatch(s):
        t = SV['hatch_t']; h = s.b(-8.4, 31.9, 0, t, SV['zs0']-4.5, SV['zs1']+4.0); zl = -6.35; c = t+.3+4
        h = fuse(h, s.b(-4.7, -.3, t-.5, t+8.3, zl-6.5, zl), s.b(23.8, 28.2, t-.5, t+8.3, zl-6.5, zl), s.poly_gus(-4.7, -.3, zl), s.poly_gus(23.8, 28.2, zl))
        k = [s.F.cyl((x, -(c+q), zl+1), (x, -(c+q), zl-6), 1.2) for x in (-1.5, 25.) for q in (-2.5, 2.5)]
        k += [s.F.cyl((x, 2, z), (x, -t-1, z), 2.4) for x, z in s.scr()]+[s.F.cyl((x, .3, z), (x, -1.15, z), 4.9, 2.) for x, z in s.scr()]
        k += [s.b(6.14-9.5, 6.14+9.5, -3, t+1, .6, 6.0)]      # 서보 팔 틈
        return one(cut(h, *k))
    def poly_gus(s, x0, x1, zl): t = SV['hatch_t']; return prism([s.F.p(x0, -t+.4, zl-6.3), s.F.p(x0, -t+.4, zl-10.5), s.F.p(x0, -t-4.5, zl-6.3)], s.F.X*(x1-x0))
    def bosses(s): return [s.F.cyl((x, -1.8, z), (x, -SV['scr_deep']-.8, z), 7.) for x, z in s.scr()]
    def servo(s):
        t = SV['hatch_t']; a = t+.3; return fuse(s.b(0, 23.5, a, a+8, -16.8, 0), s.b(-3, 26.5, a, a+8, -6.25, -5.25), s.b(14.5, 23., a+.3, a+7.7, -21.25, -16.7), s.F.cyl((6.14, -a-4, -.1), (6.14, -a-4, 3.2), 4.))
    def shaft(s): return (6.14, -(SV['hatch_t']+.3+4))
    def arm(s, ang):      # 아래로 뻗은 팔 (가정: 구멍까지 SV['arm']). ang + = 뒤로
        x, y = s.shaft(); e = (x+SV['arm']*math.sin(ang), y+SV['arm']*math.cos(ang)); z0, z1 = 1.6, 3.6
        d = unit(np.array(e)-(x, y)); n = np.array([-d[1], d[0]]); p = np.array([x, y]); q = np.array(e); return fuse(s.F.cyl((x, y, z0), (x, y, z1), 6.5), s.F.cyl((*e, z0), (*e, z1), 4.), s.F.poly_xy([p+n*2.6, q+n*2, q-n*2, p-n*2.6], z0, z1)), s.F.p(*e, 2.6)
# ---------------------------------------------------------------- 혼 (에일러론·러더베이터 같은 모양)
def horn_poly(R): return [(3.6, -.4), (13., -.4), (13., R-.2), (13., R+.4), (2.2, HN['holes'][1]+1.6), (.8, HN['holes'][1]+2.3), (-1., HN['holes'][1]+2.3), (-2.4, HN['holes'][1]+.6), (-2.2, HN['holes'][1]-1.2), (-1.9, HN['holes'][0]-1.2), (3.6, R+.9)]
def horn(H, z, R): h = H.F.poly_xy(horn_poly(R), z-1, z+1); return one(cut(h, *[H.F.cyl((0, y, z-3), (0, y, z+3), HN['hole_d']) for y in HN['holes']]))
def horn_slot(H, z): return H.F.box(3.4, 13.2, -.7, 30, z-1.1, z+1.1)
def horn_zone(H, z): return H.F.box(1.6, 16.5, -9, 9, z-4, z+4)
PART, MODS, REF, META = {}, {}, {}, dict(made=datetime.datetime.now().isoformat(timespec='seconds'), params=C)
def ring(a, b, d, t): return cyl(a, b, d+2*t)
# ================================================================ 날개
def wing():
    Y = W['cuts']; a0, a1 = W['ail']; g = W['ail_end_gap']; hp = lambda y: sum(wat(y, W['ail_u']))/2; p0, p1 = hp(a0), hp(a1)
    rad = lambda p, y: min(dist_axis(s, p) for s in wsec(y))-.05; H = Hinge(p0, p1, rad(p0, a0), rad(p1, a1), [], None, None); H.zy = lambda y: (y-p0[1])/H.F.Z[1]
    kn = [H.zy(y) for y in W['knuckles']]; zt = W['servo_y']; low = lambda x: np.array([x, zt, np.interp(x, wsec(zt)[1][:, 0], wsec(zt)[1][:, 2])]); SV['x'] = W['servo_x']; B = Bay(low, [0, 1, 0], zt); zh = H.zy(zt+2.6); Rh = H.R(zh)
    ds = unit(SB-SA); at_y = lambda q, y: q+ds*(y-q[1])/ds[1]; tip = 1000.
    # 구멍
    in_ = W['inner']; I0, I1 = V(in_['x'], 380, in_['z']), V(in_['x'], in_['y1']+1.2, in_['z']); bi = cyl(I0, I1, in_['D']+W['fit']); bo = cyl(spar(380), spar(W['spar_end']+1.5), W['spar_D']+W['fit'])
    chS = path([np.array(p) for p in W['ch_servo']], W['ch_d']); chP = path([np.array(p) for p in W['ch_pitot']], W['ch_p_d'])
    pins = []; pinz = []; META['pins'] = []
    for yc in Y[1:-1]+([Y[0]] if W['root_pins'] else []):
        for u in W['pin_u'][str(yc)]:
            a, b = wat(yc, u); c = (a+b)/2+np.array([0, 0, W['pin_dz']]); L = W['pin_L']/2+.6; pd = V(0, 1, 0) if yc == Y[0] else ds      # 뿌리 면은 안쪽 스파 (y 방향) 를 따라 끼움
            pins.append(cyl(c-pd*L, c+pd*L, W['pin_D']+.3)); pinz.append(cyl(c-pd*(L+1.5), c+pd*(L+1.5), W['pin_D']+4.3)); META['pins'].append(c.round(2).tolist()); REF[f'pin_{yc:.0f}_{u}'] = cyl(c-pd*W['pin_L']/2, c+pd*W['pin_L']/2, W['pin_D'])
    rod0, rod1 = H.zy(a0+g+3.5), H.zy(tip+2); rodW = H.bore(-1, rod1, HI['d_fix']); rodA = H.bore(rod0, rod1, HI['d_mov'])
    REF['inner_spar'] = cyl(V(in_['x'], 412, in_['z']), V(in_['x'], in_['y1'], in_['z']), in_['D']); REF['outer_spar'] = cyl(spar(412), spar(W['spar_end']), W['spar_D']); REF['ail_rod'] = H.bore(rod0+1, H.zy(tip-1.5), HI['d']); META['ail_rod_len'] = H.zy(tip-1.5)-rod0-1; REF['servo_w'] = B.servo()
    # 에일러론 자리
    ay = lambda y0, y1: box((100, y0, -100), (600, y1, 200)); gone = common(ay(a0, a1), fuse(H.behind(HI['lip']), H.cone(HI['gap']))); knk = [H.knuckle(z) for z in kn]
    for i, (y0, y1) in enumerate(zip(Y[:-1], Y[1:])):
        S = [section_wire(*wsec(y0)), section_wire(*wsec(y1))]
        if i == len(Y)-2: b = W['tip_bevel']; S = [S[0], section_wire(*wsec(tip-b)), section_wire(*wsec(tip, W['tip_k']))]
        O = loft(S); body = cut(O, gone); me = [k for k, y in zip(knk, W['knuckles']) if y0 < y < y1]
        if me: body = fuse(body, *[common(k, O) for k in me])
        T = [bo, rodW]+pins+([bi] if i == 0 else [])+([*chS, *B.cuts()] if i == 0 else [])
        for s in ('R', 'L') if (i < 2) else ('R',):
            t = T+(chP if s == 'R' and i < 2 else [])+(pitot_cuts(O) if s == 'R' and i == 1 else []); q = one(cut(body, *t)); PART[f'W{i+1}_{s}'] = q
            m = [(f'pin{j}', z, 'ring') for j, z in enumerate(pinz)]+[(f'knuckle{j}', H.solidzone(z), 'solid') for j, (z, y) in enumerate(zip(kn, W['knuckles'])) if y0 < y < y1]
            if i == 0:
                R = W['recv']; w0, w1 = R['y'], R['y']+R['L']; m += [('recv_in', cyl(V(in_['x'], w0, in_['z']), V(in_['x'], w1, in_['z']), in_['D']+.4+2*R['t']), 'solid'), ('recv_out', cyl(spar(w0), spar(w1), W['spar_D']+.4+2*R['t']), 'solid'), ('recv_web', box((in_['x']+8, w0, 73.5-R['web']/2), (spar(w0)[0]-6, w1, 73.5+R['web']/2)), 'solid')]+[(f'boss{j}', b, 'solid') for j, b in enumerate(B.bosses())]
            if i == 1 and s == 'R': m += pitot_mods(O)
            MODS[f'W{i+1}_{s}'] = m
        if i == 2: PART['W3_L'] = PART['W3_R']; MODS['W3_L'] = MODS['W3_R']
        if i == 0: PART['SERVO_HATCH_R'] = PART['SERVO_HATCH_L'] = B.hatch()
        print('W', i+1, flush=True)
    # 에일러론
    ym = W['ail_cut']; hy = zt+2.6
    for n, y0, y1 in (('A1', a0+g, ym), ('A2', ym, a1-g)):
        O = loft([section_wire(*wsec(y0)), section_wire(*wsec(y1))]); aft = common(O, H.behind(0)); nose = common(H.cone(0), ay(y0, y1)); nose = common(nose, H.F.box(-20, 3, -20, 20, -40, H.L+40)); q = fuse(aft, common(nose, loft([section_wire(*wsec(y0-2)), section_wire(*wsec(y1+2))])))
        c = [rodA]+[H.notch(z) for z in kn]+([horn_slot(H, zh)] if y0 < hy < y1 else []); zz = []
        for x in W['ail_pins']:
            z = H.zy(ym); R = H.R(z); sx = common(O, H.F.box(x-.05, x+.05, -20, 20, z-1.5 if n == 'A1' else z+.5, z-.5 if n == 'A1' else z+1.5)); g_ = GProp_GProps(); BRepGProp.VolumeProperties_s(sx, g_); m = H.F.local([g_.CentreOfMass().X(), g_.CentreOfMass().Y(), g_.CentreOfMass().Z()]); L = W['ail_pin_L']/2+.6
            c.append(H.F.cyl((x, m[1], z-L), (x, m[1], z+L), HI['d']+.3)); zz.append((f'pin{x}', H.F.cyl((x, m[1], z-L-1), (x, m[1], z+L+1), 6.), 'ring'))
            if n == 'A1': REF[f'ail_pin_{x}'] = H.F.cyl((x, m[1], z-L+.6), (x, m[1], z+L-.6), HI['d'])
        for s in 'RL': PART[f'{n}_{s}'] = one(cut(q, *c)); MODS[f'{n}_{s}'] = zz+([('horn', horn_zone(H, zh), 'solid')] if y0 < hy < y1 else [])
    PART['HORN_A_R'] = PART['HORN_A_L'] = horn(H, zh, Rh); print('A', flush=True)
    META['wing'] = dict(hinge=[p0.tolist(), p1.tolist()], R=[H.R0, H.R1], horn_z=zh, hatch_dev=B.dev); return H, B, zh
def pitot_box(d=0.):
    y, z = PT['y'], PT['z']; return box((PT['xsock'], y-PT['hy']-d, z-PT['hz']-d), (PT['xr']+d, y+PT['hy']+d, z+PT['hz']+d)), box((PT['xsock'], y+PT['hy']-1, z-PT['lug_z'][0]-d), (PT['xr']+d, y+PT['lug_y']+d, z+PT['lug_z'][1]+d))
def pitot_le(d=0.): y = PT['y']; return box((PT['xsock']-30, y-PT['hy']-d, 40), (PT['x_le']+d, y+PT['lug_y']+d, 100))      # 앞전 토막은 날개 대신 꽂이가 가짐 (날 끝처럼 얇은 살이 안 생기게)
def pitot_cuts(O): y, z = PT['y'], PT['z']; sx, sy = PT['scr']; return [*pitot_box(.15), pitot_le(.15), cyl((sx, y+sy, z-20), (sx, y+sy, z-2), 2.3)]
def pitot_mods(O): y, z = PT['y'], PT['z']; a = box((PT['xsock']-20, y-PT['hy']-1.6, z-PT['hz']-1.6), (PT['xr']+1.6, y+PT['lug_y']+1.6, z+PT['hz']+1.6)); return [('pitot', a, 'dense')]
def pitot(O):      # 꽂이 위·아래 반쪽 (옛 26_ 부품과 같은 방식). 관 치수는 사진 추정값 (tools/pitot.py)
    y, z, hy, hz = PT['y'], PT['z'], PT['hy'], PT['hz']; bx, by, bz = PT['body']; xw, xf = PT['xw'], PT['xf']; a, l = pitot_box(0.); core = common(a, box((xw, 0, 0), (999, 999, 999))); l = common(l, O); le = common(O, pitot_le())
    q = lambda x, h, v: section_rect(x, y, z, h, v); nose = loft([q(xf, 3.6, 3.6), q(xw, hy, hz)]); mid = box((xw-.01, y-hy, z-hz), (PT['xsock']+.5, y+hy, z+hz)); H = fuse(nose, mid, core, l, le)
    c = [cyl((xf-5, y, z), (xw+1, y, z), PT['tube']+.3), box((PT['xb'], y-by/2, z-bz/2), (PT['xb']+bx, y+by/2, z+bz/2)), box((PT['xb']+bx-.5, y-by/2, z-bz/2), (PT['xr']+5, y+by/2, z+bz/2)), cyl((PT['scr'][0], y+PT['scr'][1], z-20), (PT['scr'][0], y+PT['scr'][1], z+3), 1.7)]
    H = cut(H, *c); PART['PITOT_TOP'] = one(common(H, box((0, 0, z), (999, 999, 200)))); PART['PITOT_BOT'] = one(common(H, box((0, 0, 0), (999, 999, z))))
    REF['pitot_body'] = box((PT['xb']+.2, y-by/2+.2, z-bz/2+.2), (PT['xb']+bx-.7, y+by/2-.2, z+bz/2-.2)); REF['pitot_tube'] = cyl((PT['xb']+1-PT['expo'], y, z), (PT['xb']+1, y, z), PT['tube'])
def section_rect(x, y, z, h, v): m = BRepBuilderAPI_MakePolygon(); [m.Add(P3((x, y+a, z+b))) for a, b in ((-h, -v), (h, -v), (h, v), (-h, v))]; m.Close(); return m.Wire()
# ================================================================ V 꼬리
def tail():
    s0, s1, sm = T_['joint'], T_['b'], T_['cut']; hx = lambda w: tle(w)[0]+T_['hinge_u']*tle(w)[1]; p0, p1 = V(hx(s0), 0, s0), V(hx(s1), 0, s1)
    rad = lambda w: min(dist_axis(s, V(hx(w), 0, w)) for s in tsec(w))-.05; H = Hinge(p0, p1, rad(s0), rad(s1), [], None, None); H.zy = lambda w: (w-s0)/H.F.Z[2]; kn = [H.zy(w) for w in T_['knuckles']]
    zt = T_['servo_w']; SV['x'] = T_['servo_x']; low = lambda x: V(x, np.interp(x, tsec(zt)[1][:, 0], tsec(zt)[1][:, 1]), zt); B = Bay(low, [0, 0, 1], zt); zh = H.zy(zt+2.6); Rh = H.R(zh); lay = lambda w0, w1: box((700, -100, w0), (1200, 100, w1)); tb = T_['tip_bevel']
    def outer(w0, w1): return loft([section_wire(*tsec(w0))]+([section_wire(*tsec(s1-tb)), section_wire(*tsec(s1, T_['tip_k']))] if w1 >= s1 else [section_wire(*tsec(w1))]))
    rod0, rod1 = H.zy(s0+2.5), H.zy(s1+3); knk = [H.knuckle(z) for z in kn]; gone = fuse(H.behind(HI['lip']), H.cone(HI['gap'])); r = T_['rod']; pn = T_['pin']; ch = T_['ch']
    srv = {}
    for sd in 'RL':
        rx = r['x'+sd]; cc = [cyl((rx, 0, s0-5), (rx, 0, r['w1']+1), r['D']+T_['fit']), cyl((pn['x'], 0, s0-5), (pn['x'], 0, s0+pn['in']+.6), pn['D']+.3), *path([V(*p) for p in ch], T_['ch_d']), H.bore(-5, rod1, HI['d_fix']), *B.cuts(), *screw_cuts(s0)]
        for x in T_['mid_pins']: cc.append(cyl((x, 0, sm-W['pin_L']/2-.6), (x, 0, sm+W['pin_L']/2+.6), W['pin_D']+.3))
        for i, (w0, w1) in enumerate(((s0, sm), (sm, s1))):
            O = outer(w0, w1); b = cut(O, gone); me = [k for k, w in zip(knk, T_['knuckles']) if w0 < w < w1]; b = fuse(b, *[common(k, O) for k in me]); PART[f'V{i+1}_{sd}'] = one(cut(b, *cc))
            m = [(f'knuckle{j}', H.solidzone(z), 'solid') for j, (z, w) in enumerate(zip(kn, T_['knuckles'])) if w0 < w < w1]+[(f'mpin{x}', cyl((x, 0, sm-W['pin_L']/2-2), (x, 0, sm+W['pin_L']/2+2), W['pin_D']+4.3), 'ring') for x in T_['mid_pins']]
            if i == 0: m += [('root', lay(s0, s0+T_['root_dense'][0]), 'root')]+[(f'boss{j}', b_, 'solid') for j, b_ in enumerate(B.bosses())]+screw_mods(s0)
            MODS[f'V{i+1}_{sd}'] = m
        REF['panel_rod_'+sd] = cyl((rx, 0, r['w0']), (rx, 0, r['w1']), r['D']); REF['panel_pin_'+sd] = cyl((pn['x'], 0, s0-pn['out']), (pn['x'], 0, s0+pn['in']), pn['D'])
    for x in T_['mid_pins']: REF[f'tail_mpin_{x}'] = cyl((x, 0, sm-W['pin_L']/2), (x, 0, sm+W['pin_L']/2), W['pin_D'])
    REF['tail_rod'] = H.bore(rod0+1, H.zy(s1-1.5), HI['d']); META['tail_rod_len'] = H.zy(s1-1.5)-rod0-1; REF['servo_t'] = B.servo(); PART['TAIL_HATCH_R'] = PART['TAIL_HATCH_L'] = B.hatch(); rm = T_['rud_cut']; hw = zt+2.6
    for n, w0, w1 in (('D1', s0+T_['rud_gap'], rm), ('D2', rm, s1)):
        O = outer(w0, w1); aft = common(O, H.behind(0)); big = outer(w0-2, s1) if w1 >= s1 else outer(w0-2, w1+2); nose = common(common(H.cone(0), lay(w0, w1)), H.F.box(-20, 3, -20, 20, -40, H.L+40)); q = fuse(aft, common(nose, big)); z = H.zy(rm)
        c = [H.bore(rod0, rod1, HI['d_mov'])]+[H.notch(k) for k in kn]+[H.F.cyl((x, 0, z-W['ail_pin_L']/2-.6), (x, 0, z+W['ail_pin_L']/2+.6), HI['d']+.3) for x in T_['rud_pins']]+([horn_slot(H, zh)] if w0 < hw < w1 else [])
        for sd in 'RL': PART[f'{n}_{sd}'] = one(cut(q, *c)); MODS[f'{n}_{sd}'] = [(f'pin{x}', H.F.cyl((x, 0, z-W['ail_pin_L']/2-1.6), (x, 0, z+W['ail_pin_L']/2+1.6), 6.), 'ring') for x in T_['rud_pins']]+([('horn', horn_zone(H, zh), 'solid')] if w0 < hw < w1 else [])
    for x in T_['rud_pins']: REF[f'rud_pin_{x}'] = H.F.cyl((x, 0, H.zy(rm)-W['ail_pin_L']/2), (x, 0, H.zy(rm)+W['ail_pin_L']/2), HI['d'])
    PART['HORN_T_R'] = PART['HORN_T_L'] = horn(H, zh, Rh); META['tail'] = dict(hinge=[p0.tolist(), p1.tolist()], R=[H.R0, H.R1], horn_z=zh, hatch_dev=B.dev, TM=TM.tolist()); print('T', flush=True); return H, B, zh
def screw_cuts(s0):
    k = T_.get('tongue')
    if not k: return []
    o = [box((k['x0']-.2, -k['t']/2-.2, s0-1), (k['x1']+.2, k['t']/2+.2, s0+k['L']+.5))]; x, w = k['scr']; v = np.interp(x, tsec(w)[1][:, 0], tsec(w)[1][:, 1]); return o+[cyl((x, -v+.9, w), (x, v+3, w), 3.4), cyl((x, v+.4, w), (x, v-1.6, w), 6.8, 3.)]
def screw_mods(s0): return []
TAILP = ('V', 'D', 'TAIL_', 'HORN_T')
UPR = {'up': lambda s: np.array([[1, 0, 0], [0, 0, 1], [0, -1, 0]]) if s < 0 else np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]])}
def main():
    (HERE/'step').mkdir(exist_ok=True); (HERE/'stl').mkdir(exist_ok=True); (HERE/'out').mkdir(exist_ok=True); pat = sys.argv[2] if '-n' in sys.argv else ''
    WG = wing(); pitot(loft([section_wire(*wsec(W['cuts'][1])), section_wire(*wsec(W['cuts'][2]))])); TG = tail(); AIR, LOC, MOD, FR = {}, {}, {}, {}
    # 출력 자세: 행렬 (행 = 출력 x, y, z). 날개·에일러론·꼬리 = 길이 방향이 위
    up_w, dn_w = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], float), np.array([[1, 0, 0], [0, 0, 1], [0, -1, 0]], float); M_ = np.diag([1, -1, 1.])      # 날개 y -> 위 / y -> 아래
    def frame_rot(F, up): X, Y, Z = F.X, F.Y, F.Z; return np.array([X, Z, -Y]) if up == 'in' else np.array([X, Y, Z])      # 뚜껑: 바깥 면이 바닥 / 혼: 옆면이 바닥
    for n, s in PART.items():
        t = n.startswith(TAILP); left = n.endswith('_L'); H, B, zh = TG if t else WG; assert valid(s), n
        if n[0] == 'W': o = 'dn' if n[1] == '3' else 'up'; R = up_w if o == 'up' else dn_w
        elif n[0] == 'A': o = 'dn' if n[1] == '1' else 'up'; R = dn_w if o == 'dn' else up_w      # 두 조각 모두 맞댄 면이 바닥
        elif n[0] in 'V': R = np.eye(3)
        elif n[0] == 'D': R = np.diag([1, -1, -1.]) if n[1] == '1' else np.eye(3)
        elif 'HATCH' in n: R = frame_rot(B.F, 'in')
        elif 'HORN' in n: R = frame_rot(H.F, 'z')
        elif n == 'PITOT_TOP': R = np.eye(3)
        else: R = np.diag([1, -1, -1.])
        if left:      # 거울 뒤의 출력 자세: 같은 위 방향, 오른손 좌표 유지
            R = np.diag([1, -1, 1.])@R@(np.eye(3) if t else M_); 
        # 비행기 자리
        a = move(s, TM) if t else s; a = mirror_y(a) if left else a
        # 출력용 모양: 꼬리는 판 자리 (왼쪽은 v 거울), 나머지는 비행기 자리
        Mv = np.eye(4)[:3]
        if t and left: base = mirror_y(s); R = R@M_
        elif left: base = a
        else: base = s
        assert np.linalg.det(R) > 0, n
        m = mesh(base); m.vertices = m.vertices@R.T; off = -np.array([*m.bounds.mean(0)[:2], m.bounds[0][2]]); m.apply_translation(off)
        if not m.is_watertight: print('!! 안 닫힘', n)
        am = mesh(a); AIR[n] = (np.asarray(am.vertices), np.asarray(am.faces)); LOC[n] = (R, off); m.export(HERE/f'stl/{n}.stl')
        MOD[n] = []
        for mn, ms, mc in MODS.get(n, []):
            c = common(ms, s)
            if not solids(c) or vol(c) < 3: continue
            q = mesh(mirror_y(ms) if left else ms, .05, .3); q.vertices = q.vertices@R.T+off; MOD[n].append((mn, np.asarray(q.vertices), np.asarray(q.faces), mc))
        step(a, n); print(f'{n:14s}', m.extents.round(1), round(m.volume/1000, 2), 'cm3', m.is_watertight, flush=True)
    RF = {}
    for n, s in REF.items():
        t = n.startswith(('tail_', 'panel_', 'servo_t', 'rud_')); q = mesh(move(s, TM) if t else s); RF[n] = (np.asarray(q.vertices), np.asarray(q.faces))
    # 움직임 검사용: 경첩 축, 팔, 혼 구멍
    mv = {}
    for k, (H, B, zh), t in (('wing', WG, 0), ('tail', TG, 1)):
        f = (lambda p: t2a(p)[0]) if t else (lambda p: np.asarray(p)); r = (lambda v: TM[:, :3]@v) if t else (lambda v: np.asarray(v)); sh = B.shaft(); mv[k] = dict(p=f(H.p0), axis=r(H.F.Z), shaft=f(B.F.p(*sh, 2.6)), shaft_axis=r(B.F.Z), down=r(B.F.Y), aft=r(B.F.X), arm=SV['arm'], holes=[f(H.F.p(0, h, zh)) for h in HN['holes']], arm0=(lambda m: (np.asarray(m.vertices), np.asarray(m.faces)))(mesh(move(B.arm(0.)[0], TM) if t else B.arm(0.)[0])))
    pickle.dump(dict(air=AIR, loc=LOC, mods=MOD, ref=RF, move=mv), open(HERE/'out/air.pkl', 'wb')); META['pins_n'] = len(META['pins']); (HERE/'out/meta.json').write_text(json.dumps(META, ensure_ascii=False, indent=1, default=float), encoding='utf8')
def step(s, n):
    from OCP.STEPControl import STEPControl_Writer, STEPControl_AsIs; from OCP.Interface import Interface_Static; from OCP.Message import Message, Message_Gravity
    for p in Message.DefaultMessenger_s().Printers(): p.SetTraceLevel(Message_Gravity.Message_Fail)
    w = STEPControl_Writer(); w.Transfer(s, STEPControl_AsIs); w.Write(str(HERE/f'step/{n}.step'))
if __name__ == '__main__': main()
