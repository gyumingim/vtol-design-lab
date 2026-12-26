"""이음·맞춤 봉·경첩 손 검산 -> strength.json. python strength.py
하중: 100 km/h 에서 조종면 25도 끝까지 (1 g), layout.py 의 '당김 3.8 g' (돌풍 대신 쓰는 경우), 둘이 함께 (참고).
조종면 힘은 얇은 날개 이론 그대로 (실제 25도에서는 이보다 작음 = 안전쪽). 날개 끝에서 양력이 줄어드는 것은 양력 몫만 0.5~1 배로 넣어 나쁜 쪽.
세기와 합격선은 concept_thin/joints.py 와 같음: PLA 20, 층 사이 전단 11.4, 에폭시 1.25 (5 x 붙은 넓이 50 % / 집중 2배), 카본 200 (비틀림 전단 50)."""
import json, math, sys, datetime, pathlib, numpy as np, make_wingtail as K, walls
G, C, HERE = K.G, K.C, pathlib.Path(__file__).resolve().parent; W, T, HI = C['wing'], C['tail'], C['hinge']; L = json.load(open(HERE.parents[1]/'layout.json', encoding='utf8')); from joints import PLA, SH, EP, TC; CF = 200.
Q = .5*1.225*(100/3.6)**2; DEL = math.radians(25); g0 = 9.81; M_ = L['result']['mass']/1e3; WALL = .5; GLW = .5      # 풀 폭 = 바깥 벽 한 줄만 (가운데 덮인 면은 안 셈)
def flap(E): c = 1-2*(1-E); s = math.sqrt(1-c*c); th = math.acos(c); return 2*(math.pi-th+s), -.5*s*(1-c)      # dcl/d각, dcm(c/4)/d각 (라디안)
# 계산에 쓰는 살 두께. 만든 형상에서 잰 값 (walls.py) 보다 두꺼우면 끝에서 실패한다
USE = {'에일러론 마디': [1.8, 1.7, 1.65, 1.55, 1.4], '러더베이터 마디': [1.65, 1.55, 1.45, 1.35, 1.2], '에일러론 마디 위아래': [3.05, 2.85, 2.65, 2.4, 2.2], '러더베이터 마디 위아래': [2.7, 2.4, 2.3, 2.05, 1.75], '안쪽 스파 고리': 2.4, 'V2 봉 구멍': 1.15, '바깥 구멍 살': 7.2, '바깥 구멍 살 최소': 3.2}
MAIN = __name__ == '__main__'
import wing_loads as WL; REF = f'{WL.nstall:.2f} g + 에일러론 (실속 한계, 참고)'; BEND = lambda y, n, k: WL.case(n, k, y0=y)['M411']      # 굽힘은 배치 담당과 정한 하중 (에일러론 효과 60 %, wing_loads.py). 비틀림은 효과 100 % 까지 넣은 wing()
R = []
def a(where, part, case, load, s, lim, need, kind='main'): R.append(dict(where=where, part=part, case=case, load=load, MPa=round(float(s), 2), sf=round(float(lim/s), 1), need=need, ok=bool(lim/s >= need), kind=kind))
# ---------------------------------------------------------------- 날개 토막 힘 (바깥 스파 축 둘레)
ys = np.arange(1, 1000, 2.); sec = [G.at(y) for y in ys]; c = np.array([s[1] for s in sec]); le = np.array([s[0] for s in sec]); el = np.sqrt(1-(ys/1000)**2); d = c/c.sum()+el/el.sum(); d /= d.sum(); xs = np.array([K.spar(y)[0] for y in ys]); arm = (xs-le-.25*c)/1e3; dy = .002; cl_, cm_ = flap(1-W['ail_u']); on = (ys > W['ail'][0]) & (ys < W['ail'][1])
CM0 = -.085      # SD7062 의 c/4 모멘트 (가정)
mw = 0.601/2/589; mt = mw*2.      # 바깥 날개 kg/mm (layout 601 g 두 쪽)
def wing(y0, n, k):      # k = 조종면 방향 (+ 아래로). 비틀림 (+ 앞이 들림), 굽힘, 전단
    m = ys > y0; best = (0, 0, 0)
    for eff in (.5, 1.):
        lift = n*M_*g0/2*d; da = k*DEL*on*Q*c*1e-3*dy; f = lift+da*cl_*eff; t = f*arm+Q*(c*1e-3)**2*dy*CM0+da*cm_*c*1e-3+n*mt*g0*(.42*c-.25*c-arm*1e3)*1e-3; q = (t[m].sum(), (f[m]*(ys[m]-y0)).sum()/1e3-n*mw*g0*(1000-y0)**2/2e3, f[m].sum()-n*mw*g0*(1000-y0)); best = max(best, q, key=lambda v: abs(v[0]))
    return best
CS = {'100 km/h, 에일러론 아래로 25도': (1., 1), '100 km/h, 에일러론 위로 25도': (1., -1), '당김 3.8 g': (3.8, 0), '3.8 g + 에일러론 25도 (함께, 참고)': (3.8, -1), '3.8 g + 에일러론 25도 아래 (함께, 참고)': (3.8, 1), '3 g + 에일러론 아래로 25도': (3., 1), '3 g + 에일러론 위로 25도': (3., -1)}
def shell(y): le, c, tc = G.at(y); u, l = G.foil(y, tc); return float(np.trapezoid(u-l, G.U)*c*c), c, le
def ring(F, d, t, L): return .16*F*(d+t)/2/(L*t*t/6)
def worst(f, ref):      # (경우 이름, 값) 가장 큰 비틀림. ref=False: 기준 두 경우만
    return max(((k, f(*v)) for k, v in CS.items() if ref or '함께' not in k), key=lambda q: abs(q[1][0]))
LOAD = {}
for y0 in W['cuts'][:3]:
    LOAD[y0] = {k: [round(float(q), 2) for q in wing(y0, *v)] for k, v in CS.items()}; A, ch, le0 = shell(y0); w = f'날개 y {y0:.0f}'
    for ref in (False, True):
        k, (t, b, v) = worst(lambda n, s: wing(y0, n, s), ref); t = abs(t)*1e3; kd = 'both' if ref else 'main'; lo = f'{t/1e3:.2f} N·m'
        a(w, f'맞댄 면 풀만 (바깥 벽 폭 {GLW} mm 만 셈), 비틀림', k, lo, t/(2*A*GLW), EP, 2., kd); a(w, '껍질 벽 0.5 mm, 비틀림 전단', k, lo, t/(2*A*WALL), SH, 1.5, kd)
        if y0 > 411: us = W['pin_u'][str(y0)]; e = abs(us[1]-us[0])*ch; F = t/e; nm = f'봉 두 개 사이 {e:.0f}'
        else: sx = K.spar(y0)[0]; e = le0+W['pin_u']['411.0'][0]*ch-sx; F = t/e; nm = f'바깥 스파 ↔ 봉 사이 {e:.0f}'
        lo = f'{F:.0f} N'; a(w, f'풀 없이 Ø4 봉만 ({nm}): 봉 구멍 눌림 (끝 집중 4배)', k, lo, 4*F/(4*12), PLA, 1.8, kd); a(w, f'풀 없이: 봉 세움판 {W["web"]} mm 전단', k, lo, 1.5*F/(W['web']*13.5), SH, 1.7, kd); a(w, '풀 없이: 세움판 → 껍질 벽', k, lo, F/(13.5*2*WALL), SH, 1.7, kd); a(w, 'Ø4 카본 봉 전단', k, lo, 4/3*F/(math.pi*4), TC, 2., kd)
        if y0 == 411:
            F2 = t/32.5; r_ = W['recv']; a(w, f'풀·봉 없이 스파 두 개만 (사이 32): 받침 고리 {USE["안쪽 스파 고리"]} mm', k, f'{F2:.0f} N', ring(F2+abs(BEND(411., 1., 1))*1e3/136, 20, USE['안쪽 스파 고리'], r_['L']), PLA, 1.8, kd)
    # 굽힘: 관이 다 받는다. y 411 풀은 덤 (항상 떨어졌다고 보고 다른 곳을 셈), y 645 풀도 떨어지면 관이 받는지 함께 봄. 두 보 풀이 = spar_opts.py final
    Ic = math.pi/64*(16**4-14**4); I2 = math.pi/64*(20**4-16**4); one = lambda M: M*8/Ic if y0 > 411 else M*10/(Ic+I2)
    if MAIN:
        B_ = json.load(open(HERE/'out/seat_beam.json', encoding='utf8')); W_ = lambda q, k_: min((v[q] for v in B_[k_].values() if q in v), key=lambda r: r[0]); wd = B_['design'][{411: 'band', 645: 'r645', 820: 'r820'}[int(y0)]]; q = f'풀 y {y0:.0f}'
        for k_, kd in (('rows', 'main' if y0 > 700 else 'extra'), ('ref', 'ref')): g_ = W_(q, k_); a(w, f'맞댄 면 풀, 굽힘을 스파와 나눠 받는 몫 (겉벽 {wd:.2f} mm, 그물 단면)'+('' if y0 > 700 else ': 덤, 관이 다 받음'), g_[3], f'{g_[1]:.1f} N·m', EP/g_[0], EP, 2., kd)
        if y0 == 411:
            [a('V 판 w 204', f'스파 자리 끝 눌림: {k_} (받침 위의 보)', '100 km/h', f"{v['p']} N/mm", PLA/v['sf'], PLA, 1.8, 'main' if '붙임' in k_ else 'both') for k_, v in B_['V2'].items()]
            for q in ('안쪽 뿌리 띠', '안쪽 구멍', '바깥 뿌리 띠', '바깥 구멍'):
                for k_, kd, tx in (('rows', 'main', 'y 411 풀 없이, 다른 풀이 떨어진 경우 포함'), ('ref', 'ref', 'y 411 풀 없이'), ('dry', 'both', '바깥 스파 구멍에 풀을 안 넣었을 때')): g_ = W_(q, k_); a(w, f'스파 자리 끝 눌림: {q} (y {g_[2]:.0f}, {tx})', g_[3], f'{g_[1]} N/mm', PLA/g_[0], PLA, 1.8, kd)
    for kd, tx, bm in (('main', '3.8 g / 3 g + 에일러론', max(BEND(y0, 3.8, 0), BEND(y0, 3., 1))), ('ref', REF, BEND(y0, WL.nstall, 1))): a(w, '스파 혼자 굽힘 (맞댄 면 풀이 다 떨어졌을 때)', tx, f'{bm:.1f} N·m', one(bm*1e3), CF, 2., kd)
    if y0 == 411: [a(w, '안쪽 스파 끝 (y 451) 에서 바깥 관 Ø16 혼자 굽힘', tx, f'{bm:.1f} N·m', bm*1e3*8/Ic, CF, 2., kd) for kd, tx, bm in (('main', '3 g + 에일러론', BEND(451., 3., 1)), ('ref', REF, BEND(451., WL.nstall, 1)))]
# ---------------------------------------------------------------- 조종면과 경첩
def beam(L_, sup, w, P, zp, EI, ks):      # 받침 (용수철) 위의 보: 고른 하중 w N/mm, 한 점 P. 받침 힘
    n = 201; x = np.linspace(0, L_, n); h = x[1]-x[0]; Km = np.zeros((2*n, 2*n)); f = np.zeros(2*n); k = EI/h**3*np.array([[12, 6*h, -12, 6*h], [6*h, 4*h*h, -6*h, 2*h*h], [-12, -6*h, 12, -6*h], [6*h, 2*h*h, -6*h, 4*h*h]])
    for i in range(n-1): Km[2*i:2*i+4, 2*i:2*i+4] += k; f[2*i] += w*h/2; f[2*i+2] += w*h/2
    j = [int(round(s/h)) for s in sup]; f[2*int(round(zp/h))] += P
    for i in j: Km[2*i, 2*i] += ks
    u = np.linalg.solve(Km, f); return np.array([u[2*i]*ks for i in j])
SURF = {}
def surf(name, span, chords, E, kn, zh, Rk, joint, pins, rk_):
    ca = float(np.mean(chords))*E; Cn, Ch = 1.4, .5; S_ = span*ca/1e6; N = Q*S_*Cn; H = Q*S_*ca/1e3*Ch; P = H*1e3/C['horn']['holes'][1]; r1 = beam(span, kn, N/span, 0, 1, 1e6, 400.); r2 = beam(span, kn, 0, P, zh, 4e6, 400.); F = np.hypot(r1, r2); i = int(np.argmax(F)); f = float(F[i]); R_ = Rk[i]; rk = R_-rk_; case = '100 km/h, 25도'; lo = f'{f:.1f} N (마디 {i+1})'
    SURF[name] = dict(N=round(N, 1), hinge_Nm=round(H, 3), pushrod_N=round(P, 1), servo_Nm=round(P*C['servo']['arm']/1e3, 3), knuckle_N=F.round(1).tolist(), R=[round(q, 2) for q in Rk]); w0 = 2*(HI['knuckle_half']+R_+HI['gap']); tu, th = USE[name+' 마디'], USE[name+' 마디 위아래']; ht = (2*th[i]+HI['d_fix'])*.9; e = R_+HI['gap']; Lk = 2*HI['knuckle_half']-HI['d_fix']; j = max(range(len(F)), key=lambda j: ring(F[j], 2.3, tu[j], Lk))
    SURF[name]['tip_wall'] = tu[-1]
    a(name, f'마디 뿌리 굽힘 (폭 {w0:.0f} × 높이 {ht:.1f}, 팔 {e:.1f})', case, lo, f*e*6/(w0*ht**2), PLA, 1.7); a(name, f'마디 구멍 둘레 (잰 살 {tu[j]} mm, 폭 {Lk:.1f})', case, f'{F[j]:.1f} N (마디 {j+1})', ring(F[j], 2.3, tu[j], Lk), PLA, 1.8); m = f/2*(HI['notch_z']+1.5); a(name, 'Ø2 카본 봉 휨 (마디 양옆 빈 틈 2.4)', case, lo, m/(math.pi/32*8), CF, 2.); a(name, 'Ø2 카본 봉 전단', case, lo, 4/3*f/2/math.pi, TC, 2.); a(name, '조종면 쪽 봉 구멍 눌림 (꽉 채운 3.5 mm, 끝 집중 2배)', case, lo, 2*(f/2)/(2*3.5), PLA, 1.8)
    a(name, '  옛 모양: 홈 옆이 벽 한 줄 0.5 mm 였을 때 고리 휨', case, lo, ring(f/2, 2.4, .5, 3.5), PLA, 1.8, 'old')
    cj = joint['c']*E; A = .5*cj*joint['h']; Tj = H*joint['frac']*1e3; a(name, '두 조각 맞댄 면 풀 (벽 폭만), 비틀림', case, f'{Tj/1e3:.2f} N·m', Tj/(2*A*GLW), EP, 2.); a(name, f'  풀 없이 Ø2 봉 두 개 (사이 {pins[1]-pins[0]:.0f}): 구멍 눌림 (집중 4배)', case, f'{Tj/(pins[1]-pins[0]):.0f} N', 4*Tj/(pins[1]-pins[0])/(2*12), PLA, 1.8)
    ah = 9.6*(rk+R_)*.55*2; a(name, '혼 홈 풀 (양쪽 면)', case, f'{H:.2f} N·m', H*1e3/(ah*3.2), EP, 2.)
    a(name, '혼 뿌리 굽힘 (두께 2, 폭 9.6)', case, f'{P:.1f} N', P*(C['horn']['holes'][1]-R_)*6/(2*9.6**2), PLA, 1.7); a(name, '서보 힘 (KST X08 6 V 에서 2.2 kg·cm, 제조사 표)', case, f'{P*C["servo"]["arm"]/1e3:.2f} N·m', P*C['servo']['arm']/1e3, .216, 1.5)
hp = lambda y: sum(K.wat(y, W['ail_u']))/2; rad = lambda y: min(K.dist_axis(s, hp(y)) for s in K.wsec(y))-.05; ce = lambda y: G.at(y)[1]
surf('에일러론', 398., [ce(560), ce(960)], .25, [y-561 for y in W['knuckles']], W['servo_y']+2.6-561, [rad(y) for y in W['knuckles']], dict(c=ce(760), h=2*rad(760), frac=.5), W['ail_pins'], HI['rk'])
hx = lambda w: K.tle(w)[0]+T['hinge_u']*K.tle(w)[1]; radt = lambda w: min(K.dist_axis(s, K.V(hx(w), 0, w)) for s in K.tsec(w))-.05
surf('러더베이터', 311., [K.tle(49)[1], K.tle(360)[1]], .3, [w-49 for w in T['knuckles']], T['servo_w']+2.6-49, [radt(w) for w in T['knuckles']], dict(c=K.tle(204)[1], h=2*radt(204), frac=.47), T['rud_pins'], HI['rk_tail'])
# ---------------------------------------------------------------- V 판
cl_, cm_ = flap(1-T['hinge_u']); rod = T['rod']; TL = {}
def vt(w0, CL, k):      # 봉 축 (x 910) 둘레 비틀림, 굽힘, 힘
    w = np.arange(w0, 360, 1.)+.5; cc = np.array([K.tle(q)[1] for q in w]); x = np.array([K.tle(q)[0] for q in w])+.25*cc; f = Q*cc*1e-6*CL; t = f*(rod['xR']-x)/1e3+k*DEL*Q*cc*1e-6*cm_*cc/1e3; return abs(t.sum()), (f*(w-w0)).sum()/1e3, f.sum()
n = 3.8; xc = L['result']['cg'][0]; y5 = np.arange(5, 1000, 10.); q4 = np.array([G.at(y)[0]+.25*G.at(y)[1] for y in y5]); xl = (np.interp(y5, ys, d)*q4).sum()/np.interp(y5, ys, d).sum(); Lt = n*M_*g0*(xc-xl)/(930-xl); Sv = (160+120)/2*360/1e6; CLg = abs(Lt)/2/math.cos(math.radians(T['G']))/(Q*Sv)
for w0 in (T['joint'], T['cut']):
    cs = {'100 km/h, CL 0.8 + 러더베이터 25도': max((vt(w0, .8, s) for s in (1, -1)), key=lambda q: q[0]), f'당김 3.8 g (꼬리 CL {CLg:.2f})': vt(w0, CLg, 0)}; TL[w0] = {k: [round(float(q), 2) for q in v] for k, v in cs.items()}
    k, (t, b, v) = max(cs.items(), key=lambda q: q[1][0]); t *= 1e3; cc = K.tle(w0)[1]; A = .685*.1*cc*cc*(.88 if w0 > 100 else .9); nm = f'V 판 w {w0:.0f}'; lo = f'{t/1e3:.2f} N·m'
    a(nm, '껍질 벽 0.5 mm, 비틀림 전단', k, lo, t/(2*A*WALL), SH, 1.5); gl = rod['w1']-max(w0, rod['w0']); a(nm, f'Ø10 봉 ↔ 판 풀 (길이 {gl:.0f}, 비틀림)', k, lo, t/(2*math.pi*25*gl), EP, 2.); a(nm, 'Ø10/8 카본 봉 비틀림 전단', k, lo, t*5/(math.pi/32*(1e4-8**4)), TC, 2.)
    if w0 > 100: h2 = (rod['w1']-w0)/2; F = max(1.5*q[1]*1e3/(2*h2)+q[2]/2 for q in cs.values()); a(nm, f'풀 없이 Ø10 봉이 V2 구멍을 벌림 (잰 살 {USE["V2 봉 구멍"]} mm, 길이 절반 {h2:.1f}, 굽힘을 봉이 다 받음)', k, f'{F:.0f} N', ring(F, 10.4, USE['V2 봉 구멍'], h2), PLA, 1.8)
    if w0 < 100: e = rod['xR']-T['pin']['x']; F = t/e; d_, L1 = 4., T['pin']['in']; L2 = T['pin']['out']
    else: e = T['mid_pins'][1]-T['mid_pins'][0]; F = t/e; L1 = L2 = 12.; a(nm, f'맞댄 면 풀만 (벽 폭 {GLW} mm 만)', k, lo, t/(2*A*GLW), EP, 2.)
    a(nm, f'Ø4 맞춤 봉만으로 (팔 {e:.0f}): 판 구멍 눌림 (끝 집중 4배)', k, f'{F:.0f} N', 4*F/(4*L1), PLA, 1.8); a(nm, f'  맞은쪽 구멍 눌림 (깊이 {L2:.0f}' + (', 가운데 블록)' if w0 < 100 else ')'), k, f'{F:.0f} N', 4*F/(4*L2), PLA, 1.8); a(nm, f'세움판 {W["web"]} mm 전단', k, f'{F:.0f} N', 1.5*F/(W['web']*(L1+1.5)), SH, 1.7); a(nm, 'Ø4 봉 전단', k, f'{F:.0f} N', 4/3*F/(4*math.pi), TC, 2.)
if MAIN:
    MEAS = walls.measure(); THICK = walls.stale()+[f'{k}: 쓴 값 {u} > 잰 값 {m}' for k, v in USE.items() for u, m in zip(*(q if isinstance(q, list) else [q] for q in (v, MEAS[k])), strict=True) if u > m]+[f'{k} 구멍 반지름 {s} {m}: 설계 {d/2:g}' for k, d in (('안쪽', W['inner']['D']+W['fit']), ('바깥', W['spar_D']+W['fit'])) for s, m in zip('RL', MEAS[k+' 구멍 반지름 R/L']) if abs(m-d/2) > .1]
    bad = [r for r in R if not r['ok'] and r['kind'] == 'main']; json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), mass_kg=M_, q_Pa=round(Q, 1), wing_load={str(k): v for k, v in LOAD.items()}, tail_load={str(k): v for k, v in TL.items()}, surfaces=SURF, walls_used=USE, walls_measured=MEAS, walls_bad=THICK, checks=R, below=[f"{r['where']}: {r['part']} {r['sf']}" for r in bad]), open(HERE/'strength.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
    print(M_, LOAD, TL, SURF, sep='\n'); [print('ok' if r['ok'] else '!!', r['kind'], r['where'], '|', r['part'], '|', r['case'], '|', r['load'], '|', r['MPa'], '|', r['sf'], '/', r['need']) for r in R]
    print('살 (쓴 값 / 잰 값)', *(f'{k} {v} / {MEAS[k]}' for k, v in USE.items()), sep='\n  ')
    if THICK or bad: sys.exit('실패: '+'; '.join(THICK+[f"{r['where']}: {r['part']} {r['sf']}" for r in bad]))
