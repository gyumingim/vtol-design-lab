"""날개·꼬리 출력 부품의 하중과 받침, 그리고 풀이 -> out/print_fe.json.  python print_cases.py 칸 부품[:상태] ...   (print_fe.py 만들기 를 먼저)
하중은 새로 만들지 않음: wing_loads.py (양력 나누기, 에일러론 효과 60 %, 날개 무게) 와 strength.py (조종면 힘, 꼬리 CL 0.8 + 25도, 마디 힘) 의 것. 100 km/h (비행 한도는 80)
상태: 붙음 = 맞댄 면의 풀이 살아 있음 (껍질이 관과 함께 휨), 떨어짐 = 맞댄 면의 풀이 다 떨어져 관과 맞춤봉만 물림. 관 둘레 풀은 두 상태 모두 온전함 (마른 구멍은 이 풀이로 못 봄)
좌표는 비행기 자리 (날개) 또는 판 자리 u, v, w (V 판, 러더베이터)"""
import sys, json, math, datetime, numpy as np, print_fe as F; from print_fe import HERE, O, Fe, tube, EPLA; sys.path.insert(0, str(HERE.parents[1])); import geom as G
C = json.load(open(HERE/'params.json', encoding='utf8')); W, T_, HI = C['wing'], C['tail'], C['hinge']; ME = json.load(open(HERE/'out/meta.json', encoding='utf8')); q100 = .5*1.225*(100/3.6)**2; DEL = math.radians(25); g0 = 9.81; EC, EG = 55000/EPLA, 1.; SA, SB = map(np.array, W['spar_axis']); spar = lambda y: SA+(SB-SA)*(y-SA[1])/(SB[1]-SA[1]); STALL = .42      # EC = 카본 관 길이 방향 55 GPa (가정), EG = 에폭시 (PLA 와 비슷, 가정), STALL = 서보가 멈출 때 경첩 N·m (감사)
def flap(E): c = 1-2*(1-E); s = math.sqrt(1-c*c); th = math.acos(c); return 2*(math.pi-th+s), -.5*s*(1-c)
def beam(L_, sup, w, P, zp, EI, ks):      # strength.py 의 beam 그대로
    n = 201; x = np.linspace(0, L_, n); h = x[1]-x[0]; Km = np.zeros((2*n, 2*n)); f = np.zeros(2*n); k = EI/h**3*np.array([[12, 6*h, -12, 6*h], [6*h, 4*h*h, -6*h, 2*h*h], [-12, -6*h, 12, -6*h], [6*h, 2*h*h, -6*h, 4*h*h]])
    for i in range(n-1): Km[2*i:2*i+4, 2*i:2*i+4] += k; f[2*i] += w*h/2; f[2*i+2] += w*h/2
    j = [int(round(s/h)) for s in sup]; f[2*int(round(zp/h))] += P
    for i in j: Km[2*i, 2*i] += ks
    u = np.linalg.solve(Km, f); return np.array([u[2*i]*ks for i in j])
SF = json.load(open(HERE/'strength.json', encoding='utf8'))['surfaces']; SA_, ST_ = SF['에일러론'], SF['러더베이터']
class Part:
    def __init__(s, n, h): s.n, s.h = n, h; s.Z = Z = np.load(O/f'_{n}_{h:g}.npz'); s.D = Z['D'].astype(np.float32)/200; s.lo = Z['lo']; s.R, s.off = Z['R'], Z['off']; s.X = np.zeros(s.D.shape, np.float32); s.car = np.zeros(s.D.shape, np.float32)
    def add(s, a, b, d0, d1, E):
        a, b = (s.R@np.asarray(q, float)+s.off for q in (a, b)); k = F.block(s.lo, s.h, s.D.shape, a, b, d1/2); v = np.zeros([q.stop-q.start for q in k], np.float32)
        if v.size: P = s.lo+(np.argwhere(np.ones(v.shape, bool))+[q.start for q in k]+np.array(.5))*s.h; v = tube(P, s.h, a, b, d0, d1).reshape(v.shape); s.X[k] += (v*E).astype(np.float32)
        return k, v
    def rod(s, a, b, d0, d1, bore): k, v = s.add(a, b, d0, d1, EC); s.car[k] += v.astype(np.float32); s.add(a, b, d1, bore, EG)      # 카본 관과 둘레 풀
    def build(s): f = s.f = Fe(s.D, s.X, s.lo, s.h); s.P = (f.P-s.off)@s.R; s.N = (s.lo+f.ij*s.h-s.off)@s.R; s.skip = s.car[f.S] > .1; s.hole = np.zeros(len(s.P), bool); return f
    def vec(s, v): return np.asarray(v, float)@s.R.T
    def wrench(s, cells, Fo, M, at, w=None): return s.f.wrench(cells, s.vec(Fo), s.vec(M), s.R@np.asarray(at, float)+s.off, w)
    def cellf(s, cells, q): return s.f.cellf(cells, q@s.R.T)
    def total(s, f, at): a, b = s.f.total(f, s.R@np.asarray(at, float)+s.off); return a@s.R, b@s.R
    def cyl(s, a, b, r, P=None): P = s.P if P is None else P; a, b = np.asarray(a, float), np.asarray(b, float); L = np.linalg.norm(b-a); u = (b-a)/L; t = (P-a)@u; return (np.linalg.norm(P-a-t[:, None]*u, axis=1) < r) & (t > 0) & (t < L)
    def fixcells(s, m, ax=(0, 1, 2), wide=1.2):      # 고정한 칸과 그 둘레 1.2 mm 는 안 봄
        s.f.fix(s.f.nodes(np.flatnonzero(m)), ax); s.near(m, wide)
    def near(s, m, wide=1.2): d = F.nd.distance_transform_edt(~s.f.grid(m).astype(bool))[s.f.S]*s.h; s.skip |= d <= wide
    def skin(s, along, chord, thick, sp, load, x4, mom, w=(.65, .35)):
        """칸 층 (along 축) 마다 겉 칸에 공기힘. sp(a) = (앞전, 시위), load(a), mom(a) = mm 마다 힘 N, c/4 둘레 모멘트 N (뒤로 갈수록 힘이 큰 쪽이 +). 힘 방향 = thick 축 +"""
        P, f = s.P, s.f; ka = np.round((P[:, along]-P[:, along].min())/s.h).astype(int); kc = np.round((P[:, chord]-P[:, chord].min())/s.h).astype(int); key = ka*100000+kc; sol = f.D > .3; q = np.full((len(P), 3), 0.); ax = np.eye(3)[thick]; S_ = []
        for sg in (1, -1): o = np.lexsort((-sg*P[:, thick]+1e6*~sol, key)); _, i = np.unique(key[o], return_index=True); c = o[i]; S_.append(c[sol[c]])
        for a in np.unique(ka):
            y = P[:, along].min()+a*s.h; le, c = sp(y); L, M = load(y)*s.h, mom(y)*s.h; m = [k[ka[k] == a] for k in S_]
            if min(map(len, m)) < 5: continue
            G1, G2 = [], []
            for k, wt in zip(m, w): t = (P[k, chord]-le)/c; z = (t > 0)/len(k)*wt; t = np.clip(t, .003, .997); G1.append(z*np.sqrt((1-t)/t)); G2.append(z*np.sqrt(t*(1-t)))
            k = np.concatenate(m); g1, g2 = np.concatenate(G1), np.concatenate(G2); d = P[k, chord]-x4(y); ab = np.linalg.solve([[g1.sum(), g2.sum()], [(g1*d).sum(), (g2*d).sum()]], [L, M]); q[k] += (ab[0]*g1+ab[1]*g2)[:, None]*ax
        return s.cellf(np.arange(len(P)), q)
def combos(s, U, CS):      # U = {이름: u}. CS = {경우: ({이름: 배수}, 부르는 말)}
    f = s.f; sg = {k: f.stress(u) for k, u in U.items()}; out = {}
    for k, c in CS.items():
        a = sum(sg[i]*np.float32(m) for i, m in c.items()); o = f.low(a, s.skip, s.hole, lambda p: (p-s.off)@s.R); u = sum(U[i]*m for i, m in c.items()); out[k] = dict(낮은곳=o, 움직임_mm=round(float(np.linalg.norm(u, axis=1).max()/EPLA), 2)); print(' ', s.n, k, '움직임', out[k]['움직임_mm'], flush=True); [print('     ', a_, *(f"{r[0]} @ {r[1:]}" for r in v), flush=True) for a_, v in o.items() if v]
    return out
# ---------------------------------------------------------------- 날개
def wing(n, h, st):
    import wing_loads as WL; i = int(n[1]); y0, y1 = W['cuts'][i-1:i+1]; s = Part(n, h); glued = st == '붙음'; us = SB-SA; e1 = min(y1, W['spar_end']); s.rod(spar(y0), spar(e1), 14, 16, 16.4)
    if i == 1: I = W['inner']; a, b = (I['x'], y0, I['z']), (I['x'], I['y1'], I['z']); s.rod(a, b, 16, 20, 20.4)
    pins = [p for p in ME['pins'] if abs(p[1]-y0) < 1 or abs(p[1]-y1) < 1]; ds = us/np.linalg.norm(us)
    for p in pins: d = np.array([0, 1., 0]) if p[1] == 411 else ds; s.rod(np.array(p)-12*d, np.array(p)+12*d, 0, 4, 4.3)
    p0, p1 = map(np.array, ME['wing']['hinge']); hz = (p1-p0)/np.linalg.norm(p1-p0); hp = lambda y: p0+(p1-p0)*(y-p0[1])/(p1[1]-p0[1]); f = s.build(); P = s.P; tb = s.cyl(spar(y0-9), spar(e1+9), 8.); ti = s.cyl((207, y0-1, 73.5), (207, 450.5, 73.5), 10.) if i == 1 else np.zeros(len(P), bool)
    s.hole |= s.cyl(spar(y0-9), spar(e1+3), 10.2) | (s.cyl((207, 0, 73.5), (207, 453, 73.5), 12.4) if i == 1 else False) | np.any([s.cyl(np.array(p)-14*ds, np.array(p)+14*ds, 4.4) for p in pins], 0)
    s.hole &= f.D > 0; root = P[:, 1] < y0+h; pc = lambda y, r=3.4: np.any([s.cyl(np.array(p)-13*ds, np.array(p)+13*ds, r) for p in pins if abs(p[1]-y) < 1], 0); s.fixcells(root if glued else root & (tb | ti | pc(y0))); 
    KN = [(y, a, b) for y, a, b in zip(W['knuckles'], kz, kx)]; pb = {}
    for y, a, b in KN:
        if y0 < y < y1: c = hp(y); pb[y] = s.cyl(c-5.5*hz, c+5.5*hz, 2.4); s.hole |= s.cyl(c-7*hz, c+7*hz, 3.4)
    # 양력: f(n, 에일러론). 에일러론 양력 가운데 마디로 가는 몫 (N) 은 껍질에서 뺌
    ys = WL.ys; dy = 2.; at = lambda y: G.at(y)[:2]; x4 = lambda y: at(y)[0]+.25*at(y)[1]; xl = float((WL.d*WL.q4).sum())
    def fy(n_): Lt = (n_*WL.M*g0*(WL.cg-xl)-.085*WL.q*WL.S_*WL.mac)/(930-xl); return ((n_*WL.M*g0-min(Lt, 0))*WL.d/2-n_*g0*WL.mass/1e3)/dy
    c_ = np.array([at(y)[1] for y in ys]); on = (ys > W['ail'][0]) & (ys < W['ail'][1]); m0 = -.085*q100*(c_*1e-3)**2*1e3*1e-3*1e0      # N·m/m = N -> N·mm/mm = N
    m0 = -.085*q100*c_*c_*1e-6; cl_, cm_ = flap(1-W['ail_u']); fa = WL.DA/dy; Na = SA_['N']/398; ma = DEL*on*q100*c_*c_*1e-6*cm_; fs = fa-Na*on; ms = ma-(-Na*on*.6*c_)      # 부호: 뒤에 실리면 모멘트 - (앞이 내려감)
    def loads(fl, mm): return (lambda y: float(np.interp(y, ys, fl))), (lambda y: -float(np.interp(y, ys, mm)))
    def tip(fl, mm, kn):      # 바깥 토막들이 y1 에서 넘기는 힘
        k = ys > y1; at_ = np.array([spar(y1)[0], y1, spar(y1)[2]]); Fz = fl[k]*dy; F_ = np.array([0, 0, Fz.sum()]); r = np.c_[[x4(y) for y in ys[k]], ys[k], np.full(k.sum(), at_[2])]-at_; M_ = np.cross(r, np.c_[0*Fz, 0*Fz, Fz]).sum(0)+[0, (mm[k]*dy).sum(), 0]
        for y, a, b in kn:
            if y > y1: v = np.array([-b, 0, a]); F_ = F_+v; M_ = M_+np.cross(hp(y)-at_, v)
        return F_, M_, at_
    def rhs(fl, mm, kn, serv=0.):
        q = s.skin(1, 0, 2, at, loads(fl, mm)[0], x4, loads(fl, mm)[1])
        for y, a, b in kn:
            if y in pb: k = np.flatnonzero(pb[y] & (f.D > .3)); q += s.wrench(k, (-b, 0, a), (0, 0, 0), hp(y))
        if y1 < 1000:
            F_, M_, at_ = tip(fl, mm, kn); e = P[:, 1] > y1-1.3
            if glued: q += s.wrench(np.flatnonzero(e), F_, M_, at_)
            else:
                t = M_@ds; q += s.wrench(np.flatnonzero(e & tb & (f.X > 1)), F_, M_-t*ds, at_); a, b = [np.array(p) for p in pins if abs(p[1]-y1) < 1]; k = [np.flatnonzero(s.cyl(p-13*ds, p+13*ds, 2.) & (f.X > 1)) for p in (a, b)]; F2 = np.cross(ds, (b-a)/np.linalg.norm(b-a))*t/np.linalg.norm(b-a); q += s.wrench(k[1], F2, (0, 0, 0), b-6*ds)+s.wrench(k[0], -F2, (0, 0, 0), a-6*ds)
        if serv:      # 서보가 미는 힘의 되받음: 뚜껑 나사 기둥 네 개. 미는 막대는 경첩 아래 13 mm
            zt = W['servo_y']; xs = W['servo_x']; bz = lambda x: float(np.interp(x, G.sec3(zt)[1][:, 0], G.sec3(zt)[1][:, 2])); B = np.zeros(len(P), bool)
            for x in (xs, xs+23.5):
                for z in (zt-30, zt+11): B |= s.cyl((x, z, bz(x)+1.8), (x, z, bz(x)+8.5), 1.6)
            s.hole |= B; s.B = B; q += s.wrench(np.flatnonzero(B & (f.D > .3)), (serv, 0, 0), (0, 0, 0), hp(zt+2.6)-[0, 0, 13.])
        return q
    A1, A2 = rhs(fy(3.8), m0, []), rhs(fy(3.), m0, []); A3 = rhs(fs, ms, KN, SA_['pushrod_N'] if i == 1 else 0); U = {}
    for nm, q in (('3.8g', A1), ('3g', A2), ('에일러론', A3)): a, b = s.total(q, spar(y0)); print('  ', n, st, nm, '힘 N', a.round(1), '뿌리 둘레 N·m', (b/1e3).round(2), flush=True)
    a, b = s.total(A2+A3, spar(y0)); s.info = dict(힘_3g_에일러론=a.round(1).tolist(), 모멘트=(b/1e3).round(2).tolist()); f.prep(); U['a'] = f.solve(A1, say='3.8 g'); U['b'] = f.solve(A2, u=U['a']*.79, say='3 g'); U['c'] = f.solve(A3, say='에일러론'); r = (WL.nstall-3.8)/.8
    CS = {'3.8 g': dict(a=1), '3 g + 에일러론 아래': dict(b=1, c=1), '3 g + 에일러론 위': dict(b=1, c=-1), f'{WL.nstall:.2f} g + 에일러론 아래 (실속 한계, 참고)': dict(a=1+r, b=-r, c=1)}
    if i == 1: U['d'] = f.solve(rhs(0*ys, 0*ys, [(y, 0., b*STALL/SA_['hinge_Nm']) for y, a, b in KN if y < y1], SA_['pushrod_N']*STALL/SA_['hinge_Nm']), say='서보'); CS['1.4 g + 서보 멈춤 0.42 N·m'] = dict(b=1.41/3, d=1)
    return s, combos(s, U, CS)
ky = [y-561 for y in W['knuckles']]; kz = beam(398., ky, SA_['N']/398, 0, 1, 1e6, 400.); kx = beam(398., ky, 0, SA_['pushrod_N'], W['servo_y']+2.6-561, 4e6, 400.)
# ---------------------------------------------------------------- 조종면 (에일러론 A1/A2, 러더베이터 D1/D2)
def surf(n, h, st):
    """받침을 고정하지 않고, 공기힘 + 혼 + 경첩 자리 + 이웃 조각에서 오는 힘이 저절로 비기게 얹음 (남는 것은 적음). 경첩 봉은 구멍 벽의 한쪽만 누름.
    부호: 바람이 뒷전을 올리면 경첩 아래의 혼은 뒤로 가려 하므로 막대는 앞으로 (-X) 당기고, 경첩은 조종면을 뒤로 (+X), 날개 마디는 앞으로 밀림
    상태: 붙음 = 혼 홈과 두 조각 맞댄 면의 풀이 살아 있음, 마름 = 혼은 홈의 앞뒤 끝벽으로만, 두 조각은 Ø2 봉 두 개로만 (혼 나사는 안 셈: 감사가 따로 풂)"""
    A = n[0] == 'A'; s = Part(n, h); f = s.build(); P = s.P; s.skip[:] = False; al, th = (1, 2) if A else (2, 1); p0, p1 = (np.array(q) for q in (ME['wing'] if A else ME['tail'])['hinge']); up = np.eye(3)[th]*(1 if A else -1); ax = (p1-p0)/np.linalg.norm(p1-p0); hp = lambda y: p0+(p1-p0)*(y-p0[al])/(p1[al]-p0[al]); X = np.array([1., 0, 0]); X = X-ax*(X@ax); X /= np.linalg.norm(X); Y = np.cross(ax, X); Y = Y*(-1 if Y@up > 0 else 1)      # Y = 아랫면 쪽 (혼 쪽)
    S_ = SA_ if A else ST_; a0, a1 = (561., 959.) if A else (49., 360.); ym = W['ail_cut'] if A else T_['rud_cut']; K = np.array(W['knuckles'] if A else T_['knuckles'], float); yh = (W['servo_y'] if A else T_['servo_w'])+2.6; Lt = a1-a0; ca = (lambda y: .25*G.at(y)[1]) if A else (lambda y: (1-T_['hinge_u'])*np.interp(y, [0, T_['b']], [T_['cr'], T_['ct']])); N1, H1 = S_['N']/Lt, S_['hinge_Nm']*1e3/Lt; first = n[1] == '1'; y0, y1 = (a0, ym) if first else (ym, a1); PR = S_['hinge_Nm']*1e3/C['horn']['holes'][1]
    kz = beam(Lt, K-a0, S_['N']/Lt, 0, 1, 1e6, 400.); kx = beam(Lt, K-a0, 0, PR, yh-a0, 4e6, 400.); r = (P-p0)-((P-p0)@ax)[:, None]*ax; rr = np.linalg.norm(r, axis=1); s.hole |= rr < 2.6; PLA = f.D > .3; me = [(y, a, b) for y, a, b in zip(K, kz, kx) if y0 < y < y1]; out = [(y, a, b) for y, a, b in zip(K, kz, kx) if not y0 < y < y1]
    q = s.skin(al, 0, th, lambda y: (hp(y)[0], ca(y)), lambda y: N1 if y0 < y < y1 else 0., lambda y: hp(y)[0], lambda y: H1 if y0 < y < y1 else 0., (.5, .5)); q = q*(1 if A else -1)      # 아랫면에서 위로 미는 바람 (+). 조종면을 아래로 내린 경우
    loc = s.P-0; tY = (loc-p0)@Y; tX = (loc-p0)@X; tz = P[:, al]
    def bear(F_, y):      # 봉이 마디 양옆 3.5 mm 자리의 구멍 벽을 누름: 힘 쪽 반쪽 벽에만 cos 로
        o = np.zeros((f.nn, 3)); d = F_/np.linalg.norm(F_)
        for sg in (-1, 1):
            z = (tz-y)*sg; w = np.where(PLA & (rr > 1.0) & (rr < 1.2+.75*h) & (z > 7.9) & (z < 11.4), np.clip(r@d/np.maximum(rr, .1), 0, None)*f.D, 0.); k = np.flatnonzero(w); assert len(k) > 5, (y, sg, len(k)); o += s.cellf(k, (w[k]/w.sum())[:, None]*F_/2)
        return o
    for y, a, b in me: s.hole |= False
    pins = W['ail_pins'] if A else T_['rud_pins']; face = np.abs(tz-ym) < h
    def pin_at(x):      # 이음 봉 자리: 그 x 에서 살 두께의 가운데
        k = np.abs(tX-x) < 1.5; k &= np.abs(tz-ym) < 6; c = (tY[k].min()+tY[k].max())/2; return hp(ym)+X*x+Y*c
    pc = [pin_at(x) for x in pins]; pw = [PLA & s.cyl(c-12.6*ax, c+12.6*ax, 1.15+.75*h) for c in pc]; [s.hole.__ior__(s.cyl(c-13*ax, c+13*ax, 2.6)) for c in pc]
    def joint(sg):      # 이웃 조각이 넘기는 힘 (맞댄 면 가운데 둘레)
        at = hp(ym)+X*np.mean(pins); F_ = up*0; M_ = np.zeros(3); g = np.linspace(*((ym, a1) if first else (a0, ym)), 200); w = (g[-1]-g[0])/200
        for y in g+0: Fo = up*N1*w; F_ = F_+Fo; M_ = M_+np.cross(hp(y)+X*(H1/N1)-at, Fo)
        for y, a, b in out: Fo = -up*a+X*b; F_ = F_+Fo; M_ = M_+np.cross(hp(y)-at, Fo)
        if not first: Fo = -X*PR; F_ = F_+Fo; M_ = M_+np.cross(hp(yh)+Y*13-at, Fo)
        k = np.flatnonzero(face & PLA) if st == '붙음' else np.flatnonzero(pw[0] | pw[1]); return s.wrench(k, F_*sg, M_*sg, at, f.D[k]), F_, M_
    j, F_, M_ = joint(1); s.info = dict(이음_힘=F_.round(2).tolist(), 이음_모멘트_Nm=(M_/1e3).round(3).tolist(), 막대_N=round(PR, 1), 마디=[[float(y), round(float(a), 1), round(float(b), 1)] for y, a, b in me]); q = q+j
    if first:      # 혼 홈: x 3.4~13.2, 폭 2.2 (겉에서 y -0.7 까지)
        zz = tz-hp(yh)[al]; sl = (tX > 3.4-.7*h) & (tX < 13.2+.7*h) & (np.abs(zz) < 1.1+.7*h) & (tY > -.7-.7*h); s.hole |= (tX > 2.2) & (tX < 14.4) & (np.abs(zz) < 2.5) & (tY > -2.2); end = (tX < 3.4+.3*h) | (tX > 13.2-.3*h)
        k = np.flatnonzero(sl & PLA & (True if st == '붙음' else end)); q = q+s.wrench(k, -X*PR, (0, 0, 0), hp(yh)+Y*13, f.D[k]); s.info['홈 칸'] = len(k)
    U = {}
    for nm, sg in (('아래', 1), ('위', -1)):
        v = q*sg
        for y, a, b in me: v = v+bear((-up*a+X*b)*sg, y)
        c = hp((y0+y1)/2); a_, b_ = s.total(v, c); s.info[f'남은 힘 {nm}'] = [round(float(np.linalg.norm(a_)), 3), round(float(np.linalg.norm(b_))/1e3, 4)]; k = np.flatnonzero(PLA); v = v-s.wrench(k, a_, b_, c, f.D[k]); print('  ', n, st, nm, '남은 힘 N, N·m (살 전체에 고루 되돌림)', s.info[f'남은 힘 {nm}'], flush=True); U[nm] = v
    x = s.N; g = [int(np.argmin(np.linalg.norm(x-(hp(y)+X*d), axis=1))) for y, d in ((y0+5, 6.), (y1-5, 6.), ((y0+y1)/2, .7*ca(y0)))]; f.fix(g[:1]); f.fix(g[1:2], (0, 1)); f.fix(g[2:], (int(np.argmin(np.abs(s.R@X)+np.abs(s.R@ax))),)); print('  ', s.info, flush=True); f.prep(); U = {k: f.solve(v, say=k) for k, v in U.items()}
    m = STALL/S_['hinge_Nm']; CS = {f'{k}로 25도, 100 km/h': {k: 1} for k in U}; CS.update({f'{k}로, 서보 멈춤 {STALL} N·m ({m:.2f} 배)': {k: m} for k in U}); return s, combos(s, U, CS)
KIND = {'W': wing, 'A': surf, 'D': surf}
if __name__ == '__main__':
    h = float(sys.argv[1]); J_ = HERE/'out/print_fe.json'
    for a in sys.argv[2:]:
        n, st = (a.split(':')+['붙음'])[:2]; print('==', n, st, '칸', h, flush=True); s, r = KIND[n[0]](n, h, st); J = json.load(open(J_, encoding='utf8')) if J_.exists() else {}; J[f'{n}:{st}:{h:g}'] = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), sha=str(s.Z['sha']), 겉벽_CAD=s.Z['edge'].tolist(), 칸수=len(s.P), 버린_살_퍼센트=s.f.lost, 하중=s.info, 결과=r); json.dump(J, open(J_, 'w', encoding='utf8', newline='\n'), ensure_ascii=False, indent=1)
