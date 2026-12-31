"""다리: B7F/B7R 안장, (B8 블록은 2026-12-31 에 없앰: 알루미늄 L 발 alfoot), B9F/B9R 꺾쇠, B10 발 (넷 다 같음), B11 다리관 끝 마개. 오른쪽 (y+) 것을 만들고 왼쪽은 거울. bash ../lap.sh body legparts.py [이름 ...]
다리 축: 꺾인 점 C 에서 땅 닿는 점 F 로. s = C 에서 잰 거리, h = F 에서 위로 잰 거리. B10 은 z = h, B11 은 z = 아래 끝에서 위로"""
from body_lib import *
P = json.load(open(HERE/'params.json', encoding='utf8')); Q = P['legs']; H = Q['hoop']; FT, TU, GL = Q['foot'], Q['tube'], P['fit']['glue']; BO = Q['bolt']; YP = IF['keel']['y']+IF['keel']['t']/2
U = lambda v: np.array(v, float)/np.linalg.norm(v)
def axis(i): C, F_ = np.array([H['bar_x'][i], H['bar_y'], H['bar_z'][i]]), np.array(H['foot'][i]); return C, F_, U(F_-C), float(np.linalg.norm(F_-C))
def lev_h(i):      # 안장: 안장을 넣은 겉모양 - 배 (틈). 얇게 사라지는 가장자리는 edge 두께에서 끊음
    x = H['bar_x'][i]; S = Q['saddle']; lo, hi = (x-52, -99.5, 12), (x+52, 99.5, 70); h_ = (.8, .9, .6); k = f'sad{i}_{H["bar_z"][i]:g}_'      # 세 면을 따로 만들어 자름 (한 번에 만들면 가장자리가 톱니가 됨)
    a = cached(k+'a', lambda p: F(p, dict(H)), lo, hi, h_, 0., .012, 2); b = cached(k+'b', lambda p: F(p)-S['gap'], (x-54, -101, 12), (x+54, 101, 72), h_, 0., .012, 2); c = cached(k+f'c{S["edge"]:g}', lambda p: S['edge']-(F(p)-F(p, dict(H))), lo, hi, h_, 0., .012, 1)
    return (a^c)-b
def TOPF(): return lev(3.)      # 몸통 뒤 껍질의 윗턱 밑
def bolts(i): return [x for x in (float(k) for k in BO['seat']) if abs(x-H["bar_x"][i]) < 70]
YB = IF['saddles']['y']
FEET = {float(k): dict(zip(('z', 'a', 'hole', 'leg', 'yo', 'y0'), v)) for k, v in BO['feet'].items()}; FO = BO['foot']
def tilt(x): a = np.radians(FEET[x]['a']); return np.array([-np.sin(a), 0, np.cos(a)]), np.array([np.cos(a), 0, np.sin(a)])      # 볼트 축 (위로), 발 바닥 방향 (뒤로)
def fbox(x, u0, u1, y0, y1, w0, w1):      # 발 좌표의 상자: u = 발 바닥을 따라 뒤로, w = 바닥에서 위로
    n, t = tilt(x); return box((u0, y0, w0), (u1, y1, w1)).transform(np.c_[t, [0, 1., 0], n, [x, 0, FEET[x]['z']]])
def bax(x, w, y=None): n, _ = tilt(x); return tuple(np.array([x, y or YB, FEET[x]['z']])+n*w)      # 볼트 축 위의 점, 발 바닥에서 w
def front(x): return FO.get('front', {}).get(f'{x:g}', FO['half'])      # 발 바닥이 볼트 앞으로 나온 길이
def padx(x): p = BO['pad']; return p.get('at', {}).get(f'{x:g}', [-p['x'], p['x']])      # 안장이 배에 닿는 앞뒤 범위 (볼트에서)
def blister(x, d=0.):      # 발 바깥 모서리 밑 껍질 부풀림 (d: 안장을 파낼 때 더 내림). 가장자리는 45도
    b = FO.get('blister', {}).get(f'{x:g}')
    if not b: return Manifold()
    f = FEET[x]; n, t = tilt(x); u0, u1 = -front(x)-1., FO['half']+1.; y0, y1 = b[0], f['yo']+FO['gap']+FO['t']+.6; w = -FO['glue']-b[1]; o = np.array([x, 0, f['z']]); P = []
    for e, ww in ((d, w-d), (d+1.6, w-d+1.6)): P += [o+t*u+n*ww+[0, y, 0] for u in (u0-e, u1+e) for y in (y0, y1+e)]
    return Manifold.hull_points(np.array(P, float))
def seatw(x): return -(BO['len']-FO['t']+.3)      # 머리 앉는 면: 볼트 끝이 발 윗면보다 0.3 아래
def seatz(x): return bax(x, seatw(x))      # 머리 앉는 면 가운데의 비행기 자리 (x, y, z). 이 값 하나만 씀
def alfoot(x, bare=False):
    """알루미늄 L 발 (오른쪽). 24 mm 로 자른 ㄱ자, 두께 3. 받침은 옆판 밑, 다리는 판 바깥 면. x 328 만 다리 앞쪽을 잘라 냄"""
    f = FEET[x]; h, t = FO['half'], FO['t']; y1 = f['yo']+FO['gap']+t; top = f['hole'][1]+FO['leg_top']-f['z']; q = fbox(x, -front(x), h, f['y0'], y1, 0, t)+(fbox(x, -h, h, y1-t, y1, 0, top+2)^box((f['leg'][0], 0, 0), (f['leg'][1], 60, f['hole'][1]+FO['leg_top'])))
    co = FO.get('corner', {}).get(f'{x:g}')
    if co: n_, t_ = tilt(x); u = -front(x); o = np.array([x, 0, FEET[x]['z']]); q = q-Manifold.hull_points(np.array([o+t_*a+n_*w+[0, b, 0] for w in (-1., t+1.) for a, b in ((u-1., y1-co[1]-co[1]/co[0]), (u-1., y1+1.), (u+co[0]+co[0]/co[1], y1+1.))], float))
    dg = FO.get('diag', {}).get(f'{x:g}')
    if dg: q = q-(CrossSection([[(300., dg[1]-20), (dg[0]+(dg[0]-dg[2])*20/(dg[3]-dg[1]), dg[1]-20), (dg[2]-.01, dg[3]+.01), (300., dg[3]+.01)]], m3.FillRule.NonZero).extrude(20).transform(np.array([[1., 0, 0, 0], [0, 0, 1, y1-t], [0, 1, 0, 0]]))-fbox(x, -60, 60, 0, 90, -60, t))
    return q-cyl(bax(x, -1), bax(x, t+.5), FO['tap'])-(Manifold() if bare else cyl((f['hole'][0], 0, f['hole'][1]), (f['hole'][0], 60, f['hole'][1]), FO['screw']))
def B7(i):
    """안장. 볼트 자리 (옆판 바로 밑) 의 좁은 자리에서만 배에 닿고, 나머지는 pad.gap 만큼 떨어짐: 안장이 휘어도 볼트를 지레로 당기지 않게 (2026-12-31)"""
    x, z = H['bar_x'][i], H['bar_z'][i]; q = lev_h(i)^box((-200, -Q['saddle']['y'], 0), (600, Q['saddle']['y'], 90)); PD, LU = BO['pad'], BO['lug']; k = f'sad{i}_{H["bar_z"][i]:g}_'
    b0 = cached(k+'b', None, None, None, None); b1 = cached(k+f'b_{PD["gap"]:g}{"w" if i else ""}', lambda p: F(p)-PD['gap'], (x-(80 if i else 54), -101, 12), (x+54, 101, 72), (.8, .9, .6), 0., .012, 2)
    if i:      # x 246 볼트가 안장 앞 끝보다 앞이라 살을 앞으로 늘림. 앞은 비스듬히
        b2 = cached(k+'b_farw', lambda p: F(p)-Q['saddle']['gap'], (x-80, -101, 12), (x+54, 101, 72), (.8, .9, .6), 0., .012, 2); y0, y1 = LU['y']
        for (a_, b_), j in (((y0, y1), 1), ((-y1, -y0), 0)): q = q+(Manifold.hull_points(np.array([(a, y, c) for y in (a_, b_) for a, c in LU['pts']]+[(a, a_-LU['L_2'][j], c) for a, c in LU['root2'][j]]+[(a, b_+LU['L2'], c) for a, c in LU['root']], float))-b2)
    q = q-(b1-both(union([fbox(xb, *padx(xb), *PD.get('y_at', {}).get(f'{xb:g}', PD['y']), -40, 40) for xb in bolts(i)]))); q = q-both(union([blister(xb, PD['gap']) for xb in bolts(i)])); q = q-cyl((x, -120, z), (x, 120, z), H['bar'][0]+GL); R, r, e = Q['saddle']['mouth_R'], (H['bar'][0]+GL)/2, Q['saddle']['y']
    a = np.linspace(0, np.pi/4, 9); pr = [(r+R*(1-np.cos(t)), e-R*np.sin(np.pi/4)+R*np.sin(t)) for t in a]      # 관이 나가는 입구를 R 로 둥글림 (45도까지만: 받침 없이 인쇄)
    q = q-both(union([cyl((x, y0-.001, z), (x, y1+.001, z), 2*r0, 2*r1) for (r0, y0), (r1, y1) in zip(pr[:-1], pr[1:])]+[cyl((x, pr[-1][1], z), (x, pr[-1][1]+3, z), 2*pr[-1][0])]))
    for xb in bolts(i): q = q-both(cyl(bax(xb, -60), bax(xb, 20), BO['d'])+cyl(bax(xb, -60), bax(xb, seatw(xb)), BO['head_D']))
    q = max(q.decompose(), key=lambda d: d.volume()); return q
def frame(i):      # 꺾쇠 제 자리: x = 다리 반대쪽, y = 가로관, z = 두 관 면에 수직 (인쇄 위). 원점 = C
    C, F_, u, L = axis(i); t = np.array([0, 1., 0]); X = -U(u-(u@t)*t); return np.c_[X, t, np.cross(X, t), C], np.r_[-np.sqrt(1-(u@t)**2), u@t, 0]
def B9(i):
    """꺾쇠. 가로관이 끝까지 지나가고 다리관은 3 mm 떨어져 s 13 바닥에 닿음 (끝면은 안 붙이고, 끝 둘레 2.5 mm 는 벽에서 띄움). 그 바닥이 스프링도 받음. 두 관 축을 바닥과 나란히 눕혀 인쇄"""
    M, u = frame(i); E = Q['elbow']; T, d = H['bar'][0]+GL, H['leg'][0]+GL; y0, y1, s1 = E['sleeve_y0'], E['sleeve_y1'], E['socket_s']; Y = lambda v: (0, v-H['bar_y'], 0); S = lambda v: tuple(u*v)
    def tear(d, a, b):      # 둥근 구멍. 맨 위에서 양쪽 roof_deg 까지만 roof_gap 만큼 더 띄움 (인쇄하며 처지는 몫. 풀로 채워짐). roof_gap 이 1 이상이면 예전처럼 45도 지붕. 축은 a -> b
        if E['roof_gap'] < 1: rg = E['roof_gap']; a, b = np.array(a, float), np.array(b, float); L = np.linalg.norm(b-a); z = (b-a)/L; r = d/2; c = CrossSection.circle(r, 96)+(CrossSection.circle(r+rg, 96)^CrossSection([np.array([(0, 0), (30*np.sin(np.radians(E['roof_deg'])), 30*np.cos(np.radians(E['roof_deg']))), (-30*np.sin(np.radians(E['roof_deg'])), 30*np.cos(np.radians(E['roof_deg'])))], float)]) if rg else CrossSection()); up = np.array([0, 0, 1.]); return Manifold.extrude(c, float(L)).transform(np.c_[np.cross(up, z), up, z, a])
        a, b = np.array(a, float), np.array(b, float); r = d/2; t = r+1.; L = np.linalg.norm(b-a); z = (b-a)/L; c = CrossSection.circle(r, 96)+CrossSection([np.array([(r/np.sqrt(2), r/np.sqrt(2)), (np.sqrt(2)*r-t, t), (-np.sqrt(2)*r+t, t), (-r/np.sqrt(2), r/np.sqrt(2))])]); up = np.array([0, 0, 1.]); return Manifold.extrude(c, float(L)).transform(np.c_[np.cross(up, z), up, z, a])
    D, Ds, De = E['sleeve_D'], E['socket_D'], E['mouth_D']; ym, D2 = E['thin_y'], E['thin_D']; q = cyl(Y(ym), Y(y1), D)+cyl(Y(ym-3), Y(ym), D2, D)+cyl(Y(y0+2), Y(ym-3), D2)+cyl(Y(y0), Y(y0+2), D2-3, D2)+cyl(S(0), S(E['taper_s']), Ds)+cyl(S(E['taper_s']), S(s1-E['lip_L']), Ds, De)+cyl(S(s1-E['lip_L']), S(s1), De, E['lip_D'] or De-3)
    def pad(a, b, ra, rb):      # 바닥 (인쇄 면) 까지 45도로 내려온 살: 밑벽을 두껍게
        a, b = np.array(a, float), np.array(b, float); n = np.cross([0, 0, 1.], U(b-a)); f = E['flat']; return Manifold.hull_points(np.array([p+n*s*w+[0, 0, z] for p, r in ((a, ra), (b, rb)) for s in (1, -1) for w, z in ((r/np.sqrt(2), -r/np.sqrt(2)), (r*np.sqrt(2)-f, -f))]))
    q = q+pad(Y(ym), Y(y1), D/2, D/2)+pad(Y(y0+2), Y(ym-3), D2/2, D2/2)+pad(S(0), S(E['taper_s']), Ds/2, Ds/2)+pad(S(E['taper_s']), S(s1-E['lip_L']), Ds/2, De/2)
    q = q+Manifold.batch_hull([cyl(Y(E['hull_y0']), Y(y1), D), cyl(S(E['hull_s']-1), S(E['hull_s']+1), Ds)]); q = q^box((-80, -200, -E['flat']), (80, max(y1, E['clip_y'])-H['bar_y'], 80)); q = q-tear(T, Y(y0-1), Y(max(y1, E['clip_y'])+1))-tear(d, S(TU['leg_s0']), S(s1+1)); c_ = E['end_ch']; q = q-cyl(S(TU['leg_s0']+c_), S(TU['leg_s0']+E['end_L']), d+2*E['end_gap'], d) if E['end_gap'] else q; rn = [(d/2+E['end_gap']-c_*(1-np.sin(t)), TU['leg_s0']+c_*(1-np.cos(t))) for t in np.linspace(0, np.pi/2, 7 if E.get('end_arc') else 2)]; q = q-union([cyl(S(v[1]), S(w[1]+.01), 2*v[0], 2*w[0]) for v, w in zip(rn, rn[1:])]) if c_ else q; q = q-union([cyl(tuple(p+np.array([0, 0, 8.])), tuple(p+np.array([0, 0, 40.])), E['fill_D']) for p in (u*E['fill_s'], np.array(Y(E['fill_y']), float))]); q = q-(cyl(S(TU['leg_s0']), S(TU['leg_s0']+E['relief_L']), E['relief_D'])^box((-80, -80, -E['relief_z']), (80, 80, E['relief_z']))) if E['relief_L'] else q      # 관 끝 양옆만 띄움: 바닥 모서리에 힘이 몰리지 않게. 위아래는 살을 남김
    return q.transform(M)
def B10():
    """발. 밑에 산 글라이드 (Ø25, 볼록한 것) 를 나사로 붙임. 찌그러지면 핀은 받침에 붙은 채 기둥 속으로 올라감"""
    f = FT; c = lambda h0, h1, d, d2=None: cyl((0, 0, h0), (0, 0, h1), d, d2); hb, ht = f['base_h'], TU['rod_h']; hc = ht-f['cap_h']+f['roof_up']; bore = f['pin_D']+GL; v = (f['boss_D']-bore)/2; bt = hc-H['crush']; top = ht+f['post_L']
    q = c(f['glide_h'], ht, f['can_D'])+c(ht-.1, top-1, f['post_D'])+c(top-1, top, f['post_D'], f['post_D']-1.4); q = q-(c(bt-v, hc-v, f['boss_D'])+c(hc-v, hc, f['boss_D'], bore)); q = q+c(bt-v-1, bt-v, f['boss_D'])+c(bt-v, bt, f['boss_D'], bore); return q-c(0, 60, bore)
def foam(): return cyl((0, 0, FT['base_h']), (0, 0, TU['rod_h']-FT['cap_h']), FT['can_D']+4)      # 찌그러지는 자리 (보강 자리로 씀)
def boss(): return cyl((0, 0, 0), (0, 0, TU['rod_h']-FT['cap_h']+FT['roof_up']-H['crush']+.1), FT['boss_D']+.2)
def B11():
    """다리관 끝 마개: 관 겉에 붙고 턱이 부싱을 막음. 턱을 바닥에 놓고 인쇄"""
    c = Q['cap']; Z = lambda a, b, d, d2=None: cyl((0, 0, a), (0, 0, b), d, d2); L, D, b = c['L'], c['OD'], H['leg'][0]+GL
    return Z(0, 1, D-2, D)+Z(1, L-.8, D)+Z(L-.8, L, D, D-1.6)-Z(-1, L, c['hole'])-Z(c['lip'], L+1, b)
def onaxis(m, i, s0, up=False): C, F_, u, L = axis(i); z = -u if up else u; x = U(np.cross([0, 1., 0], z)); return m.transform(np.c_[x, np.cross(z, x), z, C+u*s0])
def foot(i): return onaxis(load('B10'), i, axis(i)[3], True)
def cap(i): return onaxis(load('B11'), i, axis(i)[3]-TU['leg_h']+Q['cap']['lip'], True)
def tubes(i):      # 오른쪽 다리의 산 것들 (자리 확인용, 다 펴진 상태)
    C, F_, u, L = axis(i); p = lambda s: tuple(C+u*s); T = lambda D, d, a, b: cyl(p(a), p(b), D)-cyl(p(a-1), p(b+1), d); (B, bi), (D, di), (r, ri) = H['bar'], H['leg'], H['rod']; b, o, k, S = Q['bush'], Q['pom'], Q['stop'], Q['spring']; e = L-TU['leg_h']; s0, s1 = TU['leg_s0'], TU['rod_s0']; y = TU['bar_end']; w = e-b['L']-k['oring']-.1; iy = TU['inner_y']
    return dict(가로관=cyl((C[0], -y, C[2]), (C[0], y, C[2]), B)-cyl((C[0], -y-1, C[2]), (C[0], y+1, C[2]), bi), 속관=both(cyl((C[0], iy[0], C[2]), (C[0], iy[1], C[2]), TU['inner'][0])-cyl((C[0], 0, C[2]), (C[0], 210, C[2]), TU['inner'][1])), 다리관=T(D, di, s0, e), 부싱=T(b['OD'], b['ID'], e-b['L'], e), 봉=T(r, ri, s1, L-TU['rod_h']), 위고리=T(o['OD'], o['ID'], s1, s1+o['L']-o['lip'])+T(o['OD'], o['lip_ID'], s1-o['lip'], s1), 멈춤고리=T(k['OD'], k['ID'], w-k['L'], w), 오링=T(17.6, k['ID'], w, w+k['oring']), 스프링=T(S['OD'], S['OD']-2*S['wire'], s0, s0+S['fitted']), 발핀=T(FT['pin_D'], 6., L-FT['glide_h']-FT['pin_L'], L-FT['glide_h']), 글라이드=cyl(p(L-FT['glide_h']), p(L-3), FT['glide_D'])+cyl(p(L-3), p(L), FT['glide_D'], 8))
def make(n): return {'B10': B10, 'B11': B11}[n]() if n in ('B10', 'B11') else dict(B7=B7, B9=B9)[n[:2]](0 if n[2] == 'F' else 1)
ALL = ['B7F', 'B7R', 'B9F', 'B9R', 'B10', 'B11']
if __name__ == '__main__':
    for n in sys.argv[1:] or ALL: m = make(n); D = sorted(m.decompose(), key=lambda d: -d.volume()); print(n, 'g', round(m.volume()*RHO, 1), len(D), [round(d.volume(), 1) for d in D[1:4]], np.round(m.bounding_box(), 1).tolist(), flush=True); save(n, D[0])
