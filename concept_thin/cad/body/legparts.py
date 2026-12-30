"""다리: B7F/B7R 안장, B8F/B8R 안장 블록, B9F/B9R 꺾쇠, B10 발 (넷 다 같음), B11 다리관 끝 마개. 오른쪽 (y+) 것을 만들고 왼쪽은 거울. bash ../lap.sh body legparts.py [이름 ...]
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
def bolts(i): return [x for x in (float(k) for k in BO['seat']) if abs(x-H['bar_x'][i]) < 60]
YB = IF['saddles']['y']
def B7(i):
    x, z = H['bar_x'][i], H['bar_z'][i]; q = lev_h(i)^box((-200, -Q['saddle']['y'], 0), (600, Q['saddle']['y'], 90)); q = q-cyl((x, -120, z), (x, 120, z), H['bar'][0]+GL); R, r, e = Q['saddle']['mouth_R'], (H['bar'][0]+GL)/2, Q['saddle']['y']
    a = np.linspace(0, np.pi/4, 9); pr = [(r+R*(1-np.cos(t)), e-R*np.sin(np.pi/4)+R*np.sin(t)) for t in a]      # 관이 나가는 입구를 R 로 둥글림 (45도까지만: 받침 없이 인쇄)
    q = q-both(union([cyl((x, y0-.001, z), (x, y1+.001, z), 2*r0, 2*r1) for (r0, y0), (r1, y1) in zip(pr[:-1], pr[1:])]+[cyl((x, pr[-1][1], z), (x, pr[-1][1]+3, z), 2*pr[-1][0])]))
    if i:      # x 344 볼트: 겉모양이 잘록한 곳이라 머리 위 살이 비어 있었음. 볼트 둘레만 채움 (y 를 세워 인쇄: 허공에서 시작하지 않게 45도로 좁아짐)
        k = Q['fill']; (x0, xm, x1), (z0, zb, z1), w, d = k['x'], k['z'], k['half'], k['x'][2]-k['x'][1]; g = Manifold.batch_hull([box((x0, YB-w, z0), (x1, YB+w, z1)), box((x0, YB-w-d, z0), (xm, YB, z1)), box((x0, YB, z0), (x1-1.5, YB+w+k['ramp'], zb))]); q = q+both(g-cached(f'sad{i}_{H["bar_z"][i]:g}_b', None, None, None, None))
    for xb in bolts(i): s = BO['seat'][f'{xb:g}']; q = q-both(cyl((xb, YB, 0), (xb, YB, 90), BO['d'])+cyl((xb, YB, 0), (xb, YB, s), BO['head_D']))
    q = max(q.decompose(), key=lambda d: d.volume()); return q
def bushend(x): k = P['pin']; return YP+(k['relief']-.2 if x > k['strip']['x0']-.3 else 0)+k['bush']['L']
def B8(i):
    """앞뒤 블록. 앞은 판 쪽 면 (y 32.6), 뒤는 바깥 면 (y 49.5) 을 바닥에 놓고 인쇄. 밑은 배 속면을 따름. 뒤 블록의 가운데 띠는 바닥까지 내려옴 (12-30: 전에는 15 mm 가 허공에 걸렸음)"""
    y0, y1 = YP+(P['pin']['b8r_glue'] if i else .1), 49.5; bx = lambda x0, x1, z0, z1, y=y1: box((x0, y0, z0), (x1, y, z1)); K = IF['keel']['holes']
    wedge = lambda x, u, z, a: Manifold.hull_points(np.array([(x+u*dx, y, z+dz) for dx, dz in ((-3, .2), (-3, -a), (0, -a), (a, 0), (a, .2)) for y in (y0, y0+5)], float))      # 기둥과 띠가 만나는 안쪽 모서리의 45도 살
    if i == 0: q = union([wedge(42, 1, 49.3, 7), wedge(98, -1, 49.3, 7), bx(26, 42, 40, 61), bx(98, 114, 40, 61), bx(63.5, 76.5, 48, 60.5), bx(30, 110, 49.3, 59.5, y0+5)]); S = [(h['x'], h['z'], 46.9) for h in K if h['k'].startswith('앞다리')]
    else: q = union([bx(265.8, 279, 55, 74), bx(270, 300, 55, 64.6), bx(294, 326, 60, 77.5), bx(320, 349, 60, 78)]); S = [(h['x'], h['z'], BO['rear_seat'][0 if h['x'] < 290 else 1]) for h in K if h['k'].startswith(('뒷다리', '꼬리관 뒤'))]+[tuple(P['pin']['strip']['screw'])]
    q = q^lev(1.4)
    if i:      # 뿌리 핀 (옆판에 붙은 관) 이 지나갈 구멍, 옆판 바깥 덧판 자리
        k = P['pin']; d = IF['keel']['pin_doubler']; q = q-cyl((k['x'], 0, k['z']), (k['x'], 90, k['z']), k['clear'])-cyl((k['disc']['x'], 0, k['disc']['z']), (k['disc']['x'], k['disc']['floor'], k['disc']['z']), k['disc']['pocket'])-box((k['strip']['x0']-.3, 0, 40), (k['strip']['x1']+.3, YP+k['relief'], d['z'][1]+.5))
    for x, z, ys in S: big = i and x == P['pin']['strip']['screw'][0]; q = q-cyl((x, 0, z), (x, 90, z), P['pin']['strip']['screw_d']+.4 if big else 3.4)-(Manifold() if big else cyl((x, ys, z), (x, 90, z), 6.6))
    for x, z, ys in S:      # 힘이 큰 두 나사: 판 쪽 구멍에 알루미늄 관 (바깥 Ø5) 을 붙여 눌림을 넓힘
        if x in P['pin']['bush']['x']: q = q-cyl((x, 0, z), (x, bushend(x), z), P['pin']['bush']['hole'])
    for xb in bolts(i): t = BO['seat'][f'{xb:g}']+BO['len']; w = BO['nut_w']/2; q = q-cyl((xb, YB, 0), (xb, YB, t+.6), BO['d'])-box((xb-w, YB-w/np.cos(np.pi/6), t-BO['nut_h']), (xb+w, 90, t))
    return q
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
def make(n): return {'B10': B10, 'B11': B11}[n]() if n in ('B10', 'B11') else dict(B7=B7, B8=B8, B9=B9)[n[:2]](0 if n[2] == 'F' else 1)
ALL = ['B7F', 'B7R', 'B8F', 'B8R', 'B9F', 'B9R', 'B10', 'B11']
if __name__ == '__main__':
    for n in sys.argv[1:] or ALL: m = make(n); D = sorted(m.decompose(), key=lambda d: -d.volume()); print(n, 'g', round(m.volume()*RHO, 1), len(D), [round(d.volume(), 1) for d in D[1:4]], np.round(m.bounding_box(), 1).tolist(), flush=True); save(n, D[0])
