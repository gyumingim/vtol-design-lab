"""강도 계산에 쓰는 살 두께·길이를 진짜 부품 그물에서 잰다 -> out/walls.json.  python ../runjob.py 13 walls.py
그물 = out/*.npz (stl/ 은 이것을 인쇄 자세로 돌려 저장한 것. stl_same() 이 같은지 확인). strength.py 는 이 값과 정해 둔 값 (walls_design.json) 가운데 불리한 쪽을 쓰고, 잰 값이 정해 둔 값보다 나쁘면 실패로 끝남.
정해 둔 값은 부품을 일부러 바꾸고 눈으로 확인한 뒤에만 고침:  walls.py --정함 [이름 앞부분 ...]"""
from body_lib import *; import datetime
P = json.load(open(HERE/'params.json', encoding='utf8')); W = {}; _r = {}
class Ray:
    def __init__(s, m): q = m.to_mesh64(); t = np.array(q.vert_properties)[:, :3][np.array(q.tri_verts)]; s.a, s.e1, s.e2 = t[:, 0], t[:, 1]-t[:, 0], t[:, 2]-t[:, 0]; s.c = t.mean(1); s.r2 = ((t-s.c[:, None])**2).sum(2).max(1); s.c2 = (s.c**2).sum(1)      # 세모마다 감싸는 공 (멀리 있는 세모를 먼저 버려 빨리 셈)
    def walls(s, p, d):      # 광선이 지나는 살 [(들어감, 나옴)], p 는 살 밖
        d = np.array(d, float); d /= np.linalg.norm(d); p = np.array(p, float)+np.array([1.3e-5, 2.7e-5, 1.9e-5]); g = np.flatnonzero(s.c2-2*(s.c@p)+p@p-(s.c@d-p@d)**2 <= s.r2*1.001+1e-3); a_, e1, e2 = s.a[g], s.e1[g], s.e2[g]
        h = np.cross(d, e2); k = (e1*h).sum(1); ok = np.abs(k) > 1e-12; k = np.where(ok, k, 1.); w = p-a_; u = (w*h).sum(1)/k; q = np.cross(w, e1); v = q@d/k; t = (e2*q).sum(1)/k; t = np.sort(t[ok & (u >= 0) & (v >= 0) & (u+v <= 1) & (t > 0)]); return [(float(a), float(b)) for a, b in zip(t[::2], t[1::2])]
def R(n):
    if n not in _r: _r[n] = Ray(load(n))
    return _r[n]
def has(w, lo, hi): return [b-a for a, b in w if b > lo and a < hi]      # lo~hi 에 걸친 살의 두께
def put(k, v, how, far=False): W[k] = dict(v=round(float(v), 3), far=far, how=how)      # far = 팔 길이: 계산에 쓴 값이 잰 값보다 작으면 안 됨
RG = np.arange(0, 2*np.pi, np.pi/12)
def ring(n, c, ax, r, lo, hi, back=60.):      # 구멍 둘레 r 에서 구멍 방향으로 잰 가장 얇은 살. lo, hi = 축 위 자리
    ax = np.array(ax, float); a = np.cross(ax, [.3, .5, .8]); a /= np.linalg.norm(a); b = np.cross(ax, a); o = []
    for t in RG: w = has(R(n).walls(np.array(c, float)+r*(np.cos(t)*a+np.sin(t)*b)-ax*back, ax), lo+back, hi+back); o.append(w[0] if w else 0.)
    return min(o)
def nose():
    N = P['nose']; z0 = IF['nose']['thrust_z']; r = N['motor']['bolt_circle']/2/np.sqrt(2); x0, t = N['motor_x'], N['plate_t']; put('B4.판', min(ring('B4', (x0, a*r, z0+b*r), (1, 0, 0), 2.6, 0, t) for a in (1, -1) for b in (1, -1)), '모터 나사 둘레 앞판')
    put('B4.팔', max(R('B4').walls((x0+t+.4, 0., z0+b*r), (0, a, 0))[0][0]-r for a in (1, -1) for b in (1, -1)), '나사에서 옆 살까지', True); YP = IF['keel']['y']-IF['keel']['t']/2; HZ = sorted({h['z'] for h in IF['keel']['holes'] if h['k'].startswith('코')})
    s = load('B4').transform(np.array([[0, 1., 0, 0], [0, 0, 1., 0], [1., 0, 0, -(x0+t+.5)]])).slice(0.); put('B4.레일 넓이', min((s^CrossSection.square((9.5, 9.4)).translate((YP-9.5 if a > 0 else -YP, z-4.7))).area() for a in (1, -1) for z in HZ), '앞판 바로 뒤 레일 하나의 단면')
    import nose as NO; put('B0.머리 밑', min(ring('B0', (x, a*y, z), (0, -a, 0), 2.6, -1, 5, 20) for x, y, z in NO.screws() for a in (1, -1)), '코 덮개 나사 머리 밑, r 2.6 에서 가장 얇은 곳 = z 80 나사의 이음면 쪽 모서리 (z 59 는 1.41, 둘레 평균 1.6~1.7. 머리 밖 r 2.95 의 짧은 구간은 0.32~0.65). 45도 깎기 때문, 2026-12-30 잼')
def tray():
    import mounts as M; T = M.tray_T(); Q = load('B5').transform(np.linalg.inv(np.vstack([T, [0, 0, 0, 1]]))[:3]); _r['B5t'] = Ray(Q); w = R('B5t'); X = np.arange(-49.5, 50, .5); f = [sum(has(w.walls((x, 0., -20), (0, 0, 1)), 18, 22)) for x in X]; put('B5.바닥', min(v for v in f if v > .5), '바닥판'); put('B5.폭', .5*sum(v > .5 for v in f), '가운데에서 살이 있는 폭')
    Rm = np.linalg.inv(np.vstack([T, [0, 0, 0, 1]])); Y1 = IF['keel']['y']-IF['keel']['t']/2; put('B5.귀', min(ring('B5t', (*(Rm@[h['x'], 0, h['z'], 1])[:1], s*(Y1-1.7), (Rm@[h['x'], 0, h['z'], 1])[2]), (0, s, 0), 2.1, -2.2, 2, 15) for h in IF['keel']['holes'] if h['k'].startswith('앞다리') for s in (1, -1)), 'M3 너트 밑 살 (구멍 둘레)')
    bc = ((np.array(M.PK['battery']['c'])-T[:, 3])@T[:, :3])[0]; lb = M.PK['battery']['d'][0]/2+1; tb = []; wd = []; ht = []
    for e in (1, -1):
        xm = bc+e*(lb+1.25)
        for s in (1, -1): tb.append(sum(has(w.walls((xm-20, s*13.5, 4.), (1, 0, 0)), 17, 23))); wd.append(sum(has(w.walls((xm, 0., 4.), (0, s, 0)), 7, 20))); ht.append(max(b for a, b in w.walls((xm, s*13.5, -20), (0, 0, 1)))-21)
    put('B5.턱', min(tb), '멈춤턱 두께'); put('B5.턱 폭', min(wd), '멈춤턱 폭'); put('B5.턱 높이', max(ht), '바닥판 위로 솟은 높이', True)
def seam():
    S = P['body']['seam'][1]; a, b = load('B1').bounding_box(), load('B2').bounding_box(); put('이음.길이', a[3]-b[0], 'B1 혀가 B2 속에 들어간 길이'); X = np.array([[0, 1., 0, 0], [0, 0, 1., 0], [1., 0, 0, -(S+6)]]); from scipy.spatial import cKDTree as KD
    def dense(m, k):
        o, l = [], []
        for p in m.transform(X).slice(0.).to_polygons():
            for u, v in zip(p, np.roll(p, -1, 0)): L = np.linalg.norm(v-u); n = max(1, int(L/k)); o.append(u+(v-u)*((np.arange(n)+.5)/n)[:, None]); l.append(np.full(n, L/n))
        return np.concatenate(o), np.concatenate(l)
    p, l = dense(load('B1'), .3); q, _ = dense(load('B2'), .05); d = KD(q).query(p)[0]; put('이음.둘레', l[d < .3].sum(), f'x {S+6:g} 단면에서 두 부품이 0.3 안으로 마주 보는 길이')
def covers():
    import body as BO; n = lambda x, y: np.array([zskin(x-1, y)-zskin(x+1, y), zskin(x, y-1)-zskin(x, y+1), 2.])/2
    def th(k, x, y): d = -n(x, y); d /= np.linalg.norm(d); w = R(k).walls(np.array([x, y, zskin(x, y)])-d*5, d); return w[0][1]-w[0][0]
    X = np.arange(40, 120, 8.); put('HB.판', min(th('HB', x, y) for x in X for y in (-20, 0, 20)), '뚜껑 판'); put('HB.살대', min(max(th('HB', x, s*12+v) for v in (-.2, 0, .2)) for x in X for s in (1, -1))-1, '살대 높이'); put('HB.살대 폭', min(min(b-a for a, b in R('HB').walls((x, s*12-6, zskin(x, s*12)-3.5), (0, 1, 0)) if a < 7) for x in X for s in (1, -1)), '살대 폭')
    CX = np.arange(50, 126, 8.); put('CF.판', min(th('CF', x, y) for x in CX for y in (56, 63, -56)), '덮개 판'); put('CF.살대', min(max(th('CF', x, y+v) for v in (-.2, 0, .2)) for x in CX for y in (50, -50))-1, '살대 높이'); in_ = lambda x, a: next(y for y in np.arange(25, 90, .5) if (lambda w: w and w[0][1]-w[0][0] > .5)(R('CF').walls((x, a*y, zskin(x, a*y)+5), (0, 0, -1)))); put('CF.폭', max(94-in_(x, a) for x in CX for a in (1, -1)), '옆 나사 줄 (y 94) 에서 안쪽 끝까지', True)
    for k, L in (('CF', [s for s in BO.bodyscrews() if s.x < BO.S2]), ('CR', [s for s in BO.bodyscrews() if s.x > BO.S2 and s.x < 334]), ('HB', [BO.hb_screw()]), ('HA', [BO.ha_screw()])): q = [[(lambda v: v[0] if v else 0.)(has(R(k).walls((s.x+2.6*np.cos(t), s.y+2.6*np.sin(t), s.z+20), (0, 0, -1)), 20, 29)) for t in RG] for s in L]; put(k+'.머리 밑', min(np.mean(v) for v in q), f'나사 머리 밑 (둘레 평균. 살이 있는 둘레 {100*min(np.mean(np.array(v) > .5) for v in q):.0f} % 이상)')
    x, y, z = BO.tail_screw(); put('B3.머리 밑', min(ring('B3', (x, a*y, z), (0, -a, 0), 2.6, 0, 5, 20) for a in (1, -1)), '나사 머리 밑')
def plug():
    """전원 플러그 받침: 껍질에 붙은 다리와 옆판 쪽 벽 사이를 건너는 판과 살대 두 줄. 단면을 1 mm 마다 재서, 위에서 누를 때 가장 약한 자리를 찾음"""
    import mounts as M; c, d = M.PK['xt90']['c'], M.PK['xt90']['d']; yo = -(IF['keel']['y']+IF['keel']['t']/2+2.5); ya, yb = c[1]-d[1]/2+14, yo-3; m = load('E7'); L = yb-ya; a = np.clip(c[1], ya, yb)-ya; q = []
    for y in np.arange(ya+.5, yb, .5):
        A = S = I = 0.; b = m.transform(np.array([[1., 0, 0, 0], [0, 0, 1., 0], [0, -1., 0, y]])).slice(0.); z = b.bounds()
        for p in b.to_polygons(): x, h = p.T; X, H = np.roll(x, -1), np.roll(h, -1); k = x*H-X*h; A += k.sum()/2; S += ((h+H)*k).sum()/6; I += ((h*h+h*H+H*H)*k).sum()/12
        e = S/A; w = (I-A*e*e)/max(z[3]-e, e-z[1]); t = y-ya; f = (L-a)/L*t if t < a else a/L*(L-t); q.append((f/w, w, f, y))
    m_ = max(q); put('E7.단면', m_[1], f'단면 계수 mm3, y {m_[3]:.1f} (가장 약한 자리)'); put('E7.팔', m_[2], f'그 자리 휨 = 힘 x 이 팔 (다리와 벽 사이 {L:.0f} mm, 힘은 플러그 가운데)', True)
def legs():
    import legparts as LG; B, H = LG.BO, LG.H; TU, FT, E = LG.TU, LG.FT, LG.Q['elbow']
    for i, c in enumerate('FR'):
        for xb in LG.bolts(i):
            s = B['seat'][f'{xb:g}']; put(f'B8.너트 밑 {xb:g}', ring('B8'+c, (xb, LG.YB, 0), (0, 0, 1), 3.4, s+B['len']-B['nut_h']-3, s+B['len']-B['nut_h']-.05), '너트 밑 살'); put(f'B7.머리 위 {xb:g}', ring('B7'+c, (xb, LG.YB, 0), (0, 0, 1), 3.4, s, s+1), '볼트 머리 위 살'); g = np.sign(H['bar_x'][i]-xb); r = H['bar'][0]/2+LG.GL/2; q = []
            for d in np.arange(4.5, abs(H['bar_x'][i]-xb)-r, .5): h = min(max(b-a for a, b in R('B7'+c).walls((xb+g*d, y, 0), (0, 0, 1))) for y in (LG.YB-3.9, LG.YB+3.9)); q.append((d/h**2, d, h))
            m = max(q); put(f'B7.휨 자리 {xb:g}', m[2], f'볼트에서 {m[1]:g} mm, 높이 (가장 약한 자리)'); put(f'B7.휨 팔 {xb:g}', m[1], '그 자리까지 팔', True)
        M, u = LG.frame(i); m = load('B9'+c).transform(np.linalg.inv(np.vstack([M, [0, 0, 0, 1]]))[:3]); _r['L'+c] = Ray(m); w = R('L'+c); n = np.cross([0, 0, 1.], u); e = np.array([0, 0, 1.]); rl = H['leg'][0]/2+LG.GL/2
        fl = max(min(a for a, b in w.walls(u*60+9.4*(np.cos(t)*n+np.sin(t)*e), -u)) for t in RG); ss = np.arange(8, 55, .25); rad = lambda p, v, r0: (lambda q: q[0] if q and -.3 < q[0][0]-r0 < 1.7 else None)(w.walls(p, v)); mo = min(max([s for s in ss if rad(u*s, np.cos(t)*n+np.sin(t)*e, rl)] or [0]) for t in RG if np.sin(t) < .6); st = 60-fl+next(d for d in np.arange(.1, 9, .1) if all((lambda q: q and abs(q[0][0]-rl) < .3)(w.walls(u*(60-fl+d), np.cos(t)*n+np.sin(t)*e)) for t in RG if np.sin(t) < .6)); put(f'B9{c}.물림', mo-st+.25, '다리관 구멍 길이')
        by = lambda t: (np.cos(t)*np.array([1., 0, 0])+np.sin(t)*e); Yv = np.arange(E['sleeve_y0']-H['bar_y']+.25, E['sleeve_y1']-H['bar_y'], .5); T_ = [t for t in RG if abs(np.degrees(t)-90) > 46]; g = np.array([[(lambda q: q[1]-q[0] if q else 0.)(rad(np.array([0., y, 0]), by(t), rl)) for t in T_] for y in Yv]); put(f'B9{c}.가로관 접착', .5*(g > 0).mean(1).sum(), '가로관 구멍: 살이 닿는 길이 (둘레 평균)'); put(f'B9{c}.가로관 벽', g[(Yv > E['sleeve_y0']-H['bar_y']+2.2) & (Yv < 15.8)][:, [np.sin(t) < .1 and np.cos(t) > -.3 for t in T_]].min(), '가로관 둘레 가장 얇은 벽 (바닥과 바깥쪽)')
        hol = lambda p, v, c: v[2] > 0 and np.hypot(*(np.asarray(p, float)+rl*v-c)[:2]) < E['fill_D']/2+.6      # 풀 넣는 구멍을 지나는 줄은 뺌
        k = np.array([[np.inf if hol(u*s, np.cos(t)*n+np.sin(t)*e, u*E['fill_s']) else (lambda q: q[1]-q[0] if q else 0.)(rad(u*s, np.cos(t)*n+np.sin(t)*e, rl)) for t in RG] for s in np.arange(st+.437, E['socket_s']-1.6, 1.)]); put(f'B9{c}.다리관 벽', k.min(), '다리관 둘레 가장 얇은 벽')
        web = [w.walls(u*60+q*(np.cos(t)*n+np.sin(t)*e), -u) for q in (.2, 3., 6., 9.) for t in RG]; put(f'B9{c}.관 사이 살', min(a[0][1]-a[0][0] if a else 0. for a in web), '다리관 바닥과 가로관 구멍 사이')
        far_ = lambda v: v[0][1]-v[0][0] if v and -.3 < v[0][0]-rl < 4.4 else 0.; ag = np.arange(0, 2*np.pi, np.pi/18); put(f'B9{c}.가로관 온 둘레', min(np.inf if hol((0., y, 0.), by(t), np.array([0, E['fill_y']-H['bar_y'], 0])) else far_(w.walls((0., y, 0.), by(t))) for y in np.arange(E['sleeve_y0']-H['bar_y']+2.5, E['sleeve_y1']-H['bar_y']-.3, 1.5) for t in ag), '가로관 구멍 온 둘레·온 길이에서 가장 얇은 벽')
        put(f'B9{c}.물림 시작', st, '다리관이 살에 닿기 시작하는 s (바닥 둘레의 띄움은 뺌)', True)
        sd = R('B7'+c); xb, zb = H['bar_x'][i], H['bar_z'][i]; ys = np.arange(1., 97., 1.); near = np.array([[[(lambda v: v[0][1]-v[0][0] if v and abs(v[0][0]-rl) < .3 else 0.)(sd.walls((xb, a*y, zb), (np.cos(t), 0, np.sin(t)))) for t in RG] for y in ys] for a in (1, -1)]); z_ = (ys > 60) & (ys < 94)
        put(f'B7{c}.가로관 접착', (near > .3).mean(2).sum(), '안장 구멍이 관에 닿는 길이 (둘레 평균, 양쪽 더함)')
        put(f'B7{c}.관 자리 길이', (near[:, z_] > .3).mean(2).sum(1).min(), 'y 60~94 에서 관에 닿는 길이 (둘레 평균, 나쁜 쪽)'); lo_ = np.array([np.sin(t) < -.5 for t in RG]); si = np.array([abs(np.sin(t)) < .3 for t in RG]); mz = (ys >= 80) & (ys <= 93); put(f'B7{c}.입구 밑 살', near[:, mz][:, :, lo_].min(), '관이 나가는 입구 (y 80~93), 관 밑'); put(f'B7{c}.입구 옆 살', near[:, mz][:, :, si].min(), '같은 자리, 관 옆'); up = near[:, :, [int(np.argmin(abs(RG-np.pi/2)))]]; put(f'B7{c}.관 위 살', up[:, mz].min(), '같은 자리, 관 바로 위 (그 위는 0.2 띄우고 배 껍질)')
    w = R('B10'); Z = np.arange(FT['glide_h']+.05, TU['rod_h']+FT['post_L'], .1); rp = (FT['pin_D']+LG.GL)/2; hit = lambda z, t: w.walls((0, 0, z), (np.cos(t), np.sin(t), 0)); q = np.array([min((lambda v: v[0][1]-v[0][0] if v and abs(v[0][0]-rp) < .15 else 0.)(hit(z, t)) for t in RG[::3]) for z in Z]); ok = q >= 1.5; j = int(np.argmin(ok[1:]))+1 if not ok.all() else len(ok); put('B10.핀 밑', .1*ok[:j].sum(), '핀 밑 구멍에서 벽이 1.5 이상인 길이'); up = Z > Z[j]; put('B10.핀 위', min(.1*(ok & up).sum(), FT['glide_h']+FT['pin_L']-Z[up & ok].min()), '핀 위 구멍 길이'); put('B10.핀 팔', Z[up & ok].min(), '땅에서 핀 위 구멍 밑까지', True); put('B10.기둥', 2*min(hit(TU['rod_h']+5, t)[0][1] for t in RG), '기둥 지름'); put('B10.기둥 길이', Z[[bool(hit(z, 0.)) and hit(z, 0.)[0][1] < 7.2 for z in Z]].max()-TU['rod_h'], '봉 속 기둥 길이')
    w = R('B11'); Z = np.arange(.05, LG.Q['cap']['L'], .1); q = [w.walls((0, 0, z), (np.cos(t), np.sin(t), 0)) for t in (.1,) for z in Z]; a = np.array([v[0][0] if v else 99. for v in q]); put('B11.접착', .1*(np.abs(a-rl) < .1).sum(), '다리관이 붙는 길이'); put('B11.턱', .1*(a < rl-.5).sum(), '턱 두께')
def frontm3():      # 앞 블록 M3: 구멍 위쪽 살이 1.5 이상인 길이. 안장 볼트는 블록을 밑으로만 당기므로 나사는 구멍 위쪽을 누름. 밑의 너트 홈과의 막 0.73 은 힘을 안 받음
    y0 = IF['keel']['y']+IF['keel']['t']/2+.1; w = R('B8F')
    for h in [h for h in IF['keel']['holes'] if h['k'].startswith('앞다리')]:
        n = 0
        for y in np.arange(y0+.125, 50, .25): n += all((lambda v: bool(v) and v[0][0] < 1.95 and v[0][1]-v[0][0] >= 1.5)(w.walls((h['x'], y, h['z']), (np.cos(t), 0, np.sin(t)))) for t in np.radians((60, 90, 120)))
        put(f"B8F.M3 {h['x']:g}", .25*n, '나사 위쪽 살이 온전한 길이')
    b = load('B8F').bounding_box(); put('B8F.두께', b[4]-b[1], '판 쪽 면에서 바깥 면까지')
def sheet():      # 앞 덮개를 가로·세로로 잘라 가장 작은 단면
    m = load('CF'); sec = lambda M_: m.transform(np.array(M_, float)).slice(0.); X_ = lambda x: sec([[0, 1, 0, 0], [0, 0, 1, 0], [1, 0, 0, -x]]); Y_ = lambda y: sec([[0, 0, 1, 0], [1, 0, 0, 0], [0, 1, 0, -y]]); H_ = CrossSection.square((400, 400), True)
    put('CF.단면 x', min((X_(x)^H_.translate((a*(200+36), 100))).area() for x in np.arange(40.25, 149, 1.) for a in (1, -1)), '한쪽 (y 36 밖) 의 단면 mm2, x 를 바꿔 가며 가장 작은 것'); put('CF.단면 y', min((Y_(a*y)^H_.translate((100, 200+45))).area() for y in np.arange(40.25, 88, 1.) for a in (1, -1)), 'x 45 뒤의 단면 mm2, y 를 바꿔 가며 가장 작은 것')
def pin():
    k = P['pin']; w = R('B8R'); Y = np.arange(36., 45., .5); z = [min((abs(a) if a > 0 else 0.) for a, b in w.walls((k['x'], y, k['z']), (0, 0, -1))) if w.walls((k['x'], y, k['z']), (0, 0, -1)) else 99. for y in Y]; put('B8R.핀 빈틈', min(z)-7, '뿌리 핀 (Ø14) 과 B8R 살 사이')
    put('B8R.M3', min(ring('B8R', (h['x'], IF['keel']['y'], h['z']), (0, 1, 0), 2.6, 0, 6, 20) for h in IF['keel']['holes'] if h['k'].startswith(('뒷다리', '꼬리관 뒤'))), '옆판 나사가 물린 살'); b = load('B8R').bounding_box(); put('B8R.두께', b[4]-b[1], '판 쪽 면에서 바깥 면까지')
def stl_same():      # stl/ 이 지금 그물과 같은가 (부피, 크기)
    import slice_all as SA, trimesh; bad = []
    for n in sorted({n for v in SA.PLATES.values() for n in v}):
        f = HERE/f'stl/{n}.stl'; q = SA.posed(n); b = np.array(q.bounding_box()); t = trimesh.load(f) if f.exists() else None
        if t is None or abs(t.volume/q.volume()-1) > 2e-4 or np.abs(np.ptp(t.bounds, axis=0)-(b[3:]-b[:3])).max() > .02: bad.append(n)
    return bad
def measure():
    W.clear()
    for f in (nose, tray, seam, covers, sheet, plug, legs, frontm3, pin): f()
    return W
D_ = HERE/'walls_design.json'
def design(): return json.load(open(D_, encoding='utf8')) if D_.exists() else {}
if __name__ == '__main__':
    measure(); A_ = sys.argv[1:]
    if A_ and A_[0] == '--정함':
        J = design(); K = [k for k in W if len(A_) == 1 or any(k.startswith(a) for a in A_[1:])]; [print('정함', k, J.get(k), '->', W[k]['v']) for k in K]; J.update({k: float(np.ceil(W[k]['v']*20-1e-6)/20 if W[k]['far'] else np.floor(W[k]['v']*20+1e-6)/20) for k in K}); json.dump({k: J[k] for k in W if k in J}, open(D_, 'w', encoding='utf8'), ensure_ascii=False, indent=1)
    [print(f"{k:22s} {v['v']:8.2f}  {v['how']}") for k, v in W.items()]; b = stl_same(); print('STL 이 옛것:', b); json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), stl_old=b, walls=W), open(OUT/'walls.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
