"""다리: B7F/B7R 안장, B8F/B8R 안장 블록, B9F/B9R 꺾쇠, B10F/B10R 발, B11 부싱·멈춤 고리·스프링 누름 마개. 오른쪽 (y+) 것을 만들고 왼쪽은 거울. bash ../lap.sh body legparts.py [이름 ...]
다리 축: 꺾인 점 C 에서 땅 닿는 점 F 로. s = C 에서 잰 거리, h = F 에서 위로 잰 거리"""
from body_lib import *
P = json.load(open(HERE/'params.json', encoding='utf8')); Q = P['legs']; H = Q['hoop']; FT, GL = Q['foot'], P['fit']['glue']; BO = Q['bolt']; YP = IF['keel']['y']+IF['keel']['t']/2
U = lambda v: np.array(v, float)/np.linalg.norm(v)
def axis(i): C, F_ = np.array([H['bar_x'][i], H['bar_y'], H['bar_z'][i]]), np.array(H['foot'][i]); return C, F_, U(F_-C), float(np.linalg.norm(F_-C))
def lev_h(i):      # 안장: 안장을 넣은 겉모양 - 배 (틈). 얇게 사라지는 가장자리는 edge 두께에서 끊음
    x = H['bar_x'][i]; S = Q['saddle']; lo, hi = (x-52, -99.5, 12), (x+52, 99.5, 70); h_ = (.8, .9, .6); k = f'sad{i}_{H["bar_z"][i]:g}_'      # 세 면을 따로 만들어 자름 (한 번에 만들면 가장자리가 톱니가 됨)
    a = cached(k+'a', lambda p: F(p, dict(H)), lo, hi, h_, 0., .012, 2); b = cached(k+'b', lambda p: F(p)-S['gap'], (x-54, -101, 12), (x+54, 101, 72), h_, 0., .012, 2); c = cached(k+f'c{S["edge"]:g}', lambda p: S['edge']-(F(p)-F(p, dict(H))), lo, hi, h_, 0., .012, 1)
    return (a^c)-b
def bolts(i): return [x for x in (float(k) for k in BO['seat']) if abs(x-H['bar_x'][i]) < 60]
YB = IF['saddles']['y']
def B7(i):
    x, z = H['bar_x'][i], H['bar_z'][i]; q = lev_h(i)^box((-200, -Q['saddle']['y'], 0), (600, Q['saddle']['y'], 90)); q = q-cyl((x, -120, z), (x, 120, z), H['bar'][0]+GL)
    for xb in bolts(i): s = BO['seat'][f'{xb:g}']; q = q-both(cyl((xb, YB, 0), (xb, YB, 90), BO['d'])+cyl((xb, YB, 0), (xb, YB, s), BO['head_D']))
    return max(q.decompose(), key=lambda d: d.volume())
def B8(i):
    """앞뒤 블록. 판 쪽 면 (y 32.6) 을 바닥에 놓고 인쇄, 너트 홈은 위로 열림. 밑은 배 속면을 따름"""
    y0, y1 = YP+.1, 49.5; bx = lambda x0, x1, z0, z1, y=y1: box((x0, y0, z0), (x1, y, z1)); K = IF['keel']['holes']
    if i == 0: q = union([bx(26, 42, 40, 61), bx(98, 114, 40, 61), bx(63.5, 76.5, 48, 60.5), bx(30, 110, 49.3, 59.5, y0+5)]); S = [(h['x'], h['z'], 46.9) for h in K if h['k'].startswith('앞다리')]
    else: q = union([bx(265.8, 279, 55, 74), bx(270, 300, 55, 64.6, y0+9), bx(294, 326, 60, 77.5, y0+11.5), bx(320, 349, 60, 76, y0+5), bx(336, 349, 60, 76)]); S = [(h['x'], h['z'], 46.9 if h['x'] < 290 else 41.4) for h in K if h['k'].startswith(('뒷다리', '꼬리관 뒤'))]
    q = q^lev(1.4)
    if i: q = q-cyl((286, 0, 72), (286, 90, 72), 15.4)
    for x, z, ys in S: q = q-cyl((x, 0, z), (x, 90, z), 3.4)-cyl((x, ys, z), (x, 90, z), 6.6)
    for xb in bolts(i): t = BO['seat'][f'{xb:g}']+BO['len']; w = BO['nut_w']/2; q = q-cyl((xb, YB, 0), (xb, YB, t+.6), BO['d'])-box((xb-w, YB-w/np.cos(np.pi/6), t-BO['nut_h']), (xb+w, 90, t))
    return q
def frame(i):      # 꺾쇠 제 자리: x = 바깥쪽 (굽은 쪽 반대), y = 가로관이 나가는 쪽, z = 두 관 면에 수직. 원점 = 굽은 원의 가운데
    C, F_, u, L = axis(i); t = np.array([0, 1., 0]); th = np.arccos(u@t); b = U(u-(u@t)*t); R = H['bend']/np.tan(th/2); X, Z = -b, np.cross(-b, t); o = C-H['bend']*t-R*X; return np.c_[X, t, Z, o], th, R
def B9(i):
    M, th, R = frame(i); D = H['elbow']; fl = Q['flat']; k = D/2/np.sqrt(2); a = np.linspace(-np.pi/4, 5*np.pi/4, 120); w = 2*k-fl; sec = np.r_[np.c_[D/2*np.cos(a), D/2*np.sin(a)], [(-w, -fl), (w, -fl)]]; cs = CrossSection([sec]); G_ = H['grip']-H['bend']; T, d = H['bar'][0]+GL, H['leg'][0]+GL
    ln = lambda c, L, e=0: c.extrude(L+e).translate((0, 0, -e))      # 단면 (x, z) 를 y 로
    Ay = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0]], float); mk = lambda c, L, e=0: ln(c, L, e).transform(Ay) if True else None
    def tear(d): r = d/2; t = r+1.; a = np.linspace(np.pi/4, 2*np.pi-5*np.pi/4+2*np.pi, 90); c = CrossSection.circle(r, 96); return c+CrossSection([np.array([(r/np.sqrt(2), r/np.sqrt(2)), (np.sqrt(2)*r-t, t), (-np.sqrt(2)*r+t, t), (-r/np.sqrt(2), r/np.sqrt(2))])])
    fix = lambda m: m if m.volume() > 0 else m.mirror((0, 0, 0))
    s1 = mk(cs, G_, 0).mirror((0, 1, 0)).translate((R, 0, 0)); arc = cs.translate((R, 0)).revolve(200, np.degrees(th)); rot = lambda m: m.rotate((0, 0, np.degrees(th))); s2 = rot(mk(cs, G_).translate((R, 0, 0)))
    b1 = mk(tear(T), G_+1).mirror((0, 1, 0)).translate((R, 0, 0)); b2 = rot(mk(tear(d), G_+1).translate((R, 0, 0))); pr = rot(cyl((R, -11, 0), (R, 1, 0), Q['push'][0]+GL)); q = s1+arc+s2-b1-b2-pr
    return q.transform(M)
def B10(i):
    C, F_, u, L = axis(i); a = -u; p = lambda h: F_+a*h; c = lambda h0, h1, d, d2=None: cyl(p(h0), p(h1), d, d2); f = FT; hb, hc, ht = f['base_h'], H['foot_h']-f['cap_h'], H['foot_h']; bore = f['pin_D']+GL; v = (f['boss_D']-bore)/2; bt = hc-H['crush']
    q = c(-9, hb, f['base_D'])+c(hb-.5, ht, f['can_D'])+c(ht-.1, ht+f['post_L']-1, f['post_D'])+c(ht+f['post_L']-1, ht+f['post_L'], f['post_D'], f['post_D']-1.4); q = q-(c(bt-v, hc-v, f['boss_D'])+c(hc-v, hc, f['boss_D'], bore)); q = q+c(bt-v-1, bt-v, f['boss_D'])+c(bt-v, bt, f['boss_D'], bore); q = q-c(5, 60, bore)
    return q-box((F_[0]-60, F_[1]-60, F_[2]-60), (F_[0]+60, F_[1]+60, F_[2]+f['rubber']))
def foam(i): C, F_, u, L = axis(i); p = lambda h: F_-u*h; hc = H['foot_h']-FT['cap_h']; return cyl(p(FT['base_h']), p(hc), FT['can_D']+4)      # 찌그러지는 자리 (보강 자리로 씀)
def boss(i): C, F_, u, L = axis(i); p = lambda h: F_-u*h; hc = H['foot_h']-FT['cap_h']; return cyl(p(-5), p(hc-H['crush']+.1), FT['boss_D']+.2)
def ring(D, d, L, ch=.6): q = Manifold.cylinder(L, D/2, D/2, 128)-Manifold.cylinder(L+2, d/2, d/2, 128).translate((0, 0, -1)); return q-Manifold.cylinder(ch, d/2+ch, d/2, 128)-Manifold.cylinder(ch, d/2, d/2+ch, 128).translate((0, 0, L-ch))
def SM(): b = Q['bush_L']; D = H['leg'][1]; r = H['rod'][0]; pd = Q['push']; return dict(B11A=ring(D-.3, r+.2, b), B11B=ring(D-.2, r+.3, b), B11C=ring(D-1., r+.3, b), B11D=Manifold.cylinder(3, H['rod'][1]/2-.25, H['rod'][1]/2-.25, 96)+Manifold.cylinder(13, pd[1]/2-.12, pd[1]/2-.12, 64))
def onaxis(m, i, s0, up=False): C, F_, u, L = axis(i); z = -u if up else u; x = U(np.cross([0, 1., 0], z)); return m.transform(np.c_[x, np.cross(z, x), z, C+u*s0])
def tubes(i, stroke=0., crush=0.):      # 오른쪽 다리의 산 관과 작은 부품 (자리 확인용)
    C, F_, u, L = axis(i); p = lambda s: tuple(C+u*s); T = lambda D, d, a, b: cyl(p(a), p(b), D)-cyl(p(a-1), p(b+1), d); (B, bi), (D, di), (r, ri) = H['bar'], H['leg'], H['rod']; b = Q['bush_L']; e = L-H['ext']; rt, rb = L-H['foot_h']-H['rod_L']-stroke, L-H['foot_h']-stroke; y = H['bar_y']-H['bend']; S = SM(); st = rb-FT['post_L']-Q['spring_fit']+stroke
    return dict(가로관=cyl((C[0], -y, C[2]), (C[0], y, C[2]), B)-cyl((C[0], -y-1, C[2]), (C[0], y+1, C[2]), bi), 다리관=T(D, di, H['bend'], e), 봉=T(r, ri, rt, rb), 버팀봉=T(*Q['push'], 5.2, st-3), 스프링=T(Q['spring_OD'], Q['spring_OD']-2*H['wire'], st, rb-FT['post_L']), 발핀=T(FT['pin_D'], 6., L-43-stroke-crush, L-5-stroke-crush), 아래부싱=onaxis(S['B11A'], i, e-b), 위부싱=onaxis(S['B11B'], i, rt), 멈춤고리=onaxis(S['B11C'], i, e-2*b-.1-stroke), 누름마개=onaxis(S['B11D'], i, st, True))
def make(n):
    if n[:3] == 'B11': return SM()[n]
    i = 0 if n[2] == 'F' else 1; return dict(B7=B7, B8=B8, B9=B9, B10=B10)[n[:-1] if n[-1] in 'FR' else n](i) if n[:3] != 'B10' else B10(0 if n[3] == 'F' else 1)
ALL = ['B7F', 'B7R', 'B8F', 'B8R', 'B9F', 'B9R', 'B10F', 'B10R', 'B11A', 'B11B', 'B11C', 'B11D']
if __name__ == '__main__':
    for n in sys.argv[1:] or ALL: m = make(n); D = sorted(m.decompose(), key=lambda d: -d.volume()); print(n, 'g', round(m.volume()*RHO, 1), len(D), [round(d.volume(), 1) for d in D[1:4]], np.round(m.bounding_box(), 1).tolist(), flush=True); save(n, D[0])
