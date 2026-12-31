"""코 덮개 B0 (겉모양 그물) 와 모터 받침 B4 (OCP). python nose.py -> out/B0.npz, step/ stl/"""
from body_lib import *; import occ_lib as K
P = json.load(open(HERE/'params.json', encoding='utf8')); N, FIT = P['nose'], P['fit']; ZT = IF['nose']['thrust_z']; YP = IF['keel']['y']-IF['keel']['t']/2
FL = lambda p: G.f_center(p, lip=False)      # 모터 구멍을 안 판 코
W, TT, G_ = N['wall'], N['tongue_t'], FIT['tongue']; BX = ((-100.4, -58., 36.), (-24., 58., 108.)); H = (.7, .7, .5)
cav = lambda t: cached(f'nose_in{t:.2f}', FL, (-89.5, -58., 38.), (-24., 58., 106.), H, -t)      # 코 안쪽 면 (겉에서 t 안)
def bevel(dx, g=.45): return cached(f'nose_bev{g:.2f}_{dx:.2f}', lambda p: -(p[:,0]-N['seam_x']-dx-np.minimum(FL(p)+g, 0.)), (-44., -58., 36.), (-34., 58., 108.), (.5, .7, .5), tol=.02)      # x >= 이음면 + dx - (깊이 - g): 45도 빗면. 겉 0.45 는 곧게 두어 덮개의 첫 줄이 바닥에 닿음
def yskin(x, z):      # 겉면의 y
    y = np.linspace(10, 60, 2001); f = F(np.c_[np.full(2001, x), y, np.full(2001, z)]); return float(y[np.where(f <= 0)[0].max()])
def screws(): return [(N['scr_x'], yskin(N['scr_x'], z), z) for z in N['scr_z']]
def cowl():
    O = cached('nose_out', F, (-98.8, -58., 36.), (-30., 58., 108.), (.45, .6, .45), tol=.008)^box((-99, -60, 30), (N['seam_x'], 60, 110)); q = O-cav(W)-bevel(-.2)
    for x, y, z in screws():
        pad = cyl((x, y-N['pad_t'], z), (x, y+3, z), 10.4)^O; pad += box((x, y-N['pad_t'], z-5.2), (N['seam_x'], y+3, z+5.2))^O^cyl((x, y-9, z), (x, y+9, z), 60)-bevel(-.2)
        q = q+both(pad); q = q-both(cyl((x, y-N['pad_t']-1, z), (x, y+4, z), 3.4)+cyl((x, y-N['pad_t']+(N['pad_t']-N['head_h']), z), (x, y+6, z), N['head_D']))
    return q
def tongue(ring_x1=-34.2, c=None):
    """B1 앞 끝에 붙는 혀와 인서트 기둥 (B1 이 씀). 바닥 = 혀 앞 끝"""
    x0 = N['seam_x']-N['tongue_L']; t = (cav(W+G_)-cav(W+G_+TT))^box((x0, -60, 30), (ring_x1, 60, 110)); 
    for x, y, z in screws():
        d = y-N['pad_t']-G_; t = t-both(box((x0-1, d, z-5.2-.3), (N['seam_x']+1, 70, z+5.5))); t = t+both((box((x0, d-6.9, z-5.2), (x+5.2, d, z+5.2))^cav(W+G_))+(box((x0, d-6.9, z-6.7), (N['seam_x']+2, d, z+6.7))^(cav(W+G_)-cav(W+G_+TT+2.5)))); t = t-both(cyl((x, d-9, z), (x, d+.1, z), 4.))
    c = c or load('B0'); bot = box((x0, -27, 30), (N['seam_x']+.5, 27, 55)); t = t+((cav(W+G_+TT-.1)-cav(W+G_+TT+1.4))^bot)-(union([c.translate((-d, 0, .15)) for d in np.arange(1, 14)])^bot)      # 코 밑은 앞으로 갈수록 좁지 않아서, 덮개가 앞으로 빠지는 길만큼 깎고 안쪽에 살을 더함
    return t
def shelf():
    """덮개 나사 자리 (혀가 끊긴 네 곳) 에서 껍질이 허공에서 시작하지 않게 받치는 45도 턱 (B1 에 붙음). 기둥 바깥 면에서 겉으로 올라감. 덮개 나사 자리가 앞으로 빠지는 길은 0.3 띄우고 끝은 45도로 뾰족하게"""
    S = N['seam_x']; o = Manifold()
    for x, y, z in screws(): d = y-N['pad_t']-G_; o = o+((box((-43.9, d-.4, z-5.7), (S+1.1, 70, z+5.7))^cav(.6)^bevel(0.))-box((-60, d-.5, z-7), (S-9, 70, z+7))-Manifold.batch_hull([cyl((x-q, y-9, z), (x-q, y+9, z), 11.) for q in (0, 15)]+[box((x, y-9, z-.02), (x+5.5*np.sqrt(2), y+9, z+.02))]))
    return both(o)
def mount():
    """모터 받침: 앞판 (모터 뒷면 x motor_x) + 옆볼. 인쇄는 앞판을 바닥에"""
    x0, t = N['motor_x'], N['plate_t']; r = N['motor']['bolt_circle']/2/np.sqrt(2); HX = sorted({h['x'] for h in IF['keel']['holes'] if h['k'].startswith('코')}); HZ = sorted({h['z'] for h in IF['keel']['holes'] if h['k'].startswith('코')}); x1 = max(HX)+5; zl, zh = HZ[0]-4.7, HZ[1]+4.7
    c = 5.; out = [(-YP, zl+6), (-YP+6, zl), (YP-6, zl), (YP, zl+6), (YP, zh), (YP-9, zh+5), (-YP+9, zh+5), (-YP, zh)]; q = K.prism([(x0, a, b) for a, b in out], (t, 0, 0))
    for s in (1, -1):
        B = lambda x_, a, b, z0, z1: K.box((x_, min(s*a, s*b), z0), (x1, max(s*a, s*b), z1)); w = [B(x0+1, YP, YP-4.5, zl+2, zh)]+[B(x0+t-.5, YP, YP-9.5, z-4.7, z+4.7) for z in HZ]
        w += [K.prism([(x0+t-.01, s*(YP-4), zl+2), (x0+t-.01, s*(YP-17), zl+2), (x0+t+13, s*(YP-4), zl+2)], (0, 0, zh-zl-2))]      # 앞판과 옆볼 사이 살
        q = K.fuse(q, *w); cutz = (HZ[0]+4.9, HZ[1]-4.4); q = K.cut(q, K.box((x0-1, min(s*(YP-9.5), s*(YP+1)), cutz[0]), (x0+t+14, max(s*(YP-9.5), s*(YP+1)), cutz[1])))      # 모터 선 자리
        q = K.cut(q, K.box((x0-1, min(s*(YP-15.2), s*(YP-3)), cutz[0]), (x0+t+14, max(s*(YP-15.2), s*(YP-3)), cutz[1])))
        for x in HX:
            for z in HZ: q = K.cut(q, K.cyl((x, s*(YP+1), z), (x, s*(YP-7), z), 4.), K.cyl((x, s*YP, z), (x, s*(YP-12), z), 3.2), K.cyl((x, s*(YP+.01), z), (x, s*(YP-.6), z), 5.2, 4.))
    q = K.cut(q, K.cyl((x0-1, 0, ZT), (x0+t+1, 0, ZT), 13.), *[K.cyl((x0-1, a*r, ZT+b*r), (x0+t+1, a*r, ZT+b*r), 3.4) for a in (1, -1) for b in (1, -1)]); return K.one(q)
def B0():
    """얼린 B0 (3mf 56590854) 에서 나사 자리 원판이 45도 빗면 밖으로 나온 끝을 깎음 (2026-12-30: 바닥 위 1.4 mm 에서 허공에 5 mm 뻗어 시작했음). 깎기만 함. 머리 자리 둘레를 남기면 뜬 조각이 생겨서 그대로 깎음
    그래서 머리 바닥의 이음면 쪽 모서리가 1.6 에서 1.03 (r 2.6) 으로 얇아졌음. 다음 코를 만들 때는 45도로 깎더라도 나사 머리 (r 3.3) 밑 바닥 1.6 을 둘레 전부 남길 것"""
    q = load('B0_base')
    for x, y, z in screws(): q = q-(bevel(-.2)^both(box((x+.5, y-9, z-5.6), (N['seam_x']+1, y+4, z+5.6)))^cav(.6))
    return q
def B4():
    """얼린 B4 에서 아래 모서리 넷이 한 층에 튀어나오던 것을 45도로 깎음 (첫 층 2.7 mm 와 2.0 mm 가 허공이었음). 깎기만 함"""
    q = load('B4_base'); x0, t = N['motor_x'], N['plate_t']; zl = min(h['z'] for h in IF['keel']['holes'] if h['k'].startswith('코'))-4.7; r = 2**.5; n1 = (-1/r, .5, -.5); c = (YP-6-zl)/r      # s = (y - z)/r - c: 앞판 빗변 밖으로 나온 거리
    a = box((x0+.95, YP-6.5, zl-1), (x0+8, YP+1, zl+8)).trim_by_plane((0, 1/r, -1/r), c+.05).trim_by_plane(n1, (c-x0-.9)/r)
    b = box((x0+7.95, YP-6.5, zl-1), (x0+12, YP+1, zl+2)).trim_by_plane((0, 1/r, -1/r), c+.05).trim_by_plane(n1, (c-x0-7.9)/r).trim_by_plane((-1/r, 0, -1/r), -(zl+2+x0+7.9)/r); q = q-both(a+b)
    # 2026-12-31: 앞판과 옆볼 사이 구석이 프롭 자리를 118 N 으로 들 때 미달 (감사 1.41 / 0.88) 이라 안쪽 구석 살을 길게 키우고 (corner = 앞판 뒤의 y, 옆볼에서 끝나는 x), 속을 꽉 채움 (slice_all.py). 겉, 모터 나사, 바람길은 그대로
    g = N.get('corner')
    if g:
        HZ = sorted({h['z'] for h in IF['keel']['holes'] if h['k'].startswith('코')}); HX = sorted({h['x'] for h in IF['keel']['holes'] if h['k'].startswith('코')}); xb = x0+t; zh = HZ[1]+4.7
        f = prism([(xb-.5, YP-4), (xb-.5, g[0]), (xb+g[2], g[0]+.3), (g[1], YP-9.5), (g[1], YP-4)], 'z', zl+2, zh+4.99); f = f-Manifold.batch_hull([box((xb-9, YP-9., zh), (0, YP+9, zh+.01)), box((xb-9, YP-9+5, zh+5), (0, YP+9, zh+5.01))]); f = f-box((x0-1, -1, HZ[0]+4.9), (g[3], YP, HZ[1]-4.4))-box((x0-1, YP-4.51, 0), (9, 99, 99))
        q = q+both(f-union([cyl((x, 0, z), (x, YP, z), 3.2) for x in HX for z in HZ]))
    if N.get('win_r'):      # 모터 선 자리의 안쪽 두 모서리를 둥글게 (날카로운 모서리에서 한 칸 0.78). 옆에서 드라이버와 선이 지나는 길은 그대로
        R_ = N['win_r']; HZ = sorted({h['z'] for h in IF['keel']['holes'] if h['k'].startswith('코')}); yc = YP-15.2; t_ = np.linspace(0, np.pi/2, 13)
        q = q+both(union([prism([(yc-.5, zc-g*.5), (yc-.5, zc+g*R_)]+[(yc+R_-R_*np.cos(k), zc+g*(R_-R_*np.sin(k))) for k in t_]+[(yc+R_, zc-g*.5)], 'x', x0, x0+t) for zc, g in ((HZ[0]+4.9, 1), (HZ[1]-4.4, -1))]))
    return q
if __name__ == '__main__':
    import trimesh; b = mount(); assert K.valid(b); m = K.mesh(b); print('B4 g', round(K.vol(b)*RHO, 1), m.bounds.round(1).tolist(), m.is_watertight); q = Manifold(Mesh(m.vertices.astype(np.float32), m.faces.astype(np.uint32))); save('B4', q)
    c = cowl(); D = c.decompose(); print('B0 덩어리', [round(d.volume()) for d in D][:6]); c = max(D, key=lambda d: d.volume()); save('B0', c); print('B0 g', round(c.volume()*RHO, 1), c.bounding_box(), '나사', screws())
    t = tongue(c=c); save('tongueN', t); print('혀', round(t.volume()*RHO, 1), len(t.decompose())); print('겹침 mm3: 덮개-받침 %.2f 덮개-혀 %.2f 혀-받침 %.2f' % tuple((a^b_).volume() for a, b_ in ((c, q), (c, t), (t, q))))
    mot = cyl((-94, 0, ZT), (-51, 0, ZT), 43); print('모터-덮개', round((mot^c).volume(), 2), '겉면까지 받침 여유', round(float(-FL(np.array(m.vertices)).max()), 2))
