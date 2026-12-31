"""몸통 껍질 B1, B2, B3, 윗덮개 CF (앞) CR (뒤), 빠른 뚜껑 HB (배터리) HA (전원 플러그). python ../runjob.py 13 body.py [이름 ...] -> out/*.npz
층 = 겉에서 깊이. 모두 +x 를 위로 세워 뽑음 (B1 은 코 쪽이 바닥, B2 는 x 150 이 바닥)."""
import nose; from body_lib import *; C_ = CrossSection
P = json.load(open(HERE/'params.json', encoding='utf8')); B = P['body']; S1, S2, S3 = B['seam']; YE = 110-B['side_gap']; g, T0, FT_ = P['fit']['tongue'], B['wall'], B['flange_t']; FL0, FL1 = T0+g, T0+g+FT_
ZM = 66.; TOP = box((-300, -300, ZM), (700, 300, 300)); BOT = box((-300, -300, -100), (700, 300, ZM)); X = lambda a, b: box((a, -300, -100), (b, 300, 300)); YY = lambda a, b: box((-300, a, -100), (700, b, 300))
def plan(cs): return cs.extrude(300).translate((0, 0, ZM))      # 위에서 본 모양 -> 기둥 (윗면만)
def poly(p): p = np.array(p, float); s = np.sum(p[:,0]*np.roll(p[:,1], -1)-np.roll(p[:,0], -1)*p[:,1]); return C_([p if s > 0 else p[::-1]])
off = lambda c, d: c.offset(d, m3.JoinType.Round, 2., 64)
sym = lambda h: poly([(x, y) for x, y in h]+[(x, -y) for x, y in h[::-1] if y > 0])
AFT = poly([(S2, -200), (400, -200), (400, 200), (S2, 200)])
OPEN = off(off(sym(B['opening']), -B['corner_r']), B['corner_r'])      # 윗구멍. 모서리 둥글게
HBo = sym([(B['hb'][0], B['hb'][2]), (S2, B['hb'][2])]); HBp = sym([(B['hb'][0]-12, B['hb'][2]+4), (S2, B['hb'][2]+4)])      # 배터리 뚜껑: 구멍, 판
_a = B['ha']; HAo = off(off(poly([(S2-30, _a['y']-_a['hw']), (_a['x1'], _a['y']-_a['hw']), (_a['x1']+_a['hw'], _a['y']), (_a['x1'], _a['y']+_a['hw']), (S2-30, _a['y']+_a['hw'])]), -4), 4)^AFT; HAs = (_a['x1']+_a['hw']+5.5, _a['y']); HAp = (off(HAo, 2.5)+C_.circle(7.).translate(HAs))^AFT
class Screw:
    """세로 M3×8: 뚜껑 쪽 두꺼운 자리 (pad) 와 받는 쪽 컵 + 인서트 기둥"""
    def __init__(s, x, y):
        s.x, s.y = x, y; z = zskin(x, y); s.z = z; sl = np.hypot(zskin(x+2, y)-zskin(x-2, y), zskin(x, y+2)-zskin(x, y-2))/4; s.sl = sl; s.hd = 1.9+3.3*sl; s.p = s.hd+1.5; s.zt = z-s.p-g      # hd = 머리 자리 깊이, zt = 기둥 윗면
    def c(s, d, a, b): return cyl((s.x, s.y, a), (s.x, s.y, b), d)
    def tear(s, d, a, b): q = d/2/np.sqrt(2); return s.c(d, a, b)+prism([(s.x-q, s.y-q), (s.x-q, s.y+q), (s.x-2*q, s.y)], 'z', a, b)      # -x 쪽을 45도로 뾰족하게
    def under(s, x0, d0, k=1.): z = zskin(s.x+x0, s.y)-d0; return prism([(s.x+x0, z), (s.x+x0+60, z-60*k), (s.x+x0+60, z+60), (s.x+x0, z+60)], 'y', s.y-20, s.y+20)      # x0 에서 껍질 밑 d0 부터 45도로 깊어짐: 허공에서 시작하지 않게 자르는 자리
    def pad(s, solid): return s.tear(9.6, s.z-s.p, s.z+9)^solid^s.under(-6.8, T0)
    def pad_cut(s): return s.c(3.4, s.z-30, s.z+9)+s.c(6.6, s.z-s.hd, s.z+9)
    def cup(s, solid, no, d0):      # no = 살이 없는 자리 (구멍) 의 평면 모양, d0 = 그 둘레 살 두께. 구멍 가장자리부터 깊어짐. 구멍의 뾰족한 끝에 있는 나사 (x 334, 플러그 뚜껑) 는 양옆 살이 4 mm 먼저 시작하므로 그만큼 앞에서부터
        X_ = [x for x in np.arange(-12., 0, .1) if (no^C_.square((.05, .05)).translate((s.x+x, s.y))).area() < 1e-5]; x0 = X_[0]-(4. if s.x > 320 or 200 < s.x < 220 else 0.); return s.cup0(solid, x0, d0, 1. if x0 < -11 else 1.2)-plan(no)
    def cup0(s, solid, x0, d0, k): return (((s.tear(13.2, s.zt-1.6, s.z+9)+box((s.x-12, s.y-.8, s.zt-7), (s.x, s.y+.8, s.z+9)))^solid)+s.tear(9., s.zt-7., s.zt))^s.under(x0, d0, k)
    def cup_cut(s): q = s.tear(10.4, s.zt, s.z+9)+s.c(4., s.zt-7., s.zt+1); a = np.sign(s.y); return q+box((s.x-(8.6 if [135, a, round(s.x)] in B['cross_cf']['at'] else 4.6), a*80, s.zt), (s.x+4.6, s.y, s.z+9)) if any(k[1] == a and k[-1 if len(k) > 2 else 0] == round(s.x) for k in B['cross_cf']['at']) else q      # 가로 살대가 나사 자리까지 들어오는 길
def bodyscrews(): return [Screw(x, y) for x, y in B['cover_screws']]
def rim(q, op, o_in, lim=None):
    """껍질 q 에 구멍 op 와 뚜껑 자리: 뚜껑 가장자리 o_in 밑에 FL0~FL1 층 턱, 바깥은 껍질과 이어짐. 살을 다 더한 뒤 한 번에 파야 그물이 깨끗함"""
    a = (layer(T0-.1, FL1)^plan(off(o_in, 2.)))+(layer(T0-.1, T0+.9)^plan(off(o_in, 2.9))); return q+(a if lim is None else a^lim)-(plan(off(o_in, .3))-lev(FL0))-plan(op)
KEEP = []
def clear(q):      # C 부품 (여유 0.3), GPS, 배터리 끈, 전선 자리를 비움. 껍질 (T0) 은 남김
    if not KEEP:
        for n in ('C45',): m = load('ref_'+n); KEEP.append(union([m]+[m.translate(tuple(d*.3)) for d in np.r_[np.eye(3), -np.eye(3)]]))
        PK = {k['k']: k for k in LAY['packing']}; c, d = np.array(PK['gps']['c']), np.array(PK['gps']['d'])/2+.6; KEEP.append(box(c-d, c+d)); KEEP.append(box((155, -40, 93.5), (165, -8, 99.5)))
        for k in ('hbr1', 'hbr-1', 'hbq1', 'hbq-1'): c, d = np.array(PK[k]['c']), np.array(PK[k]['d'])/2+.3; KEEP.append(box(c-d, c+d))
        r = IF['root_rib']; o = CrossSection([np.array(r['outline'])[::-1]]); o = o if o.area() > 0 else CrossSection([np.array(r['outline'])]); KEEP.append(both(o.offset(.3).extrude(2.4).transform(np.array([[1, 0, 0, 0], [0, 0, -1, 106.2], [0, 1, 0, 0]], float))))
        W = {r['k']: 2*r['r'] for r in LAY['packing_info']['routes']}
        for w in IF['wires']:
            if w['k'] in ('ad', 'gp', 'sg-1', 'sg1', 'bo'): P_ = np.array(w['P'], float); D_ = W[w['k']]+.4; KEEP.append(union([cyl(a, b, D_, n=20) for a, b in zip(P_[:-1], P_[1:])]+[Manifold.sphere(D_/2, 20).translate(tuple(p)) for p in P_]))
    return q-(union(KEEP)^lev(T0))
def ribs(ys, x0, x1, h=3., half=None, t=1.): return ((layer(T0-.1, T0+h)^(half or BOT)^union([box((x0, y-t/2, -100), (x1, y+t/2, 300)) for y in ys]))-ramp(x0))
COV = off(OPEN, B['rim']-.2)      # 덮개 바깥선
for k in (1, -1): OPEN = OPEN-poly([(x, k*y) for x, y in B['lock_bump']])      # 날개 잠금 나사 드라이버 구멍 둘레의 윗턱을 넓힘
def boltholes(): y = IF['saddles']['y']; return both(union([cyl((float(x), y, 30), (float(x), y, 72), P['legs']['bolt']['d']) for x in P['legs']['bolt']['seat']]))      # 안장 볼트 (나일론 M4)
def shell_all():
    """B1+B2 공통: 껍질, 윗구멍, 턱, 옆 끝 테, 뿌리 리브 턱, 나사 컵"""
    q = rim(layer(0, T0), OPEN, COV); r0, r1 = B['rib_x']
    for z, d in deep(): q = (q+(layer(FL1-.1, FL1+d)^plan(off(COV, 2.)-OPEN)^z))-((plan(off(COV, .3))-lev(FL0+d))^z)
    ring = layer(T0-.1, T0+8)^(YY(YE-1.2, YE)+YY(-YE, -YE+1.2)); q = q+(ring^X(-60, r0-1))+((ring^X(r1+1, 400))-ramp(r1+1))
    q = q+((layer(T0-.1, T0+14)^both(box((r0, B['rib_y']-1.2, -100), (B['rib_end'], B['rib_y'], 300))))-ramp(r0)); in_ = lev(FL0)
    if 'rib_lead' in B: d, h, w_, d2 = B['rib_lead']; q = q+(((layer(T0-.1, T0+h)^TOP^both(box((r0-d, B['rib_y']-w_, 0), (r0+d2, B['rib_y'], 300))))-ramp(r0-d)))      # 옆 끝 테 (x 193 에서 끊김) 와 겹치게 이어 줌
    for x0, x1, y0, y1, t in B.get('shoulder', []): q = q+(((layer(T0-.1, t)^TOP^both(box((x0, y0, 0), (x1, y1, 300))))-ramp(x0))-plan(off(COV, .3)))      # 어깨 띠의 안쪽을 두껍게 (joint_fe.py 가 요구한 자리만)
    for x0, x1, y0, y1, ta, tb, k in B.get('lip', []): q = q+(union([layer(T0-.1, t)^TOP^both(box((x0-k*(tb-t), y0, 0), (x1+k*(tb-t), y1, 300))) for t in np.arange(ta+.1, tb+.01, .1)])-plan(off(COV, .3)))      # 어깨 띠를 나사 기둥과 리브 이음 살 사이에서 더 두껍게. 0.1 mm 씩 k 배 길이로 비스듬히 (턱 없이)
    if 'tip' in B: x0, x1, y1, t = B['tip']; q = q+(((layer(T0-.1, t)^TOP^box((x0, -y1, 0), (x1, y1, 300)))-ramp(x0))-(plan(off(COV, .3))-lev(FL0))-plan(OPEN))      # 구멍의 뾰족한 뒤 끝 (나사 x 334) 둘레
    for s in bodyscrews(): q = q+s.cup(in_, OPEN, FL1-.1)-s.cup_cut()
    for z, d in deep(): q = q-((plan(off(COV, .3))-lev(FL0+d))^z)      # 나사 컵 둘레도 두꺼운 덮개만큼 다시 낮춤
    return clear(q^YY(-YE, YE))-boltholes()
def barpocket():
    """앞 가로관이 배 껍질을 파고든 만큼 안으로 들인 홈. 옆은 45도 (받침 없이 인쇄). (바깥 모양, 빈 속)"""
    h = P['legs']['hoop']; x, z, r = h['bar_x'][0], h['bar_z'][0], h['bar'][0]/2+.3; f = lambda r: prism([(x-(np.sqrt(2)*r-r), z+r), (x+(np.sqrt(2)*r-r), z+r), (x+np.sqrt(2)*r, z), (x+np.sqrt(2)*r, z-30), (x-np.sqrt(2)*r, z-30), (x-np.sqrt(2)*r, z)], 'y', -108, 108); return f(r+T0), f(r)
def B1_0():      # 얼린 B1 (3mf 5d4b96f9) 의 코드. 고친 B1 은 얼린 모양 out/B1_base.npz 에서 시작
    q = shell_all()^X(-60, S2); q = q+(layer(T0-.1, 1.5)^X(-60, 0)^YY(-YE, YE)-plan(off(COV, .3))); q = q+ribs(B['rib_b1'], S1+1, S2-12)^YY(-YE, YE)
    q = q+(((((layer(T0-.1, FL0+B['tongue_t'])^X(S2-14, S2))-ramp(S2-14))+(layer(FL0, FL0+B['tongue_t'])^X(S2-.5, S2+B['tongue_L'])))^YY(-YE+1.6, YE-1.6))-plan(off(COV, 3.1)))      # 뒤 혀
    if B['vent']: v = C_.circle(1., 64).scale((B['vent'][2]/2, B['vent'][3]/2)); q = q-both(v.extrude(20).translate((B['vent'][0], B['vent'][1], 36)))
    a_, b_ = barpocket(); q = q+(a_^outer())-b_; front = nose.bevel(0.)
    for x0, x1, y0, y1, t in B.get('keel_pad', []): q = q+((layer(T0-.1, t)^BOT^both(box((x0, y0, -100), (x1, y1, 300))))-ramp(x0))      # 앞턱 둘레 배 껍질
    if 'keel_seat' in B: x0, x1, t = B['keel_seat']; k_ = np.array(IF['keel']['outline']); k_ = k_[k_[:, 0].argmax()+1:]; k_ = k_[np.argsort(k_[:, 0])]; x = np.r_[x0, k_[(k_[:, 0] > x0) & (k_[:, 0] < x1), 0], x1]; z = np.interp(x, *k_.T)-.2; y = IF['keel']['y']; q = q+((both(prism([*zip(x, z), (x1, 30), (x0, 30)], 'y', y-t/2, y+t/2))^lev(T0-.1))-ramp(x0))      # 옆판 앞쪽 밑변이 앉는 턱 (풀 틈 0.2). 이것이 없으면 몸통 앞이 블록 B8F 에만 매달림
    q = (q^X(S1+3, 400))+(q^X(S1-3, S1+3)^front)+nose.tongue()+nose.shelf(); return q-union([s.tear(10.4, s.zt, s.z+9) for s in bodyscrews() if s.x < 0])
def cove(x0, R, e=.1): u1 = R*.70711; return union([box((x0+u if u else x0-20, -200, 30), (x0+(u+e if u+e < u1-.02 else u1+.002), 200, 120))^lev(T0+R-np.sqrt(R*R-(u+e/2)**2)) for u in np.arange(0, u1-.02, e)]+[ramp(x0+R*.41421)^X(x0+u1, 400)])      # 턱의 앞 모서리를 깎는 틀: 오목한 둥글림 R 로 시작해 45도로 이어짐 (ramp 대신)
def fillet_y(x0, x1, y0, R, e=.2): return union([box((x0, y0-R+v, 30), (x1, y0-R+v+e+.01, 72))^layer(T0-.1, T0+R-np.sqrt(max(0., R*R-(v+e/2)**2))) for v in np.arange(0, R-1e-6, e)])      # 턱의 안쪽 (y0) 모서리에 붙이는 둥근 살
def legseats(q, xs):
    """안장 볼트 자리 고침 (2026-12-31): y 41 의 옛 구멍을 메우고, 알루미늄 발이 앉는 평평한 턱을 껍질 안쪽에 만들고, 발이 들어갈 자리를 비우고, y 31.5 에 새 구멍. 겉모양은 그대로"""
    import legparts as LG; a = lev(T0-.1); g = LG.FO['glue']; h = LG.FO['half']+1.
    for x in P['legs']['bolt']['old_x']:
        if S1 < x < S2 and xs[0] < S2 or x > S2 and xs[0] > S2: q = q+(both(cyl((x, 41, 30), (x, 41, 72), 7.))^layer(0, T0))
    for x in xs:
        f = LG.FEET[x]; y1 = f['yo']+LG.FO['gap']+LG.FO['t']+.6; y0 = max(f['y0']-.6, 28.3) if x > 300 else f['y0']-.6; n, t = LG.tilt(x)
        hf = LG.front(x)+1.; sm = LG.FO.get('round', {}).get(f'{x:g}'); q = q+both(((LG.fbox(x, -hf, h, y0, y1, -12, -g)^a)+(fillet_y(x-hf, x+h, y0, sm) if sm else Manifold()))-(cove(x-hf, sm) if sm else ramp(x-hf))); q = q+both(LG.blister(x)-LG.fbox(x, -hf-9, h+9, 0, 60, -g, 20)); q = q-both(LG.fbox(x, -hf, h, y0-1., y1+.05, -g, 14)) if LG.FO.get('blister', {}).get(f'{x:g}') else q-both(LG.fbox(x, -hf-1.5, h+1.5, y0-1., y1+1.5, -g, 14)^lev(T0+.02)); q = q-both(cyl(LG.bax(x, -30), LG.bax(x, 6), P['legs']['bolt']['d']))
    return q
def tail_screw(): x = S3+4.5; z = B['b3_screw_z']; y = np.linspace(8, 60, 2601); f = F(np.c_[np.full(2601, x), y, np.full(2601, z)]); return x, float(y[np.where(f <= 0)[0].max()]), z
def on_tail(x): t = next(t for t in IF['tubes'] if t['k'] == 'TAIL'); p, q = np.array(t['a'], float), np.array(t['b'], float); return p+(q-p)*(x-p[0])/(q[0]-p[0])      # 꼬리관 가운데 줄 위의 점
def sleeve(d=None): x0, x1, D, *_ = B['sleeve']; return cyl(on_tail(x0), on_tail(x1), d or D)      # 꼬리관에 붙이는 겉 덧관
def sleeve_room(): *_, D, x0, x1, R, L = B['sleeve']; d = tail_tube()[2]+3.; return cyl(on_tail(x0-L), on_tail(x0), d, R)+cyl(on_tail(x0-.01), on_tail(x1+.01), R)+cyl(on_tail(x1), on_tail(x1+L), R, d)
def tail_tube(): t = next(t for t in IF['tubes'] if t['k'] == 'TAIL'); return t['a'], t['b'], t['OD']
def B2_0():      # 얼린 B2 (3mf 1e30de1c) 의 코드. 고친 B2 는 얼린 모양 out/B2_base.npz 에서 시작
    q = shell_all()^X(S2, S3); x0 = S2+B['tongue_L']+1.5; pl = IF['keel']['y']; q = q+ribs([y for y in B['rib_b2'] if y], x0, S3-6)^YY(-YE, YE); q = q+ribs([0.], x0, S3-6, h=2.2); q = q+ribs((pl, -pl), x0, 334, h=B['seat_h'], t=2.)
    pb = both(box((235, 28.2, 60.2), (303, 34.8, 66))); pb = pb+box((235, -1.2, 57.6), (302, 1.2, 66)); q = q-(pb^lev(T0))      # 옆판 아랫변이 내려온 곳 (덧판까지). 껍질은 남김. x 271 앞은 B2 를 끼울 때 그 아랫변이 지나가는 길: 옆판 밑이 2 mm 까지 뜨니 에폭시로 채움. 가운데 살대는 꼬리관 받침 C45 자리
    w = 1.5; q = q+(((((layer(T0-.1, w+g+1.5)^X(S3-10, S3))-ramp(S3-10))+(layer(w+g, w+g+1.5)^X(S3-.5, S3+9)))^YY(-40, 40))-plan(off(COV, .3))); x, y, z = tail_screw(); d = y-3.7-g; in_ = lev(w+g)
    q = q-both(box((S3-1, d, z-5.5), (S3+20, 70, z+5.5))); b = (box((x-5, d-6.9, z-5), (x+4.5, d, z+5)))^in_; b = b+(prism([(x-5, y+3), (x-5, d-6.9), (x-5-(y+3-d+6.9), y+3)], 'z', z-5, z+5)^lev(T0-.1)^X(0, S3-.5)); a, e, D = tail_tube(); q = q+both(b)-both(cyl((x, d-9, z), (x, d+.1, z), 4.))-((cyl(a, e, D+3.)+sleeve_room())^lev(T0)); y_ = IF['faces']['110']; sx, sz = y_['spar'][0], y_['spar'][2]; px, pz = y_['pin'][0], y_['pin'][2]
    return clear(q-both(cyl((sx, 90, sz), (sx, 130, sz), 21.)+cyl((px, 90, P['pin']['cut_z']), (px, 130, P['pin']['cut_z']), P['pin']['side_d'])))
def B2():
    """얼린 B2 에서 허공에 시작하던 끝을 45도로 깎음 (2026-12-30): 옆판 앉는 살대 끝 x 303, 뒤 나사 기둥 앞 x 366. 깎기만 함. 나사 컵과 가운데 나사 앞 끝은 깎으면 겉껍질 받침이 없어져 더 나빠지므로 그대로 둠"""
    q = load('B2_base')
    for x0, a, b in ((303., (24, 58), (40, 66)), (366., (24, 58), (42, 95))): q = q-(ramp(x0-.1)^both(box((x0-.05, a[0], a[1]), (x0+8, b[0], b[1])))^lev(T0+.1))
    e = both(box((209, 25, 55.8), (234.5, 37, 64)))+both(box((303, 25, 61.7), (316.5, 39.5, 68))); return legseats(q-(e^lev(T0+.02)), (246., 328.))      # B2 를 앞으로 밀 때 앞 발과 뒤 발 밑을 지나는 살대는 낮춤
RD = B['ridge']
def ridge_f(p):
    """등줄기 겉모양: 꼬리관 둘레 원통 (반지름 r0 -> r1, 끝에서 평평해짐) 과 geom.py 겉모양을 blend 로 매끈하게 합침. 끝에서 관과의 틈이 바람 나가는 고리"""
    a, e, _ = tail_tube(); u = np.clip((p[:,0]-S3)/(RD['x1']-S3), 0, 1); A = F(p); r = np.hypot(p[:,1], p[:,2]-(a[2]+(e[2]-a[2])*(p[:,0]-a[0])/(e[0]-a[0])))-(RD['r0']+(RD['r1']-RD['r0'])*(1-(1-u)**2)); h = np.clip(.5+.5*(A-r)/RD['blend'], 0, 1); return A*(1-h)+r*h-RD['blend']*h*(1-h)
def ridge(t): return cached(f"ridge{t:.2f}_{RD['r0']:g}_{RD['r1']:g}_{RD['blend']:g}_{RD['x1']:g}", ridge_f, (S3-6, -64., 38.), (RD['x1']+3, 64., 108.), (1., .7, .5), -t)
def B3():
    x1, xw = RD['x1'], RD['thin_x']; O = ridge(0)^X(S3, x1); q = O-ridge(1.5); q = (q^X(S3, xw))+(O-ridge(RD['wall']))^X(S3, x1); x, y, z = tail_screw(); a, e, D = tail_tube(); a, e = np.array(a, float), np.array(e, float); d = (e-a)/np.linalg.norm(e-a)
    q = q+(both(cyl((x, y-3.7, z), (x, y+4, z), 10.4)+box((S3, y-3.7, z-5.2), (x, y+4, z+5.2)))^outer()^X(S3, 520)); q = q-both(cyl((x, y-5, z), (x, y+5, z), 3.4)+cyl((x, y-1.6, z), (x, y+8, z), 6.6))
    x0, xe, t = RD['fin']; at = lambda x: a+(e-a)*(x-a[0])/(e[0]-a[0]); r_ = D/2+.3; f = Manifold()      # 가운데 잡는 날개 4 (45도 자리). 벽에서 45도로 자라남
    for k in (45, 135, 225, 315): u = np.array([0, np.cos(np.radians(k)), np.sin(np.radians(k))]); w = np.cross(d, u); n = lambda x, r, s: at(x)+u*r+w*s*t/2; f = f+Manifold.hull_points(np.array([n(x, r, s) for s in (1, -1) for x, r in ((x0, 22.), (xe, 22.), (xe, r_), (x0+(22.-r_), r_))]))
    return (q+(f^ridge(RD['wall']/2)))-cyl(a, e, D+.6)
_kt = np.array(IF['keel']['outline']); _kt = _kt[:_kt[:, 0].argmax()+1]      # 옆판 윗변
def rest(a, b):
    """덮개 받침살: 옆판 (y +-31.5) 바로 위까지 내려온 앞뒤 살. 손으로 누르면 옆판에 얹힘 (평소 틈 gap)"""
    R_ = B['rest']; x = np.unique(np.r_[a, _kt[(_kt[:, 0] > a) & (_kt[:, 0] < b), 0], b]); z = np.interp(x, *_kt.T)+R_['gap']; q = prism([*zip(x, z), (b, 130), (a, 130)], 'y', R_['y']-R_['t']/2, R_['y']+R_['t']/2); return (both(q)^lev(T0-.1))-ramp(a)
def bands(k): return union([Manifold()]+[(((layer(T0-.1, t)^TOP^X(x0, x1))^plan(off(OPEN, -.6)-off(OPEN, -.6-w)))-ramp(x0)) for x0, x1, w, t in B.get('bands', {}).get(k, [])])      # 덮개가 몸통 턱에서 막 벗어난 자리의 띠를 안으로 두껍게 [x0, x1, 폭, 두께]
def deep(e=0.): return [(TOP^both(box((x0+e, y0, 0), (x1-e, y1, 300))), d) for x0, x1, y0, y1, d in B.get('deep', [])]      # 덮개를 턱 위까지 d 두껍게 하는 자리. 몸통 턱은 그만큼 내려감
def cov_base(): return union([layer(0, T0)^plan(COV)]+[layer(T0-.1, T0+d)^plan(COV)^z for z, d in deep(.3)])
HX = B['hb'][0]-12.      # 배터리 뚜껑 앞 끝: 나사 자리가 이보다 앞으로 나오면 뚜껑이 바닥에서 뜬다
def hb_screw(): return Screw(B['hb'][0]-6, 0.)
def ha_screw(): return Screw(*HAs)
HT = B.get('ha_tongue', 0.)      # 플러그 뚜껑 앞 혀를 이만큼 더 깊이 넣고 그 위의 앞 덮개를 그만큼 두껍게
def lap(y0, y1, t=1.2): return ((((layer(T0-.1, FL0+t)^X(S2-10, S2))-ramp(S2-10))+(layer(FL0, FL0+t)^X(S2-1, S2+8)))^YY(y0, y1))^TOP      # 뒤로 나온 혀 (뒤 덮개 밑으로)
def cross():      # 가로 살대: 45도로 누운 살 (서서 인쇄, 받침 없음). 나사 자리에 있는 것은 그 자리까지 이어짐
    k = B['cross_cf']; o = []; R_ = {(round(s.x), np.sign(s.y)): s for s in bodyscrews()}
    for x, a, *n in k['at']:
        s = R_.get(((n or [x])[0], a)); m = (ramp(x-1+1.41*k['t'])-ramp(x-1))^((layer(T0-.1, T0+k['h_rear'])-(lev(T0+k['h_tip'])^box((x-9, -k['y_tip'], 0), (x+20, k['y_tip'], 300)))) if x > 120 else layer(T0-.1, T0+k['h']))^box((x-4, a*30, 0), (x+14, a*(94 if s else 87.3), 300)); o.append(m-(box((x-20, a*87.3, 0), (x+20, a*99, 300))-box((s.x-(8.2 if n else 4.2), a*80, s.z-s.p), (s.x+4.2, a*99, 300))) if s else m)
        if s: o.append(layer(T0-.1, 9.)^box((s.x-(8.2 if n else 4.2), a*78, s.z-s.p), (s.x+4.2, a*94, 300))^s.under(-6.8, T0))      # 나사 자리와 살대를 잇는 두꺼운 살
    if not k['edge']: return union(o)^TOP
    y, x0, h = k['edge']; return (union(o)^TOP)+ribs((-y, y), x0, S2-1, h=h, half=TOP, t=1.2)      # 배터리 구멍 옆 가장자리 살대
def CF0():      # 얼린 CF (3mf 507c9c06) 의 코드. 고친 CF 는 얼린 모양 out/CF_base.npz 에서 시작
    q = cov_base()^X(-60, S2-.1); q = q+(ribs(B['rib_cf'], B['opening'][0][0]-4, S2-1, half=TOP)^plan(off(OPEN, -.6))); q = q+cross()+rest(*B['rest']['cf'])+bands('CF')+union([Manifold()]+[(layer(T0-.1, t)^TOP^both(box((a, y0, 0), (b, y1, 300)))^plan(off(OPEN, -.6)))-ramp(a) for a, b, y0, y1, t in B.get('cf_pad', [])]); q = rim(q, HBo, HBp, X(-60, S2-.1)^plan(off(OPEN, -.4))); s = hb_screw(); q = q+(s.cup(lev(FL0), HBo+(C_.square((900, 900), True)-off(OPEN, -.4)), T0))-(s.cup_cut()^X(HX-.3, 400)); q = q-(lev(T0+.05)^union([t.tear(13.8, t.zt-9, t.z+9) for t in bodyscrews() if t.x < 0]))
    q = q+lap(B['hb'][2]+7, 86.5); y0, y1 = HAp.bounds()[1], HAp.bounds()[3]; q = q+((layer(T0-.1, FL0-.3+HT)^TOP^box((S2-21, y0-1, 0), (S2-.1, y1+1, 300))^plan(off(OPEN, -.6)))-ramp(S2-21)-plan(off(HBp, .3))); q = q-(lev(FL0-.3+HT)^box((S2-9, y0-1, 0), (S2+1, y1+1, 300)))-(bev(S2-.2)^box((S2-4, y0-.3, 0), (S2+1, y1+.3, 300)))      # 왼쪽은 전원 플러그 뚜껑 혀 자리
    for s in bodyscrews():
        if s.x < S2: q = q+s.pad(outer())-s.pad_cut()
    return q
def CF():
    """얼린 CF 에서 나사 자리 블록의 앞쪽 모서리를 45도로 깎음 (2026-12-30: 첫 층이 허공에서 시작하고 끝이 안 물려 있었음). 깎기만 하므로 B1 과 새로 닿지 않음. 나사 머리 받침 (pad) 과 가로 살대는 그대로"""
    q = load('CF_base')
    for s in bodyscrews():
        a = np.sign(s.y); m = [k for k in B['cross_cf']['at'] if k[1] == a and round(k[-1] if len(k) > 2 else k[0]) == round(s.x)]
        if m: x0 = s.x-(8.2 if len(m[0]) > 2 else 4.2); q = q-((ramp(x0)^box((x0-.1, a*77, 60), (s.x+4.3, a*96, 130))^lev(T0+.1))-s.pad(outer()))
    # 뚜껑 자리 띠와 겉껍질을 제대로 이음 (2026-12-31): 왼쪽은 혀 자리를 비우며 0.15 mm 만 남았고, 오른쪽은 0.1 mm 실틈이 있었음. 띠의 두 층 (덮개 밑) 만 채우므로 겉과 뚜껑 자리는 그대로
    x0, y0, yl, yr = B['cf_fill']; r = X(x0, S2-.1)^TOP; w = box((x0, -yl, 0), (S2-.1, -y0, 300))+box((x0, y0, 0), (S2-.1, yr, 300)); q = q+((layer(FL0, FL1)^r^w)+(layer(T0-.1, FL0+.1)^X(x0, S2-1.6)^TOP^w))-(plan(off(HBp, .3))-lev(FL0))
    return q-(ramp(1.8)^both(box((1.2, 45, 60), (8, 53, 130)))^lev(T0+.1))      # 배터리 구멍 빗변에서 한 층에 시작하던 앞뒤 살대 끝
def B1():
    """얼린 B1 에서 나사 자리 홈의 뒷벽을 홈 바닥부터 45도로 깎음 (2026-12-30: 벽의 첫 층이 허공에서 시작했음). 깎기만 함, 겉은 그대로"""
    q = load('B1_base')
    for s in bodyscrews():
        if 0 < s.x < S2: a = np.sign(s.y); x0, z0 = s.x+(4.6 if abs(s.y) > 90 else 4.2), s.zt+.2; q = q-prism([(x0, z0), (x0+14, z0+14), (x0, z0+14)], 'y', *sorted((a*(abs(s.y)-16), a*(abs(s.y)+2))))
    x0, y0, y1, z0, y2 = B['seam_fill']      # B2 와 맞닿는 끝 (x 150), 플러그 뚜껑 턱의 모서리: 목이 0.3 mm 였음 (2026-12-31 감사). 껍질 밑을 45도로 채움. y2 부터 구멍 쪽은 시작 면도 45도 (허공에서 시작하지 않게)
    q = q+clear(prism([(x0, z0), (S2, z0+S2-x0), (S2, 96.), (x0, z0+3.55)], 'y', y0, y1)-plan(OPEN)-prism([(x0-1, y2-1), (x0-1, y1+9), (x0+y1+9-y2, y1+9)], 'z', 60, 120))
    return legseats(q, (34., 106.))
def CR0():      # 2026-12-28 에 얼린 CR (3mf 6ddc0d9e) 의 코드. 지금 다시 만들면 그 뒤 옮긴 전선 자리 때문에 다른 곳도 바뀌므로, 고친 CR 은 얼린 모양 out/CR_base.npz 에서 시작
    q = cov_base()^X(S2+.1, 400); q = q+((ribs([y for y in B['rib_cr'] if abs(y) < 33], S2+1, 316, half=TOP)+ribs([y for y in B['rib_cr'] if abs(y) > 33], S2+10, 316, half=TOP))^plan(off(OPEN, -.6)))+rest(*B['rest']['cr'])+bands('CR')+union([Manifold()]+[(layer(T0-.1, t)^TOP^box((a, y0, 0), (b, y1, 300)))-(ramp(a) if a > S2+2 else Manifold()) for a, b, y0, y1, t in B.get('cr_pad', [])]); q = rim(q, HAo, HAp, X(S2+.1, 400)^plan(off(OPEN, -.4))); s = ha_screw(); q = q+s.cup(lev(FL0), HAo+(C_.square((900, 900), True)-off(OPEN, -.4)), T0)-s.cup_cut();
    for s in bodyscrews():
        if s.x > S2: q = q+(s.pad(outer())^plan(COV))-s.pad_cut()
    q = q-prism([(170, -88.1), (180.4, -88.1), (268.5+_a['y'], _a['y']), (170, _a['y'])], 'z', 60, 120)      # 플러그 구멍 턱의 끝이 허공에서 시작하지 않게: 판에 이어진 곳에서 45도로 넓어짐
    for z, d in ha_deep(): q = (q+(layer(FL1-.1, FL1+d)^plan(off(HAp, 2.)-HAo)^z))-((plan(off(HAp, .3))-lev(FL0+d))^z)      # 플러그 뚜껑 모서리를 두껍게 하는 만큼 턱을 낮춤
    return clear(q)
def CR():
    """얼린 CR + 옆판 위 받침살 (y +-31.5) 고침 (2026-12-30, 감사: (166, 32) 를 1 kg 으로 누르면 0.76). x 169 의 꺾인 모서리를 둥글게, x 152~174 의 살을 넓게, 옆판 윗변과 0.3 mm 틈. 겉은 그대로"""
    import keel; L = B['cr_rib']; q = load('CR_base'); y, w, t = B['rest']['y'], L['w']/2, B['rest']['t']/2; a, b = L['x']; xs = np.arange(a-2., b+4., .5); lo = np.array([(q^box((x, y-.3, 85), (x+.05, y+.3, 110))).bounding_box()[2] for x in xs]); f = lambda x: np.interp(x, xs, lo)
    c, R = L['corner'], L['R']; z = f(c-.3); u, v = np.arctan((f(c-.45)-f(c-6.45))/6), np.arctan(f(c+4.55)-f(c+3.55)); l = R*np.tan((u-v)/2); p1 = np.array([c-l*np.cos(u), z-l*np.sin(u)]); p2 = np.array([c+l*np.cos(v), z+l*np.sin(v)]); m = p1+R*np.array([np.sin(u), -np.cos(u)]); k = np.linspace(np.arctan2(*(p1-m)[::-1]), np.arctan2(*(p2-m)[::-1]), 24); arc = np.c_[m[0]+R*np.cos(k), m[1]+R*np.sin(k)]
    i, j = xs < arc[0, 0], xs > arc[-1, 0]; X_ = np.unique(np.r_[np.arange(a, b, .25), b, arc[:, 0]]); Z = np.interp(X_, np.r_[xs[i], arc[:, 0], xs[j]], np.r_[lo[i], arc[:, 1], lo[j]]); e = a+(w-t)*1.2; r = poly([(a, y-t), (e, y-w), (L['full'], y-w), (b, y-t), (b, y+t), (L['full'], y+w), (e, y+w), (a, y+t)]).extrude(300)^prism([*zip(X_, Z), (b, 108), (a, 108)], 'y', y-10, y+10)
    g0, g1, g_ = L['gap']; h = both((keel.BASE.offset(g_, m3.JoinType.Round)^keel.rect((g0, g1), (80., 101.))).extrude(7.6).transform(np.array([[1, 0, 0, 0], [0, 0, -1, y+4.1], [0, 1, 0, 0]], float))); q = q+(both(r)^lev(T0-.1))-(h^lev(T0+.3))
    # 덮개 가장자리에 걸려 잘린 나사 자리 고리를 다 채움 (2026-12-31, 감사와 neck_fe.py: (272, ±67) 와 (334, 0) 은 구멍 밖 살이 0.3~1.2 mm). B2 컵 (Ø10.4) 안의 빈 자리라 서로 안 닿음. 겉에서 cr_ring 만큼 낮춰 겉은 그대로
    for s in bodyscrews():
        if s.x > S2: q = q+((s.tear(9.6, s.z-s.p, s.z+9)^s.under(-6.8, T0)^lev(B['cr_ring'])^both(box((s.x-9, abs(s.y)-9 if s.y else -9, 0), (s.x+9, abs(s.y)+9, 300)))^X(s.x-9, s.x+9))-s.pad_cut())
    return q
def ha_deep(): return [(TOP^box((x0, y0, 0), (x1, y1, 300)), d) for x0, x1, y0, y1, d in B.get('ha_deep', [])]
def stiff(k, op, x0, y0, y1):
    """뚜껑 안쪽 보강 (구멍 op 안쪽에만). ribs = [y, x 시작, x 끝, 높이, 폭] 앞뒤 살대, bar = [x 시작, x 끝, 두께] 앞이나 뒤 끝을 가로지르는 두꺼운 띠"""
    L = B.get('lids', {}).get(k, {}); o = Manifold(); lim = plan(off(op, -.5))
    for y, a, b, h, t in L.get('ribs', []): o = o+((layer(T0-.1, T0+h)^TOP^box((a, y-t/2, 0), (b, y+t/2, 300)))-ramp(a))
    for a, b, t in L.get('bar', []): o = o+((layer(T0-.1, t)^TOP^box((a, y0, 0), (b, y1, 300)))-ramp(a))
    if 'diag' in L:      # 플러그 뚜껑의 왼쪽 비스듬한 변: 덮개 턱이 없는 쪽이라 (y -88 밖은 B2 턱) 변을 따라 나사 자리까지 두껍게. diag = [두께, 폭]
        t, w = L['diag']; c = _a['y']; free = lambda e: C_([[(150, -200), (268.5+c-e+(-200-c), -200), (268.5+c-e, c), (150, c)]]); q = (off(HAp, -.5)^free(.8))-off(HAp, -.5-w); q = q^C_([[(172, -87.4), (260, -87.4), (260, c), (172, c)]]); return (o^lim)+((layer(T0-.1, t)^TOP^plan(q))-ramp(174))
    return o^lim
def HB():
    q = layer(0, T0)^plan(HBp)^X(-60, S2-.1); q = q+(ribs((-12, 12), B['hb'][0]+2, S2-1, h=5., half=TOP)); q = q+lap(-B['hb'][2]+1, B['hb'][2]-1, B.get('hb_lap', 1.2))+stiff('HB', HBo, S2, -40, 40); s = hb_screw(); return q+(s.pad(outer())^X(HX, 400))-s.pad_cut()
def HA():      # 앞 가장자리는 혀 윗면에서부터 45도로 자라 나옴 (혀를 낮춘 뒤 틈이 0.8 이 되어 허공에서 시작했음)
    y0, y1 = _a['y']-_a['hw']+.5, _a['y']+_a['hw']-.5; yp0, yp1 = HAp.bounds()[1], HAp.bounds()[3]; q = (layer(0, T0)^plan(HAp)^X(S2, 400))+(layer(0, T0)^bev(S2)^box((S2-3, yp0, ZM), (S2+.1, yp1, 300)))+(layer(T0-.1, FL0+HT+.1)^bev(S2)^box((S2-3, y0, ZM), (S2+.6, y1, 300))); q = q+(layer(FL0+HT, FL0+HT+1.2)^box((S2-8, y0, ZM), (S2+6, y1, 300)))+(layer(T0-.1, FL0+HT+.1)^box((S2+.5, y0, ZM), (S2+6, y1, 300))); s = ha_screw(); q = q+stiff('HA', HAo, S2, -200, 0)+union([layer(T0-.1, T0+d)^plan(HAp)^z for z, d in ha_deep()]); return q+s.pad(outer())-s.pad_cut()
def solid(n, m): save(n, max(m.decompose(), key=lambda d: d.volume()))      # 저장·읽기를 되풀이하면 그물이 조금씩 뭉개지므로 한 번만
if __name__ == '__main__':
    import time
    for n in sys.argv[1:] or ['B1', 'B2', 'B3', 'CF', 'CR', 'HB', 'HA']:
        t = time.time(); m = globals()[n](); D = sorted(m.decompose(), key=lambda d: -d.volume()); print(n, 'g', round(m.volume()*RHO, 1), '덩어리', len(D), [(round(d.volume(), 1), np.round(d.bounding_box()).astype(int).tolist()) for d in D[1:6]], np.round(D[0].bounding_box(), 1).tolist(), round(time.time()-t), 's', flush=True); solid(n, D[0])
