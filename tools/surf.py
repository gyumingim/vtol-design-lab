"""12-25 조종면 (러더베이터 · 에일러론): 서보 주머니, 뚜껑, 혼, 경첩 홈. 독립 검사에서 '그린 대로 조립 안 됨' 이 나와 새로 그림.
자리 좌표 (u, v, w): u = 뒤로, v = 밑면 바깥으로, w = 판 길이 (= 출력 위쪽). 꼬리 = vtail 의 판 자리 그대로, 날개 = (x, -z, y).
서보 축은 w 방향: 팔이 밑면 밖으로 나와 막대 (Ø1.5 강선) 를 앞뒤로 민다. 서보는 밑면에서 넣고 빼며, 뚜껑 (M2 나사) 이 누르고 귀가 홈에 끼여 w 로 안 움직임.
치수를 바꾸면 주머니·뚜껑·혼 자리·검사가 모두 따라감. 검사 = tools/check_surf.py"""
import math, numpy as np, manifold3d as m3
import make_v3 as M
# ==== 서보 치수 (실물을 재서 여기만 고칠 것) ================================================================
#   L 길이 / T 두께 / H 몸통 높이 (축 쪽 윗면 ~ 밑면) / sh 축 쪽 끝에서 축까지 / ear = (귀까지 전체 길이, 윗면에서 귀 윗면, 귀 두께)
#   bump = 밑의 전선 나오는 턱 (축 쪽 끝에서 시작, 끝, 높이) / boss = 윗면 기어 턱 (지름, 높이) / shaft = (지름, 윗면에서 높이)
#   arm = 팔: (윗면에서 팔 밑면, 팔 두께, 뿌리 반지름, 끝 반지름, 축 나사 머리까지 전체 높이), r = 축에서 막대 구멍
SERVO_TAIL = dict(name='KST X08 V6.0', L=23.5, T=8.0, H=16.8, sh=6.14, ear=(29.5, 5.25, 1.0), bump=(15.5, 22.4, 4.3), boss=(7.6, .2), shaft=(4.0, 3.2), arm=(1.2, 2.0, 3.6, 2.2, 6.0), r=8.5, crush=(.3, .2))      # 몸통 = 제조사 도면 (2021-08), 턱 u 자리는 도면 비율로 잼. 팔은 가정 (구멍 8.5 는 KST X08 용 팔 판매 글) [재기]
SERVO_AIL = dict(name='SG90 · MG90S 겸용 (23x12.4x23)', L=23.0, T=12.4, H=23.0, sh=6.0, ear=(32.5, 4.4, 2.6), earw=(15.6, 21.4), bump=(0.0, 6.0, 0.0), side=(7.4, 5.0, 1.0, 6.0), boss=(11.8, 4.2), shaft=(5.0, 7.0), arm=(5.0, 2.0, 3.8, 2.4, 9.0), r=12.0, crush=(.65, .4))
#   치수마다 큰 쪽: SG90 TowerPro 도면 (Rapid 37-1330: 22.2~23 x 11.8~12.2, 귀 32.2, 밑면 ~ 귀 16, 전선은 축 쪽 옆면에서 약 7 mm) 과 MG90S 판매처 표 (Hobby Components: 22.8 x 12.4, 귀 32.1~32.5, 귀 높이 18.5). 축·팔은 가정 [사면 재기]
#   earw = 밑면에서 귀 홈 시작·끝 (두 서보의 귀 높이가 달라 넓게: 높이는 밑면 받침과 윗턱이 잡음) / side = 옆면 전선 목 (길이, 폭, 밑면에서 시작, 끝) / crush = 눌려 뭉개지는 갈비 (앞뒤 끝면, 뚜껑 안쪽) 높이
TOL = dict(u=.2, v=.1, ear=.2, w=.3)      # 한쪽 틈
ROD_D, HOLE = 1.5, 1.6        # 막대 (강선), 혼·팔 구멍 (1.6 드릴로 다듬음)
# ==== 자리 =====================================================================================================
#   u0 = 서보 축 쪽 끝 / dir = 축 쪽 끝에서 반대쪽 끝으로 +1 뒤, -1 앞 / v0 = 서보 가운데 v / wb = 몸통 밑면 w / wc = 전선 칸 시작 w / hz = 팔 칸 높이 / t = 뚜껑 두께 (1.0 = 벽 2줄) / cov = 뚜껑 둘레 (u0, u1, w0, w1) / rh = 힌지에서 조종면 혼 구멍 / scr = M2 자리 (u, w)
TAIL = dict(S=SERVO_TAIL, u0=64.3, dir=1, v0=0.0, wb=72.0, wc=56.0, hz=8.0, t=1.0, cov=(59.0, 94.0, 49.6, 112.5), rh=11.0, throw=30.0,
            scr=((62.8, 52.6), (82.0, 52.6), (64.0, 109.0), (86.0, 109.0), (90.7, 76.5)))      # u = 앞전에서
AILS = dict(S=SERVO_AIL, u0=263.0, dir=-1, v0=None, wb=584.0, wc=566.0, hz=11.0, t=1.0, cov=(225.3, 277.7, 563.3, 638.5), rh=16.0, throw=20.0,
            scr=((228.5, 573.0), (274.5, 582.0), (238.0, 634.5), (265.0, 634.5), (228.5, 603.0)), low=(231.0, 271.2, 250.0, 253.0))      # v0 는 밑면에서 계산. low = 서보 밑 선·플러그 칸 (앞, 뒤, 받침 벽 앞, 뒤)
PILOT, CLR = 1.7, 2.3      # M2 자작 나사 구멍 / 통과 구멍 (피토 덮개와 같음)
# ==== 에일러론 경첩: 납작한 CA 경첩 (사는 것, parts.json 에 이미 있음) ==========================================
HINGE = dict(W=20.0, L=25.0, t=.5, gapW=1.0, gapL=.8, gapT=.2, y=(592.0, 690.0, 832.0, 940.0))      # 폭 (y) / 길이 (x, 양쪽 합) / 두께 (가정, 산 것을 재기) / 홈 틈
box, cyl = M.box, M.cyl
def wcyl(u, v, w0, w1, d): return cyl((u, v, w0), (u, v, w1), d)
def vcyl(u, w, v0, v1, d): return cyl((u, v0, w), (u, v1, w), d)
def ext(pts, w0, w1): return m3.Manifold.hull_points([(float(u), float(v), float(w)) for u, v in pts for w in (w0, w1)])
W2L = np.array([[1, 0, 0, 0], [0, 0, -1, 0], [0, 1, 0, 0]], float)      # 날개 (x, y, z) -> (u, v, w)
L2W = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, -1, 0, 0]], float)
def span(B): a = B['u0']; return tuple(sorted((a, a+B['dir']*B['S']['L'])))      # 몸통 u 범위
def ushaft(B): return B['u0']+B['dir']*B['S']['sh']
def earu(B): a, b = span(B); e = (B['S']['ear'][0]-B['S']['L'])/2; return a-e, b+e
def wtop(B): return B['wb']+B['S']['H']
def wrod(B): S = B['S']; return wtop(B)+S['arm'][0]+S['arm'][1]+ROD_D/2+.4      # 막대 가운데 w: 팔 바깥 면 옆
def servo_solid(B):
    """진짜 서보 모양: 몸통 + 귀 + 전선 턱 + 기어 턱 + 축."""
    S = B['S']; a, b = span(B); e0, e1 = earu(B); v0 = B['v0']; h = S['T']/2; wb, wt = B['wb'], wtop(B); us = ushaft(B); p = lambda q: B['u0']+B['dir']*q
    o = [box(a, b, v0-h, v0+h, wb, wt), box(e0, e1, v0-h, v0+h, wt-S['ear'][1]-S['ear'][2], wt-S['ear'][1]), wcyl(us, v0, wt-1, wt+S['boss'][1], S['boss'][0]), wcyl(us, v0, wt-1, wt+S['shaft'][1], S['shaft'][0])]
    if S.get('side'): l, wd, z0, z1 = S['side']; o.append(m3.Manifold.hull(M.add(box(*sorted((p(.5), p(-.6))), v0-wd/2, v0+wd/2, wb+z0, wb+z1), box(*sorted((p(-l+.5), p(-l))), v0-1.9, v0+1.9, wb+2., wb+5.))))      # 옆면 전선 목 (끝으로 가늘어짐)
    if S['bump'][2]: q = sorted((p(S['bump'][0]), p(S['bump'][1]))); o.append(box(*q, v0-h+.5, v0+h-.5, wb-S['bump'][2], wb+1))
    return M.add(*o)
def arm_solid(B, deg=0.):
    S = B['S']; w0, t, r0, r1, top = S['arm']; us, v0, wt = ushaft(B), B['v0'], wtop(B)
    q = M.add(M.hull(wcyl(0, 0, wt+w0, wt+w0+t, 2*r0), wcyl(0, S['r'], wt+w0, wt+w0+t, 2*r1)), wcyl(0, 0, wt+w0, wt+top, 2*r0))-wcyl(0, S['r'], wt, wt+20, HOLE)
    return q.rotate([0, 0, deg]).translate([us, v0, 0])      # + = 팔 끝이 앞 (-u) 으로
def vsurf(O, u, w): return (O ^ box(u-.05, u+.05, -300, 300, w-.05, w+.05)).bounding_box()[4]      # 밑면 v
KEEP = (4.0, 2.2)      # 막대 멈춤: 실리콘 튜브 조각 (바깥지름, 길이), 팔 안쪽 다리에 끼움
def wslot(B): return min(wtop(B)+.2, wtop(B)+B['S']['arm'][0]-KEEP[1]-1.0)      # 밑면 창 시작 w (막대 다리·멈춤 튜브가 쓸고 가는 자리)
def slot_u(B):      # 팔이 +-50도 쓸고 가는 u 범위
    S = B['S']; us = ushaft(B); f = math.sin(math.radians(50)); return max(us-S['r']*f-S['arm'][3]-1, B.get('zmin', -1e9)), max(us+S['r']*f+S['arm'][3]+1, us+S['arm'][2]+1)
def ribs(B):      # 뭉개지는 갈비 (몸통 쪽, 뚜껑 쪽). 세모, 서보가 들어갈 때 끝이 눌려 놀음을 없앰
    S = B['S']; pu, pv = S['crush']; a, b = span(B); v0 = B['v0']; h = S['T']/2; wt = wtop(B); eb, et = eslot(B); L = []
    for f, d in ((a-TOL['u'], 1), (b+TOL['u'], -1)):
        for w0, w1 in ((B['wb']+.5, eb-.4), (et+.3, wt)):
            if w1-w0 > .5: L.append(ext([(f-d*.3, v0-h+.9), (f-d*.3, v0-h+2.7), (f+d*pu, v0-h+1.8)], w0, w1))
    m = (a+b)/2; f = v0+h+.02; C = [m3.Manifold.hull_points([(u, v, w) for u in (m-7, m+7) for v, w in ((f+.3, w_-.9), (f+.3, w_+.9), (f-pv, w_))]) for w_ in (B['wb']+4, wt-4)]
    return M.add(*L), M.add(*C)
def eslot(B):      # 귀 홈 (아래, 위) w
    S = B['S']; t = wtop(B); return (B['wb']+S['earw'][0], B['wb']+S['earw'][1]) if 'earw' in S else (t-S['ear'][1]-S['ear'][2]-TOL['w'], t-S['ear'][1]+TOL['w'])
def low(B, vi, out):      # 옆면 전선 서보: 밑의 선·플러그 칸 (받침 벽이 서보 밑면을 받침) + 양 끝 전선 목 자리 (천장 45도)
    p, q, m0, m1 = B['low']; a, b = span(B); u_ = TOL['u']; w0, wb = B['wc'], B['wb']; hi = wb+B['S']['side'][3]+.6; v1 = B['v0']-3.2
    pr = lambda P, v: m3.Manifold.hull_points([(u, y, w) for u, w in P for y in (v, out)])
    e = [pr([(p, wb-10), (a+.5, wb-10), (a+.5, hi+a-p-u_), (a-u_, hi+a-p-u_), (p, hi)], v1), pr([(q, wb-10), (b-.5, wb-10), (b-.5, hi+q-b-u_), (b+u_, hi+q-b-u_), (q, hi)], v1)]
    f = [pr([(p, w0), (m0, w0), (m0, wb+.1), (a-u_, wb+.1), (p, wb-(a-u_-p))], vi), pr([(m1, w0), (q, w0), (q, wb-(q-b-u_)), (b+u_, wb+.1), (m1, wb+.1)], vi), box(m0-1, m1+1, B['v0']+.5, out, w0, wb+.1)]      # 받침 벽은 안쪽 반만, 바깥 반으로 선이 지나감
    return M.add(*e, *f)
def bay(B, O, lead=None):
    """(깎을 것, 뚜껑). O = 겉모양 덩어리 (자리 좌표). 위 (w +) 천장은 45도라 서포트 없음."""
    S = B['S']; a, b = span(B); e0, e1 = earu(B); u_, v_, e_, w_ = TOL['u'], TOL['v'], TOL['ear'], TOL['w']; h = S['T']/2+v_; v0 = B['v0']; wt = wtop(B); vi = v0-h; out = 400.; c0, c1, d0, d1 = B['cov']
    z0, z1 = slot_u(B); we = wt+B['hz']; vs = vsurf(O, (a+b)/2, wt)+4
    roof = lambda p, q, w0: m3.Manifold.hull_points([(u, v, w) for u in (p, q) for v, w in ((vi, w0-.5), (vi, w0), (vs, w0+vs-vi), (vs, w0-.5))])
    eb, et = eslot(B); sd = 'side' in S
    room = M.add(box(a-u_, b+u_, vi, out, B['wb'] if sd else B['wc'], wt+w_), *([low(B, vi, out)] if sd else []), box(e0-e_, e1+e_, vi, out, eb, et), roof(z0, z1, we), box(z0, z1, vi, out, wt, we), roof(a-u_, b+u_, wt+w_), box(z0, z1, v0+S['T']/2, out, wslot(B), wt+1))      # 귀 홈 천장은 1~5 mm 다리 (앞뒤로 짧음)
    R0, R1 = ribs(B); room -= R0
    slab = ((O ^ box(c0, c1, -out, out, d0, d1))-O.translate([0, -B['t'], 0])) ^ box(c0, c1, v0, out, d0, d1); g = .2
    rec = ((O ^ box(c0-g, c1+g, -out, out, d0-g, d1+g))-O.translate([0, -B['t']-.1, 0])) ^ box(c0-g, c1+g, v0, out, d0-g, d1+g); rec += rec.translate([0, 1., 0])      # 겉면 위로도 1 mm (겉면과 겹쳐 얇은 막이 남지 않게)
    pad = O ^ box(a, b, v0+S['T']/2+.02, out, B['wb']+1, wt-.2)      # 서보를 받치는 살 (뚜껑 안쪽)
    cover = M.add(slab, pad)-M.add(servo_grow(B), box(z0, z1, v0, out, wslot(B), we+.3), *[vcyl(u, w, v0, out, CLR) for u, w in B['scr']])
    cover = max((cover+R1).decompose(), key=lambda q: q.volume())
    holes = [vcyl(u, w, vsurf(O, u, w)-B['t']-6.2, out, PILOT) for u, w in B['scr']]
    return M.add(room, rec, *holes, *([lead] if lead is not None else [])), cover
def servo_grow(B):      # 뚜껑이 비켜야 할 자리 (몸통은 0.02 만: 뚜껑이 서보를 누름)
    S = B['S']; a, b = span(B); e0, e1 = earu(B); h = S['T']/2+.02; v0 = B['v0']; wt = wtop(B); e = TOL['ear']
    return M.add(box(a-.3, b+.3, v0-h, v0+h, B['wb']-S['bump'][2]-.3, wt+.3), box(e0-e, e1+e, v0-h, v0+h, eslot(B)[0]-.1, eslot(B)[1]+.1))
def horn(uH, vH, vs, rh, w0, w1, down, f=4.2):
    """조종면과 한 몸인 혼. w0~w1 판, down = -1 이면 w 작은 쪽 (출력 아래) 을 45도로 받침, +1 이면 큰 쪽. uH, vH = 힌지 축, vs = 그 옆 밑면 v, f = 앞 모서리가 힌지에서 뒤로."""
    r = 2.7; c = [(uH+r*math.cos(t), vH+rh+r*math.sin(t)) for t in np.linspace(0, 2*math.pi, 25)[:-1]]; base = [(uH+f, vH+1.), (uH+17., vH+1.)]; g = 1.25*(vH+rh+r-(vs-1.0))      # 1.25 = 앞으로도 나오므로 45도보다 조금 가파르게
    we = w0-g if down < 0 else w1+g; lo = [(uH+f, vH+1.), (uH+17., vH+1.), (uH+f, vs-1.), (uH+14., vs-1.)]
    foot = ext(c+base, *((w0, w0+.01) if down < 0 else (w1-.01, w1)))
    return M.add(ext(c+base, w0, w1), M.hull(foot, ext(lo, we, we+.01)))-wcyl(uH, vH+rh, w0-30, w1+30, HOLE)
# ==== 꼬리 ====================================================================================================
def tailB():      # u 를 비행기 x 로
    import vtail as V; B = dict(TAIL); x = V.XL; B.update(u0=x+B['u0'], cov=(x+B['cov'][0], x+B['cov'][1], *B['cov'][2:]), scr=[(x+u, w) for u, w in B['scr']], zmin=x+60.9); return B
def tail_O(): import vtail as V; return V.ext(V.foil(x1=V.XH-V.RH-V.VT['gap']), V.VT['sJ'], V.VT['bv'])
def tail_bay():
    import vtail as V; B = tailB(); cw, ct, cl, co = V.VT['con']; cu = V.XL+V.VT['conX']*V.VT['c']; w0 = V.VT['sJ']
    lead = box(cu-ct/2-.3, cu+ct/2+.3, -cw/2-.3, cw/2+.3, w0-1, B['wc']+1)      # 선 길: 플러그 하우징이 90도 돌아 지나감 (다시 물리지 않고 서보를 뺌). 플러그 칸 바닥 턱은 남아 멈춤이 됨
    return bay(B, tail_O(), lead)
def tail_horn():
    import vtail as V; B = tailB(); w = wrod(B)-ROD_D/2-.4; return horn(V.XH, 0., V.RH, B['rh'], w-3., w, -1)
# ==== 날개 ====================================================================================================
_W = {}
def _raw():
    if 'raw' not in _W: import trimesh; _W['raw'] = M.man(trimesh.load(next(M.SRC.glob('02_*+Y*'))))
    return _W['raw']
def _nose(y):      # 에일러론 앞 끝 (V 꼴 꼭짓점) x, z: 원본 03 에서
    if 'n' not in _W:
        import trimesh; t = trimesh.load(next(M.SRC.glob('03_*+Y*'))); t.merge_vertices(); t.fix_normals(); P = []
        for q_ in (580., 940.): q = np.vstack(t.section(plane_origin=[0, q_, 0], plane_normal=[0, 1, 0]).discrete); i = q[:, 0].argmin(); P.append((q_, q[i, 0], q[i, 2]))
        _W['n'] = P
    (y0, x0, z0), (y1, x1, z1) = _W['n']; k = (y-y0)/(y1-y0); return x0+(x1-x0)*k, z0+(z1-z0)*k
def axis(y):      # 경첩 축 = 두 면 가운데, 두께 가운데
    x, z = _nose(y); return (x+(_raw() ^ box(200, 320, y-.05, y+.05, 0, 200)).bounding_box()[3])/2, z
def ailB():
    B = dict(AILS); O = _raw().transform(W2L); a, b = earu(B)
    B['v0'] = min(vsurf(O, u, w) for u in (a, b) for w in (B['wb'], wtop(B)))-1.5-B['S']['T']/2-.02; return B, O
def wing_bay(): B, O = ailB(); c, cov = bay(B, O); return c.transform(L2W), cov.transform(L2W)
def _flat(y, s, a, b, W, t, tip=False):      # 축에서 s 쪽으로 a~b, 폭 W, 두께 t 판. tip = 위아래 끝을 45도로 뾰족하게 (홈 천장)
    return m3.Manifold.hull_points([(x+s*u, yy, z+k) for yy in (y-W/2, y+W/2) for x, z in [axis(yy)] for u in (a, b) for k in (-t/2, t/2)]+([(axis(yy)[0]+s*u, yy, axis(yy)[1]) for yy in (y-W/2-t/2-.05, y+W/2+t/2+.05) for u in (a, b)] if tip else []))
def hinge_slots(s): H = HINGE; return M.add(*[_flat(y, s, -2, H['L']/2+H['gapL'], H['W']+H['gapW'], H['t']+H['gapT'], True) for y in H['y']])      # s = -1 날개 쪽, +1 에일러론 쪽
def hinges(s): H = HINGE; return M.add(*[_flat(y, s, 0, H['L']/2, H['W'], H['t']) for y in H['y']])      # 산 경첩 (검사용)
def ail_horn(): B, _ = ailB(); w = wrod(B)-ROD_D/2-.4; x, z = axis(w); return horn(x, -z, -z+5.6, B['rh'], w-3., w, -1, 5.4).transform(L2W)      # 45도 받침은 안쪽 (y -) → 안쪽 조각은 안쪽 끝이 바닥
# ==== 3mf 부분 보강 ============================================================================================
_f = lambda n: dict(sparse_infill_density=f'{n}%'); _S = dict(sparse_infill_density='100%', sparse_infill_pattern='zig-zag')
# 12-25 가볍게: 하중은 88 km/h 에서 막대 7~8 N, 경첩 하나 2~3 N (보고서 22절) 이라 꽉 채움은 혼 판 (3 mm) 과 나사 둘레만. 벽 수는 바꾸지 말 것 (슬라이서가 그 상자를 따로 둘러 겉껍질이 끊김)
def _hm(s, y0, y1): return [(f'경첩 홈 둘레 {k+1}', box(*sorted((axis(y)[0]-s, axis(y)[0]+s*15)), y-12.5, y+12.5, axis(y)[1]-3, axis(y)[1]+3), _f(15)) for k, y in enumerate(HINGE['y']) if y0 < y < y1]
def _seat(B): e0, e1 = earu(B); h = B['S']['T']/2; return box(e0-4, e1+4, B['v0']-h-6, B['v0']+h+20, B['wb']-3, wtop(B)+3)      # 서보 몸통·귀 둘레
def _scr(B, O): return M.add(*[vcyl(u, w, vsurf(O, u, w)-B['t']-7, vsurf(O, u, w)-B['t']+.5, 6.) for u, w in B['scr']])      # M2 나사 둘레 Ø6
def _horn(x0, x1, v0, v1, w): return [('혼 판 (꽉 채움)', box(x0, x1, v0, v1, w-3.2, w+1), _S), ('혼 받침', box(x0, x1, v0, v1, w-28, w-3.2), _f(12))]
def mods_wing(i):      # 날개 좌표 (오른쪽), i = 조각 4 / 5
    o = _hm(-1, *((560, 780) if i == 4 else (780, 1000)))
    if i == 4: B, O = ailB(); o += [('에일러론 서보 둘레', _seat(B).transform(L2W), _f(12)), ('뚜껑 나사 둘레', _scr(B, O).transform(L2W), _S)]
    return o
def mods_ail(n):
    y = M.AIL['y']; o = _hm(1, *((0, y) if n == '안쪽' else (y, 2000)))
    if n == '안쪽': w = wrod(ailB()[0]); x, z = axis(w); o += [(a, m.transform(L2W), c) for a, m, c in _horn(x-4, x+19, -z+1, -z+30, w)]
    return o
def mods_panel(): B = tailB(); return [('서보 둘레', _seat(B), _f(15)), ('뚜껑 나사 둘레', _scr(B, tail_O()), _S)]
def mods_rudder(): import vtail as V; return _horn(V.XH-5, V.XH+19, 1, 30, wrod(tailB()))
