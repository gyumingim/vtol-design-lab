"""12-25 기성 비행 제어기 (Holybro Pixhawk 6C Mini Model-A) 와 전원 부품의 자리, 받침 STL 도형, 보기·검사용 상자. 비행기 자리 (페이지 좌표).
치수 출처: Pixhawk 6C Mini Model-A 54.3 x 39 x 17.5 (docs.holybro.com 치수 그림), INA-BM 27 x 20 x 6 (mateksys), UBEC 5A 50 x 17 x 10 (hobbywingdirect), RP3 22 x 13 x 4 (openelab), TFmini-S 42 x 15 x 16 (benewake), M9N 34 x 28 x 11 (holybro).
PM02 V3 = 25 x 25 x 10 (선 제외, 12-25 독립 검사가 확인한 값. 예전 45 x 18 x 12 는 어림이었음). 플러그·선이 나오는 길이는 추정, 45 의 끈 구멍은 실물을 잰 뒤 다시 맞출 것 -> [확인 필요]. 받침은 모두 몸통에 에폭시로 붙이거나 기존 보스·덮개를 씀 (몸통·날개 STL 은 안 바뀜, 배터리 뚜껑 29 만 선 구멍 추가)."""
import numpy as np, manifold3d as m3, make_v3 as M
FC = dict(L=54.3, W=39.0, H=17.5, x0=166.0, y0=-33.0, z0=36.4, ghs=12.0, pwm=17.0, side=11.0)      # 화살표가 왼쪽 (-y) 을 봄 = AHRS_ORIENTATION 6 (Yaw270). L 은 y 방향. 왼쪽 GH 플러그 12, 오른쪽 서보 플러그 17, 뒤 I2C·USB 11 (추정)
TR = dict(x0=161.0, x1=215.0, hy=45.8, slot=47.0, z0=30.0, t=2.4, rib=5.0, pad=4.0)      # 받침판: 판 밑 z, 두께, 앞뒤 테두리 높이, 진동 패드 두께. 12-25 밤: 판 반폭 46.6 → 45.8 (옆벽 덧댐 2.5 가 들어와도 틈 1 mm 이상), 비행 제어기 오른쪽으로 2 (양쪽 플러그 틈 약 2)
LG = dict(y0=42.6, z0=24.5, scr=(209.0, 40.6), gap=.15)      # 옆벽 선반: 안쪽 y, 밑 z, 나사 자리, 풀 틈
PL = dict(x0=36.0, x1=134.0, z0=22.0, z1=60.0, y=41.4, t=1.6)      # 오른쪽 옆벽 전장판
RF = dict(x=163.5, y=621.0, L=42.0, W=15.0, H=16.0, w=1.2)      # 거리 센서 (오른쪽 날개 피토 칸 덮개 밑)
near = lambda m: max(m.decompose(), key=lambda q: q.volume())
def grow(m, g=.15): return M.add(m, *[m.translate([a*g, b*g, c*g]) for a, b, c in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))])
def boxes():
    """검사·보기용 (이름, 도형, 무게 g, 출처)."""
    f = FC; b = M.box; x1 = f['x0']+f['W']; y1 = f['y0']+f['L']; z1 = f['z0']+f['H']; yp = PL['y']
    return {'Pixhawk 6C Mini Model-A': (b(f['x0'], x1, f['y0'], y1, f['z0'], z1), 42.4, '제조사 42.4 g'),
            '비행 제어기 플러그 자리 (추정)': (M.add(b(f['x0']+2, x1-2, f['y0']-f['ghs'], f['y0'], f['z0']+1, z1-1), b(f['x0']+2, x1-2, y1, y1+f['pwm'], f['z0']+2, z1-1), b(x1, x1+f['side'], f['y0']+11, f['y0']+36, f['z0']+3, z1-3)), 0, '추정'),
            '전류 센서 I2C-INA-BM': (b(103, 131, yp-9, yp, 23.5, 44), 4.0, '제조사 4 g'),
            '전원 모듈 PM02 V3 (5 V 만)': (b(38, 63, yp-10, yp, 22.5, 47.5), 20.0, '제조사 20 g'),
            '서보 BEC UBEC 5A': (b(38, 88, yp-10, yp, 47.7, 64.7), 21.0, '제조사 21 g'),
            '수신기 RP3 (ELRS)': (b(108, 130, yp-4.5, yp, 46, 59), 4.6, '판매처 4.6 g'),
            '콘덴서 1000 µF 35 V': (M.cyl((95.5, yp-6.7, 24), (95.5, yp-6.7, 50), 13), 6.0, '추정')}
def rangef(raw):
    """거리 센서와 그 꽂이 (피토 칸 덮개 27 밑에 접착). 렌즈가 아래."""
    r = RF; x0, x1, y0, y1 = r['x']-r['W']/2, r['x']+r['W']/2, r['y']-r['L']/2, r['y']+r['L']/2; w = r['w']+.2; q = raw ^ M.box(x0-w, x1+w, y0-w, y1+w, 40, 100); zc = q.bounding_box()[2]      # 덮개 밑면에서 가장 낮은 곳
    sen = M.box(x0, x1, y0, y1, zc-r['H']-.3, zc-.3); wall = M.box(x0-w, x1+w, y0-w, y1+w, zc-10., zc+8)-M.box(x0-.2, x1+.2, y0-.2, y1+.2, 0, 200)
    lug = M.add(*[M.box(x0-w, x1+w, a, b, zc-1.5, zc+8) for a, b in ((y0-w, y0+6), (y1-6, y1+w))])-M.box(x0-.2, x1+.2, y0-.2, y1+.2, 0, zc-.2)      # 양 끝은 덮개에 붙는 발
    return sen, near((wall+lug)-(raw+raw.translate([0, 0, -.1])+M.box(-900, 900, 0, 900, zc+3.5, 200)))
def parts(p, body, col=None):
    """{이름: (도형 비행기 자리)}. body = 몸통 조각 합친 것."""
    B = grow(body+col if col else body); g = LG['gap']; t = TR; o = {}; zt = t['z0']+t['t']
    # 1) 옆벽 선반 (좌우): 받침판이 뒤에서 앞으로 미끄러져 들어가 앞 턱에 걸리고, 뒤는 M3 나사
    sx, sy_ = LG['scr']; L = M.box(t['x0'], t['x1'], LG['y0'], 56, LG['z0'], t['z0'])+M.box(sx-4.6, t['x1'], 36.6, 56, LG['z0'], t['z0'])+M.box(t['x0'], t['x0']+7, LG['y0'], 56, LG['z0'], zt+2.6)
    L -= M.box(t['x0']+1.8, t['x1']+1, 0, t['slot'], t['z0'], zt+.3); L -= M.cyl((sx, sy_, 0), (sx, sy_, 60), M.D_INS)
    L -= m3.Manifold.hull_points([(x, y, z) for x in (t['x0']-1, sx-4.6) for y, z in ((LG['y0']-1, LG['z0']-1), (LG['y0']+4, LG['z0']-1), (LG['y0']-1, LG['z0']+4))])
    q = L-B; q = near(M.add(*[c for c in q.decompose() if c.bounding_box()[1] < 47])); o['47_비행제어기_선반_오른쪽'] = q; o['47_비행제어기_선반_왼쪽'] = M.mir(q)
    # 2) 받침판
    T = M.box(t['x0']+2, t['x1'], -t['hy'], t['hy'], t['z0'], zt)
    for a in (t['x0']+2, t['x1']-2.4): T += M.box(a, a+2.4, -34.5, 34.5, t['z0'], zt+(t['rib'] if a < 200 else 3.4))      # 앞뒤 테두리 (판이 떨지 않게)
    T -= M.add(*[M.cyl((sx, s*sy_, 0), (sx, s*sy_, 90), 3.4) for s in (1, -1)], *[M.box(166.0, 169.0, 1.5, 18.5, 0, zt+.01) for _ in (0,)], M.box(207.0, 210.0, 1.5, 18.5, 0, zt+.01))      # 끈 (폭 16) 구멍 2
    for x_, y_ in ((177, -14), (191, -14), (177, 10), (191, 10), (184, 28), (184, -30)): T -= M.cyl((x_, y_, 0), (x_, y_, zt+.01), 10)
    o['46_비행제어기_받침판'] = near(T)
    # 3) 오른쪽 옆벽 전장판: 판 + 벽 모양 발 5개
    q = PL; P_ = M.box(q['x0'], q['x1'], q['y'], q['y']+q['t'], q['z0'], q['z1']); ft = [(x, z) for x in (q['x0'], 88., q['x1']-10) for z in (q['z0']+2, q['z1']-12)]
    P_ += M.add(*[M.box(x, x+10, q['y'], 56, z, z+10) for x, z in ft]); P_ -= M.add(*[M.box(x, x+3, 0, 45, z, z+13) for x, z in ((49, 24.5), (72, 24.5), (49, 44), (76, 44), (101, 31), (132.2, 31))])      # 케이블타이·벨크로 구멍
    P_ = P_-grow(body+col if col else body, .2); o['45_전장판_오른쪽벽'] = near(M.add(*[c for c in P_.decompose() if c.bounding_box()[1] < 44]))
    # 4) 폰 받침: 앞 막대 (옆 턱 + 앞 멈춤) + 등뼈 + 끈 다리. 뒤는 몸통의 보스 2개 (x 247.5) 가 받침
    X0 = M.TRIM['phone']; zb = 17.55; F = M.box(X0+2, X0+18, -38.6, 38.6, 10.2, zb)+M.box(X0+18, 220, -9, 9, 10.2, 14.)+M.box(216, 241, -20, 20, 10.2, zb)
    F += M.add(*[M.box(X0+2, X0+18, *sorted((s*35.9, s*38.6)), 10.2, 23.5) for s in (1, -1)])+M.box(X0-1.9, X0-.4, -18, 18, 10.2, 23.5)+M.box(X0-1.9, X0+3, -18, 18, 10.2, zb)
    F -= M.box(218, 239, -30, 30, 14.2, zb-1.); F = F-B; o['48_폰받침'] = near(F)
    return o
def lid_cut(m):      # 배터리 뚜껑 29: 선 구멍 앞 (기체 쪽)·뒤 (배터리 쪽) 2개 + 커넥터 묶는 벨크로 구멍 2. AS150U 를 밖에서 뽑고, 뚜껑을 들면 두 반쪽이 구멍으로 빠짐
    X = M.BCON; return m-M.add(*[M._pr(M._rr(a, b, X['hy'], 8.), 60) for a, b in X['hole']], *[M.box(*X['slot'], *sorted((s*18., s*21.)), 60, 120) for s in (1, -1)])
def bcon(half=None):      # 끼운 커넥터 (모서리 둥근 상자). half = 'M' / 'F' 는 반쪽
    X = M.BCON; r = 7.; f = lambda a, b: m3.Manifold.batch_hull([M.cyl((a, s*(X['W']/2-X['H']/2), X['z0']+X['H']/2), (b, s*(X['W']/2-X['H']/2), X['z0']+X['H']/2), X['H']) for s in (1, -1)]); a = X['x0']; return f(a, a+X['L']) if half is None else f(a, a+47.4) if half == 'M' else f(a+X['L']-49.9, a+X['L'])
def items(W):
    """무게표에 넣을 줄: (이름, g, x 페이지, 근거). W = 3mf 순무게 (weights_2m raw)."""
    import json; b = boxes(); cx = lambda m: (m.bounding_box()[0]+m.bounding_box()[3])/2; w = lambda k: sum(v for n, v in W.items() if n.startswith(k)); o = [('전장: '+n, g, cx(m), s) for n, (m, g, s) in b.items() if g]
    o += [('전장: 거리 센서 TFmini-S', 5.0, RF['x'], '제조사 5 g'), ('전장: 콘덴서 470 µF ×2 (허브 옆)', 6.0, 222.0, '추정'), ('전장: 구리 분기 (납땜)·수축관', 12.0, 120.0, '추정'), ('전장: 비행 제어기 케이블', 15.0, 180.0, '추정'), ('전장: 진동 패드·벨크로·끈', 5.0, 180.0, '추정')]
    return o+[('출력 전장판 (오른쪽 벽)', w('45_'), 85.0, '3mf 순무게'), ('출력 비행 제어기 받침판 + 선반 ×2', w('46_')+w('47_'), 188.0, '3mf 순무게'), ('출력 폰 받침', w('48_'), 185.0, '3mf 순무게'), ('출력 거리 센서 꽂이', w('49_'), RF['x'], '3mf 순무게')]
def leads():
    """전원선 Ø6 (10 AWG) 길. 배터리 쪽 2: 배터리 뒤 → 뒤 구멍 → 암 커넥터 뒤. 기체 쪽 2: 수 커넥터 앞 → 앞 구멍으로 돌아 들어가 → 배터리 끈 위 → 오른쪽 벽 전류 센서."""
    import make_boom_mounts as BM; X = M.BCON; r = M.TRIM['x']+M.TRIM['L']; zc = X['z0']+X['H']/2; xb = X['x0']+X['L']; xh = 134.5
    U = [(X['x0'], zc), (30, zc)]+[(28-12.5*np.sin(t), 82.6+(zc-82.6)*np.cos(t) if np.cos(t) > 0 else 82.6+11.4*np.cos(t)) for t in np.linspace(.3, np.pi, 8)]      # 앞 구멍을 지나는 되돌이 (반지름 약 12)
    W1 = [(x, 9., z) for x, z in U]+[(60, 12.5, 71.2), (125, 12.5, 71.4), (xh, 18, 71), (xh, 32, 66), (xh+1, 37, 58), (xh, 35, 48), (134, 31, 40)]; W2 = [(x, -9., z) for x, z in U]+[(60, 4., 71.2), (132, 4., 72), (xh+5, 14, 74), (xh+7, 26, 68.5), (xh+8, 33, 61), (xh+7, 34, 44), (140, 33, 34)]
    return {'배터리 선 2': M.add(*[BM.bead([(r+4.0, y*.5, 50), (r+4.0, y*.5, 66), (r+3.5, y, 74), (143, y, 84), (137, y, 92), (131, y, zc), (xb, y, zc)], 6) for y in (-9., 9.)]), '기체 전원선 2': M.add(BM.bead(W1, 6), BM.bead(W2, 6))}
