"""다리 + 배 밑 짐 자리. python tools/legs2.py [결과 json] = 자리·강도·짐 계산
12-24 밤 (사용자: "다리도 카본으로", "ㄷ 자 90도 돌린 모양으로", "서스펜션을 달아", "구조는 최대한 단순하게"): 앞에서 보면 ⊓ 인 틀 2개 (앞뒤 같은 부품).
틀 하나 = 카본관 가로대 Ø20/18 (에폭시) + 받침 07 (배 밑, 나사 4개) + 모서리 이음 08 두 개 (에폭시) + 다리 관 Ø14/12 두 개 (모서리 속에서 미끄러짐).
서스펜션 (넷 다 같음): 다리 관 속에 압축 스프링. 위 끝 = 모서리 지붕, 아래 끝 = 관에 붙인 마개 36. 지붕에서 스프링 가운데로 내려가 마개에 박히는 M3x80 하나가 빠짐 멈춤 (착지 때 볼트 머리가 위로 솟음). 모서리 밑 O링 P14 = 마찰 감쇠 + 흙 막이. 관 끝 = 발캡 38 (딱딱한 플라스틱: 땅에서 미끄러지게).
다리 관은 곧게 (0도). 12-24 밤: 앞뒤로 7도 벌리던 것을 없앰 (눌리면 발이 벌어져 곧은 착지에서도 몸통 이음을 벌렸음, 독립 검사). 맞춤 자 37 도 없앰.
고정 (틀마다 M3x35 4개 + M3 와셔 바깥 Ø7 x 0.5, 모두 같은 나사): 몸통 조각 2 바닥 덩이의 인서트 (make_v3 EAR, EARO). 두 틀이 모두 조각 2 하나에만 앉음. 예전 안쪽 받침 35·너트·뚫기는 없앰.
타공판 06: 장착 나사 머리를 접시 (M3x16) 로 묻어 배 밑이 평평. 34 = 짐판 (타공판에 M3x10 4개).
좌표 = make_v3 (페이지 mm, x 뒤로, z 0 = 배 밑, 땅 -125.75). 모서리 좌표 u = 가로대 축에서 다리 관을 따라 아래로."""
import sys, json, math, functools, pathlib, datetime, numpy as np, trimesh, manifold3d as m3
from shapely.geometry import Point, box as sbox
from shapely.ops import unary_union
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M
ST = float(__import__('os').environ.get('LEG_ST', 56)); ZG, FY = -100.75-ST, 121.5      # 행정 mm. 12-25: 25 → 56, 예압 58 → 47 N (예전 다리는 5.5 km/h 에서 바닥을 침). 예전 모양 = LEG_ST=25. 늘어난 만큼 모서리 통과 다리가 아래로 길어짐 (다 눌렸을 때 높이는 같음)
BAR = dict(D=20., d=18., z=-14., gap=.2, L=224.)      # 가로대
TUB = dict(D=14., d=12., L=108.); TILT = 0.      # 다리 관, 앞뒤 기울기 (도)
RUB = dict(D=17., d2=17., h=16., t=4., gap=.15)      # 발캡 38 (12-24 밤: 고무 캡 대신 뽑는 딱딱한 PLA 캡, 에폭시. 고무는 마른 콘크리트에서 0.6~0.85 로 붙잡아 끌림 힘이 큼, 딱딱한 플라스틱은 약 0.3): 바깥지름, 높이, 바닥 두께
if ST >= 40: RUB = dict(D=34., d2=34., h=4., t=4., gap=.15)      # 12-25: 발 38 + 마개 36 을 한 조각으로 (관 밑 원판 Ø32 x 4 + 관 속 마개). 원판이 커서 넘어짐 각을 맞추고 (닿는 끝 = 반지름 - 1.5), 관을 겉에서 감싸지 않아 56 mm 눌려도 모서리 통에 안 닿음
SUS = dict(st=ST, gap=.4, wall=3.2, wl=None if ST < 40 else 2.6, roof=5., ub=31.+ST if ST < 40 else 100.75+ST-14.-4.-ST-1.75, uc=-26.5)      # 행정, 미끄럼 여유 (지름), 통 벽, 지붕 두께, 통 입구 u, 통 천장 u
ORG = dict(u=SUS['ub']-5., w=3.2, D=18.1)      # O링 P14 (13.8 x 2.4) 홈: 가운데 u, 폭, 지름 (눌림 20 %)
SPR = dict(D=11.6, wire=1.6, L0=85.5, k=3.61, L=69.5) if ST < 40 else dict(D=11.6, wire=1.6, L0=172.5, k=1.805, L=145.)      # 두 개 + 사이 고리 판 1.5 (L0 에 넣음): 예압 49.6 N, 다 눌린 힘 150.7 N      # 스프링 RS PRO 121-214: 바깥지름, 선 (추정), 자유 길이, 상수 N/mm / L = 끼운 길이 (펴졌을 때)
CT = math.cos(math.radians(TILT)); UG = (BAR['z']-ZG)/CT-RUB['D']/2*math.tan(math.radians(TILT)); UT = UG-RUB['t']      # 발캡 바닥 u, 관 아래 끝 u
PLG = dict(D=11.7, u0=SUS['uc']+SPR['L'], ins=9.)      # 마개 36: 관 속에 붙임, 윗면 u = 스프링 아래 끝
ROD = dict(D=8., d=6., L=85., lip=10., cap=11., stop=72.) if ST >= 40 else None      # 안내봉 = 카본 관 8/6 x 85 (지붕에 M3x16 하나로 매달림, 스프링 속): 스프링이 옆으로 휘는 것을 막고, 마개에 박힌 M3x80 의 머리가 봉 밑 PLA 고리 (lip, 에폭시) 에 걸려 빠짐 멈춤. 위 PLA 속마개 (cap) 에 M3x16. stop = 머리 밑 ~ 마개 윗면 (O링 2 포함). 지붕 위로 솟는 것이 없음
if ROD: PLG['ins'] = 14.5; SPR['mid'] = 1.5      # 스프링 두 개 사이 고리 판 두께
NCH = None      # 먼저 부러지게 판 V 홈은 없앰 (남는 벽 0.8 mm 는 뽑기도 셈하기도 못 믿음, 독립 검사). dict(u=, R=) 로 다시 켤 수 있음
SOK = dict(L=26., wall=2.8, end=2.)      # 모서리 이음의 가로대 자리: 길이, 벽, 가로대 끝 막음
GR = {'06': 63.6, '07': 37.97, '08': 31.5, '36': 6.5, '38': 0., '34': 29.5, 'bolt': 19.7} if ST >= 40 else {'06': 63.6, '07': 30.6, '08': 29.9, '36': 6.0, '38': 1.9, '34': 29.5, 'bolt': 19.7}      # 3mf 순무게 g (한 개). 12-26: 07 32.40, 08 31.50 (벽 4줄 15 %, 위아래 8겹), 36 = 발과 마개 한 조각 (Ø32 5.99 + Ø34 몫 0.5, 100 %)
_dx = -(ZG-BAR['z'])*math.tan(math.radians(TILT))
BX, RX, TB, PXL = 121., 137.5, 104.5, 96.5; REAR = lambda x: 405.-x      # 앞 틀: 가로대 x (두 나사 줄 한가운데), 안쪽 / 바깥 나사 줄 x, 받침 앞 끝. 뒤 틀 = 같은 것을 타공판 가운데 (x 202.5) 둘레로 180도 돌림 -> 나사 줄이 267.5 (타공판 격자)
LEG = dict(front=dict(bar=BX, pad=(PXL, 143.5), foot=BX-_dx, rows=(RX,), tb=TB, sg=1), rear=dict(bar=REAR(BX), pad=(261.5, REAR(PXL)), foot=REAR(BX-_dx), rows=(REAR(RX),), tb=REAR(TB), sg=-1))      # sg = -1 : 앞 틀을 z 둘레로 돌림
TOP = -.1; ZF = ZG+RUB['h']                       # 받침 윗면 z, 발캡 윗면 z
YS, HB, D, CB = 30.0, 44.0, 3.4, 6.0                  # 나사 y, 받침 반폭, 나사 구멍, 머리 자리
YB = 37.0      # 바깥 나사 y (make_v3.EARO)
SCR = dict(L=35., seat=21.3, R=5.0, e=1., k=2.5, w=.5)      # 12-26 틀 고정 나사: M3 길이, 머리 밑 두께 (윗면 z -0.1 에서), 머리가 앉는 기둥의 반지름·모서리·이음 둥글림. 0.5 mm 칸 전단 포함, 문턱 1.7: 판을 6.5 깊이로 파면 0.68, 밑면에 앉히면 (M3x25) 0.77, z -15.4 기둥 0.57, z -20.4 기둥 0.89 (모두 머리 자리가 가로대 등을 조금이라도 파서 생긴 직각 홈) -> 등이 물러나는 z -21.4 까지 내리고 둥글림을 줄여 아무것도 안 팜. 기둥 Ø10 + 와셔 (바깥 Ø7 x 0.5): 나사 옆 단단함이 상한 (구멍 끝에 닿음, 약 1020 N/mm) 이어도 1.90 (Ø8.4 는 600 N/mm 에서 1.70, 800 에서 1.56). 끝 z = -21.9 + 35 = 13.1
SEAT = SCR['seat']
MOUNT = [(157.5, 30.), (157.5, -30.), (247.5, 30.), (247.5, -30.)]
FREE = dict(x=(143.5, 261.5), y=37.5)                   # 빈 자리 (받침 사이)
PP = dict(x=(156., 249.), hy=37., t=4.0, z=-.3, bolt=[(167.5, 30.), (167.5, -30.), (237.5, 30.), (237.5, -30.)])      # 짐판
def smin(a, b, k): h = np.maximum(k-np.abs(a-b), 0)/k; return np.minimum(a, b)-h*h*k/4
def rcyl(r, z0, z1, e, R, Z): d2, dz = R-r+e, np.maximum(z0-Z, Z-z1)+e; return np.hypot(np.maximum(d2, 0), np.maximum(dz, 0))+np.minimum(np.maximum(d2, dz), 0)-e      # 끝 모서리 e 로 둥근 원기둥 거리
def mesh_of(fn, lo, hi, h=.7):      # 거리 함수 -> 매끈한 덩어리
    from skimage.measure import marching_cubes
    ax = [np.arange(l, u+h, h) for l, u in zip(lo, hi)]; V = np.stack([fn(*np.meshgrid([x], ax[1], ax[2], indexing='ij'))[0] for x in ax[0]]); v, f, _, _ = marching_cubes(V.astype(np.float32), 0., spacing=(h,)*3); v = v+np.array(lo); m = m3.Manifold(m3.Mesh(v.astype(np.float32), f[:, ::-1].astype(np.uint32)))
    m = m if m.volume() > 0 else m3.Manifold(m3.Mesh(v.astype(np.float32), f.astype(np.uint32))); assert m.status() == m3.Error.NoError and m.volume() > 0; return m.simplify(.015)
def hbore(a, b, d, up, flat=.45):      # 눕혀 뽑는 구멍: 위쪽 (up) 을 45도 지붕으로 깎고 평평하게 자름 (서포트 없이). flat = 원 위로 더 파는 높이 mm
    a, b, up = (np.array(q, float) for q in (a, b, up)); r = d/2; e = (b-a)/np.linalg.norm(b-a); w = np.cross(up, e); h = r+flat; c = r*math.sqrt(2)-h; q = [r*math.sqrt(.5)*(up+w), r*math.sqrt(.5)*(up-w), h*up+c*w, h*up-c*w, 0*up]; pts = np.array([p+t for p in (a, b) for t in q]); return M.cyl(tuple(a), tuple(b), d)+m3.Manifold.hull_points(pts)
EDGE = float(__import__('os').environ.get('SADDLE_EDGE', 4)); FLARE = [float(v) for v in __import__('os').environ.get('SADDLE_FLARE', '0:0').split(':')]      # 07 등 끝: 모서리 둥글기 mm; 가로대 구멍 아래 반쪽을 |y| 36 부터 끝 (44) 에서 반지름 +1.4 가 되게 나팔꼴로 벌림 (접착제 채우지 않음). 12-25: 끝까지 붙이면 휘는 가로대가 밑 살 끝을 잡아당김. 12-26: 새 하중에서 원래 모양 (둥글기 4, 나팔꼴 없음) 이 통과해 기본을 되돌림
def saddle():
    """07 받침 (앞 자리, 뒤는 180도 돌림): 윗면이 배 밑에 닿는 평판 + 가로대가 지나는 둥근 등. 윗면을 바닥에 놓고 뽑음."""
    q = LEG['front']; x0, x1 = q['pad']; c, hx = (x0+x1)/2, (x1-x0)/2; r = BAR['D']/2+BAR['gap']/2+3.1; t = 10.5
    def f(X, Y, Z):
        rp, e = 11., 3.5; qx, qy = np.abs(X-c)-hx+rp, np.abs(Y)-HB+rp; pad = np.hypot(np.maximum(qx, 0), np.maximum(qy, 0))+np.minimum(np.maximum(qx, qy), 0)-rp+e; pz = np.maximum(-t-Z, Z-6)+e; pad = np.hypot(np.maximum(pad, 0), np.maximum(pz, 0))+np.minimum(np.maximum(pad, pz), 0)-e
        o = smin(pad, rcyl(r, -HB, HB, EDGE, np.hypot(X-q['bar'], Z-BAR['z']), Y), 10.)
        for x, y in ((q['rows'][0], YS), (q['tb'], YB)): o = smin(o, rcyl(SCR['R'], TOP-SEAT, 0, SCR['e'], np.hypot(X-x, np.abs(Y)-y), Z), SCR['k'])
        return o
    m = mesh_of(f, (x0-4, -HB-4, -32), (x1+4, HB+4, 9)) ^ M.box(0, 420, -100, 100, -60, TOP); y = HB+6; m -= hbore((q['bar'], -y, BAR['z']), (q['bar'], y, BAR['z']), BAR['D']+BAR['gap'], (0, 0, -1))
    if FLARE[1]:
        for s in (1, -1): m -= m3.Manifold.cylinder(HB+2-FLARE[0], BAR['D']/2+BAR['gap']/2-.12, BAR['D']/2+BAR['gap']/2+FLARE[1]*(HB+2-FLARE[0])/(HB-FLARE[0]), 73).rotate([-90*s, 0, 0]).translate([q['bar'], s*FLARE[0], BAR['z']]) ^ M.box(q['bar']-30, q['bar']+30, -60, 60, -60, BAR['z'])
    for x, y in [(x, s*YS) for x in q['rows'] for s in (1, -1)]+[(q['tb'], s*YB) for s in (1, -1)]: m -= M.cyl((x, y, -40), (x, y, 6), D)+M.cyl((x, y, -40), (x, y, TOP-SEAT), CB)
    return max(m.decompose(), key=lambda t: t.volume())
def corner():
    """08 모서리 이음 (넷 같음). 자기 좌표: 다리 관 축 = z 축 (아래 = -u), 가로대는 -y 쪽에서 들어옴, 가로대 축 z 0. 눕혀 뽑음 (위 = +x): 두 관 축이 층 안에 있음."""
    S = SUS; rb = (TUB['D']+S['gap'])/2; R = rb+S['wall']; ro = (BAR['D']+BAR['gap'])/2; Rs = ro+SOK['wall']; ye = -(rb+SOK['end']); z1 = -S['uc']+S['roof']
    wl, zt = S.get('wl') or S['wall'], 26.; ze = 36.; tp = lambda z: (S['wall']-wl)*np.clip((-z-zt)/(ze-zt), 0, 1)      # wl = 통 아래쪽 벽: 가로대 축에서 26~36 mm 아래에서 얇아짐 (가장 센 자리는 이음 바로 밑 z -19)
    f = lambda X, Y, Z: smin(rcyl(R, -S['ub'], z1, 3.5, np.hypot(X, Y)+tp(Z), Z), rcyl(Rs, ye-SOK['L'], 0, 3.5, np.hypot(X, Z), Y), S.get('fk', 9.))
    m = mesh_of(f, (-Rs-3, ye-SOK['L']-4, -S['ub']-4), (Rs+3, R+4, z1+4)); up = (1., 0, 0); xb = Rs-.5
    m = (m+M.add(*[hbore((0, 0, a_), (0, 0, b_), 2*(R-float(tp(a_))), (-1., 0, 0), xb-R+float(tp(a_))) for a_, b_ in ([(-zt, z1)]+[(-zt-(ze-zt)*(i+1)/4, -zt-(ze-zt)*i/4+.05) for i in range(4)]+[(-S['ub'], -ze+.05)] if wl < S['wall'] else [(-S['ub'], z1)])])+hbore((0, ye-SOK['L'], 0), (0, 0, 0), 2*Rs, (-1., 0, 0), xb-Rs)) ^ M.box(-xb, 50, -200, 200, -200, 200)      # 바닥 (-x) 을 평평하게, 둥근 밑은 45도로 (서포트 없이)
    m -= hbore((0, 0, -S['ub']-5), (0, 0, -S['uc']), 2*rb, up)+hbore((0, ye-SOK['L']-5, 0), (0, ye, 0), 2*ro, up)+M.cyl((0, 0, 0), (0, 0, z1+5), 3.5)+M.cyl((0, 0, -ORG['u']-ORG['w']/2), (0, 0, -ORG['u']+ORG['w']/2), ORG['D'])
    if NCH: r, k, h = NCH['R'], 12., 0.3; m -= m3.Manifold.revolve(m3.CrossSection([[(r, -h), (r+k, -h-k*.7), (r+k, h+k*.7), (r, h)]]), 96).translate([0, 0, -NCH['u']]) ^ M.box(-40, 40, -40, 40, -NCH['u']-4, -NCH['u']+4)
    return max(m.decompose(), key=lambda t: t.volume())
def plug():
    if ROD: return foot()
    return plug0()
def plug0():      # 36 마개 (자기 좌표: 아래 면 z 0): 관 아래 끝에 에폭시. 윗면 가운데 M3 인서트
    L = UT-PLG['u0']; return m3.Manifold.cylinder(L-1, PLG['D']/2, PLG['D']/2, 64)+m3.Manifold.cylinder(1, PLG['D']/2, PLG['D']/2-.6, 64).translate([0, 0, L-1])-M.cyl((0, 0, L-PLG['ins']), (0, 0, L+1), M.D_INS)
def foot():
    if ROD: r, t, L = RUB['D']/2, RUB['t'], UT-PLG['u0']; return m3.Manifold.cylinder(1.5, r-1.5, r, 96)+m3.Manifold.cylinder(t-1.5, r, r, 96).translate([0, 0, 1.5])+plug0().translate([0, 0, t])
    return foot0()
def foot0():      # 38 발캡 (자기 좌표: 바닥 z 0): 다리 관 아래 끝에 씌워 에폭시. 밑 모서리를 깎아 걸리지 않게
    r, h, t = RUB['D']/2, RUB['h'], RUB['t']; return m3.Manifold.cylinder(1.5, r-1.5, r, 64)+m3.Manifold.cylinder(h-1.5, r, r, 64).translate([0, 0, 1.5])-M.cyl((0, 0, t), (0, 0, h+1), TUB['D']+RUB['gap'])
def put(m, k, s, sl=0.):      # 모서리 좌표 -> 비행기 자리. sl = 눌린 길이 (관 쪽 부품)
    q = LEG[k]; m = m.translate([0, 0, sl]); m = m if s > 0 else m.rotate([0, 0, 180]); return m.rotate([0, q['sg']*TILT, 0]).translate([q['bar'], s*FY, BAR['z']])
def around(m, k): c = 202.5; return m if k == 'front' else m.rotate([0, 0, 180]).translate([2*c, 0, 0])
def bar(k): x = LEG[k]['bar']; L = BAR['L']/2; return M.cyl((x, -L, BAR['z']), (x, L, BAR['z']), BAR['D'])-M.cyl((x, -L-1, BAR['z']), (x, L+1, BAR['z']), BAR['d'])
def tube(k, s, sl=0.): z0 = -UT; return put(M.cyl((0, 0, z0), (0, 0, z0+TUB['L']), TUB['D'])-M.cyl((0, 0, z0-1), (0, 0, z0+TUB['L']+1), TUB['d']), k, s, sl)
def rubber(k, s, sl=0.): return put(foot().translate([0, 0, -UG]), k, s, sl)      # 발캡 38
def screws(k, s): q = LEG[k]; z = TOP-SEAT-SCR['w']; return M.add(*[M.cyl((x, s*y, z), (x, s*y, z+SCR['L']), 3)+M.cyl((x, s*y, z), (x, s*y, z+SCR['w']), 7)+M.cyl((x, s*y, z-3), (x, s*y, z), 5.5) for x, y in ((q['tb'], YB), (q['rows'][0], YS))])      # 틀 고정 나사 M3 x SCR['L'] (한쪽 2개)
def stopbolt(k, s, sl=0.):
    z = -SUS['uc']+SUS['roof']
    if ROD: return put(M.cyl((0, 0, z-16), (0, 0, z), 3)+M.cyl((0, 0, z), (0, 0, z+3), 5.5), k, s)      # M3x16, 안 움직임
    return put(M.cyl((0, 0, z-80), (0, 0, z), 3)+M.cyl((0, 0, z), (0, 0, z+3), 5.5), k, s, sl)
def guide(k, s): z = -SUS['uc']; q = ROD; t = M.cyl((0, 0, z-q['L']), (0, 0, z), q['D'])-M.cyl((0, 0, z-q['L']-1), (0, 0, z-q['cap']), q['d'])-M.cyl((0, 0, z-q['cap']-1), (0, 0, z+1), 2.7); return put(t+(M.cyl((0, 0, z-q['L']), (0, 0, z-q['L']+q['lip']), q['d']+.1)-M.cyl((0, 0, z-q['L']-1), (0, 0, z), 3.3)), k, s)      # 안내봉 + 아래 고리 + 위 속마개
def pullbolt(k, s, sl=0.): z = -PLG['u0']+ROD['stop']; return put(M.cyl((0, 0, z-80), (0, 0, z), 3)+M.cyl((0, 0, z), (0, 0, z+3), 5.5), k, s, sl)      # M3x80: 마개에 박혀 다리와 같이 움직임
def oring(k, s): r = (ORG['D']-1.95)/2; return put(m3.Manifold.revolve(m3.CrossSection.circle(.97, 16).translate([r, 0]), 48).translate([0, 0, -ORG['u']]), k, s)
def spring(k, s, sl=0., n=20 if ST < 40 else 40):      # 그림용 나선
    L = SPR['L']-sl; w = SPR['wire']; R = (SPR['D']-w)/2; t = np.linspace(0, 1, n*20+1); c = np.stack([R*np.cos(2*math.pi*n*t), R*np.sin(2*math.pi*n*t), -SUS['uc']-w/2-t*(L-w)], 1); m = trimesh.creation.sweep_polygon(Point(0, 0).buffer(w/2, 3), c); return put(M.man(m), k, s)
def frame(k):      # 틀 한 벌의 고정된 부분 (받침 + 가로대 + 모서리 둘)
    c = corner(); return dict(saddle=around(saddle(), k), bar=bar(k), **{f'corner_{s}': put(c, k, s) for s in (1, -1)})
def legtube(k, s, sl=0.): return tube(k, s, sl) if ROD else M.add(tube(k, s, sl), put(plug().translate([0, 0, -UT]), k, s, sl))
def plate_mod(pl):      # 타공판: 장착 구멍 접시 자리 (머리 Ø6 + 여유). 네 세로 모서리 = 몸통 홈 (make_v3.POCK) 과 같은 타원 (12-26)
    X0, Y0, z0, X1, Y1, Z1 = pl.bounding_box(); rx, ry = M.POCK['r']
    pl = pl^m3.Manifold.batch_hull([m3.Manifold.cylinder(Z1-z0+2, 1, 1, 96).scale([rx, ry, 1]).translate([x, y, z0-1]) for x in (X0+rx, X1-rx) for y in (Y0+ry, Y1-ry)])
    for x, y in MOUNT: pl -= m3.Manifold.cylinder(2.0, 3.35, 1.7, 48).translate([x, y, z0-.01])+m3.Manifold.cylinder(1, 3.35, 3.35, 48).translate([x, y, z0-1])
    return pl
def payload_plate():
    """34 짐판: 자리 z -0.3 (타공판 밑면에 닿게 조임). 네 귀 = 타공판에 거는 구멍 (밑에서 접시 M3x10), 가운데 = 10 mm 격자 Ø3.4 (윗면에 접시 자리, 물건 나사는 위에서 넣고 밑에서 너트), 정가운데 Ø6.6 = 카메라 1/4 인치."""
    x0, x1 = PP['x']; hy, t, z = PP['hy'], PP['t'], PP['z']; cx = (x0+x1)/2; r = 4
    m = m3.Manifold.batch_hull([M.cyl((x, y, z-t), (x, y, z), 2*r) for x in (x0+r, x1-r) for y in (hy-r, -hy+r)]); cone = lambda x, y, up: (m3.Manifold.cylinder(2.0, 1.7, 3.35, 48).translate([x, y, z-1.99]) if up else m3.Manifold.cylinder(2.0, 3.35, 1.7, 48).translate([x, y, z-t-.01]))
    cut = [M.cyl((x, y, z-t-1), (x, y, z+1), D)+cone(x, y, 0) for x, y in PP['bolt']]; H = []
    for i in range(-4, 5):
        for j in range(-3, 4):
            x, y = cx+10*i, 10*j
            if (i, j) == (0, 0) or min(math.hypot(x-a, y-b) for a, b in PP['bolt']) < 9: continue
            H.append((x, y)); cut.append(M.cyl((x, y, z-t-1), (x, y, z+1), D)+cone(x, y, 1))
    cut.append(M.cyl((cx, 0, z-t-1), (cx, 0, z+1), 6.6)); return m-M.add(*cut), H
LAYC = np.array([[0, -1., 0], [0, 0, -1.], [1., 0, 0]])      # 08 출력 자세 (행 = 출력 축): 비행기 x 가 위
def unlay(t, R, ref): t = t.copy(); t.vertices = t.vertices@R; t.apply_translation(np.array(ref.bounding_box()[:3])-t.bounds[0]); return M.man(t)
def lay(m, R): t = M.tm(m); t.vertices = t.vertices@R.T; t.vertices -= t.bounds[0]; return t
FLIP = np.array([[1., 0, 0], [0, -1., 0], [0, 0, -1.]])      # 07: 윗면을 바닥에
def placed(dst=None):
    """저장된 STL 06·07·08·34·36 을 비행기 자리로 + 사는 관: [(이름, 메시)]."""
    import legs_place as LP, v3_params; p = v3_params.read(); d = LP.page(); T, _ = LP.kabsch(*d['plate']); L = lambda n: trimesh.load(pathlib.Path(dst or M.OUT)/n); a = L(F06); a.apply_transform(T); c = L(F34); c.apply_translation([PP['x'][0], -PP['hy'], PP['z']-PP['t']]); sd = unlay(L(F07), FLIP, saddle()); co = unlay(L(F08), LAYC, corner()); pg = M.man(L(F36)); pg = pg.translate([-(pg.bounding_box()[0]+pg.bounding_box()[3])/2, -(pg.bounding_box()[1]+pg.bounding_box()[4])/2, -pg.bounding_box()[2]-(UG if ROD else UT)]); o = [('타공판', a), ('짐판', c)]
    for k in ('front', 'rear'):
        o += [(f'다리 받침 {KO[k]}', M.tm(around(sd, k))), (f'다리 가로대 {KO[k]}', M.tm(bar(k)))]
        for s in (1, -1): o += [(f'다리 모서리 {KO[k]} {KO[s]}', M.tm(put(co, k, s))), (f'다리 관 {KO[k]} {KO[s]}', M.tm(tube(k, s))), (f'다리 마개 {KO[k]} {KO[s]}', M.tm(put(pg, k, s)))]
    return o
def items():
    """무게 셈 항목 [(이름, g, 페이지 x, z)]. 카본 1.55 g/cm3, 스프링 = 선 1.6 x 20감기, 고무·에폭시 추정. PLA = 3mf 순무게 (GR)."""
    cf = lambda q, L_: math.pi/4*(q['D']**2-q['d']**2)*L_*1.55e-3; spr = math.pi*(SPR['D']-SPR['wire'])*20*math.pi/4*SPR['wire']**2*7.85e-3; o = []
    for k in ('front', 'rear'):
        q = LEG[k]; at = lambda u: (q['bar']-q['sg']*u*math.sin(math.radians(TILT)), BAR['z']-u*CT); xs, zs = (q['pad'][0]+q['pad'][1])/2, -10.; n = f'다리 {KO[k]} 틀: '
        def mix(*L_): g = sum(a for a, _, _ in L_); return g, sum(a*b for a, b, _ in L_)/g, sum(a*c for a, _, c in L_)/g
        o += [(n+('받침 07 + 모서리 08 ×2 + 발·마개 36 ×2 (PLA)' if ROD else '받침 07 + 모서리 08 ×2 + 마개 36 ×2 + 발캡 38 ×2 (PLA)'), *mix((GR['07'], xs, zs), (2*GR['08'], *at(18.)), (2*GR['36'], *at((PLG['u0']+UT)/2)), (2*GR['38'], *at(UG-6)))),
              (n+'카본관 가로대 Ø20/18 + 다리 Ø14/12 ×2', *mix((cf(BAR, BAR['L']), *at(0.)), (2*cf(TUB, TUB['L']), *at(UT-TUB['L']/2)))),
              (n+'스프링 ×2 · M3x80 ×2 · O링 · 에폭시 · 고정 나사', *mix(*([(2*spr, *at(8.)), (2*4.8, *at(8.))] if not ROD else [(4*spr+.4, *at(SUS['uc']+SPR['L']/2)), (2*4.8, *at(PLG['u0']-32.)), (2*5.3, *at(SUS['uc']+ROD['L']/2))]), (.4, *at(ORG['u'])), (4., *at(0.)), (GR['bolt']/2+1.2, xs, 0.)))]
    return o
ENV = dict(top=(147., 258., PP['z']-PP['t'], -29.), low=(135., 270., -29., -95.), y=100.)      # 짐이 들어갈 자리: 받침 사이 (위) / 다리 사이 (아래). 바닥 95 = 땅에서 30 mm
def free(): (a, b, z1, z0), (c, d, w1, w0) = ENV['top'], ENV['low']; y = ENV['y']; return M.add(M.box(a, b, -y, y, z0-.01, z1), M.box(c, d, -y, y, w0, w1))
F06, F07, F08, F34, F36, F38 = '06_타공판_x0.75.stl', '07_다리받침_같은것2개_PLA.stl', '08_다리모서리이음_같은것4개_PLA.stl', '34_짐판_PLA.stl', '36_다리관마개_같은것4개_PLA.stl', '38_다리발캡_같은것4개_PLA.stl'
KO = {'front': '앞', 'rear': '뒤', 1: '오른쪽', -1: '왼쪽'}
def bodyof(p):
    FP = M.fuselage(p, M.SRC)[0]; return M.add(*FP)
def make(p, body=None, ring=None):
    """비행기 자리: {'plate','saddle','corner','plug','payload'}."""
    import legs_place as LP; d = LP.page(); T, _ = LP.kabsch(*d['plate']); t = trimesh.load(next(M.SRC.glob('06_*'))); t = M.tm(M.add(*[M.man(c) for c in t.split(only_watertight=False) if abs(c.volume) > 1])); t.apply_transform(T)
    return dict(plate=plate_mod(M.man(t)), saddle=saddle(), corner=corner(), plug=plug(), foot=foot(), payload=payload_plate()[0]), T
def save_all(dst, p, body=None, ring=None):
    q, T = make(p, body, ring); dst = pathlib.Path(dst); t = M.tm(q['plate']); t.apply_transform(np.linalg.inv(T)); pp = M.tm(q['payload']); pp.vertices -= pp.bounds[0]
    for n, g in ((F06, t), (F07, lay(q['saddle'], FLIP)), (F08, lay(q['corner'], LAYC)), (F36, M.tm(q['plug'])), *([] if ROD else [(F38, M.tm(q['foot']))]), (F34, pp)):      # 긴 다리: 38 은 36 과 한 조각이라 없음
        for k in (0, 1e-3, 3e-3, 1e-2, 2e-2):      # 저장했다 다시 읽어도 닫혀 있게 (STL 반올림)
            h = M._tm(M.man(g).simplify(k)) if k else g; h.export(dst/n); q_ = trimesh.load(dst/n)
            if q_.is_watertight and q_.is_winding_consistent and q_.body_count == 1 and q_.volume > 0: break
        else: raise SystemExit('나쁜 메시 '+n)
        g = q_; print(n, g.extents.round(1), round(g.volume/1000, 2), 'cm3')
    return q
# ---- 강도 (손 계산: 카본관. PLA 이음·받침은 fea_local 다리)
WALL, INFILL = 2.2, .15      # 07·08 벽 5줄 = 2.2 mm, 채움
MNT = GR['34']+4.5      # 짐을 달 때 더해지는 짐판 + 접시 M3x10 4개 + 인서트 4개, g (추정 4.5)
MUG = .4      # 땅 마찰 (딱딱한 플라스틱 ↔ 마른 콘크리트 표 값 0.3 에 여유를 둔 값, 추정)
def strength(m=6.6, ng=15.6):
    """관마다 가장 큰 응력 (MPa). 허용 = 굽힘 200, 비틀림 전단 50 (추정)."""
    W = m*9.80665; o = {}; I = lambda D, d: math.pi/64*(D**4-d**4); yb = HB; ys = FY-SUS['wall']-7.2-SOK['end']-SOK['L']
    for nm, F, side, drag, sl in (('네 발 곧게', W*ng/4, 0, 0, 25), ('네 발 + 앞뒤 끌림', W*ng/4, 0, MUG, 25), ('네 발 + 옆 끌림 (바깥)', W*ng/4, MUG, 0, 25), ('한 발 3 g + 옆 끌림', W*3, MUG, 0, 25), ('덜 눌림 (10 mm) + 끌림', SPR['k']*(SPR['L0']-SPR['L']+10)/.6, 0, MUG, 10)):
        a = UG-SUS['ub']-sl; Ml = F*max(side, drag+math.tan(math.radians(TILT)))*a; Mb = F*(FY-yb)+side*F*(BAR['z']-ZG-sl); Tq = drag*F*(BAR['z']-ZG-sl); Mh = drag*F*(FY-yb); s1 = Ml*7/I(14, 12); s2 = math.hypot(Mb, Mh)*10/I(20, 18); t2 = Tq*10/(2*I(20, 18)); eq = s2/2+math.hypot(s2/2, t2)
        o[nm] = dict(발힘N=round(F), 다리관MPa=round(s1), 다리관안전율=round(200/s1, 2) if s1 > 1 else 99, 가로대MPa=round(eq), 가로대안전율=round(200/eq, 2), 가로대비틀림MPa=round(t2, 1), 접착전단MPa=round(math.hypot(Tq/10, 1.5*F*(math.hypot(side, drag))*(BAR['z']-ZG-sl)/SOK['L'])/(math.pi*20*SOK['L']), 2))
    return o
def suscurve(mug=MUG, mus=.2, ring=8., n=51):
    """땅에서 본 발 하나: 눌린 높이 mm -> (누를 때 힘 N, 펴질 때 힘 N). mug = 땅 마찰 (앞뒤·옆으로 끌리고 있을 때), mus = 관 ↔ PLA 마찰, ring = O링 마찰 N (모두 추정)."""
    c, s_ = CT, math.sin(math.radians(TILT)); s = np.linspace(0, SUS['st'], n); a = UG-SUS['ub']-s; L = SUS['ub']-(UT-TUB['L'])+s; b = 1+2*a/L; Fa = SPR['k']*(SPR['L0']-SPR['L']+s); up = c-mug*s_-mus*(s_+mug*c)*b; dn = c+mug*s_+mus*abs(s_-mug*c)*b
    return s*c, (Fa+ring)/np.maximum(up, .02), np.maximum(Fa-ring, 0)/dn, float(up.min())
def tip(xcg, zcg):      # 넘어짐 각
    h = zcg-ZG; xf, xr = LEG['front']['foot'], LEG['rear']['foot']; w = (xr-xcg, xcg-xf); e = RUB['D']/2-1.5 if ROD else 0.; return dict(옆=round(math.degrees(math.atan((FY+e)/h)), 1), 앞=round(math.degrees(math.atan((w[1]+e)/h)), 1), 뒤=round(math.degrees(math.atan((w[0]+e)/h)), 1))      # e: 넓은 발은 닿는 끝을 축으로 넘어감 (예전 발은 발 가운데로 셈)
def payload():
    """짐 무게별 무게중심·추력·호버. x = 코끝 0 (페이지 x + 63.75)."""
    import cg_v3 as C, cg_2m as C2, contextlib, io; N = C2.N; J = json.loads((C.ROOT/'results_2m/cg_2m.json').read_text(encoding='utf8')); it = J['items']; AFT, FWD = 309.2-16.32, 261.; R = {}; W0, x0 = C.tot(it); C.hover.__defaults__ = (22.2, 24.0, M.TRIM['Ah']*.8, .95)
    a, b = ENV['top'][:2]
    for m_ in (0, 200, 300, 320):
        m = m_+(MNT if m_ else 0)
        r = {}
        for n, x in (('앞 끝', a), ('가운데', (a+b)/2), ('뒤 끝', b)):
            q = it+([dict(n='짐', m=m, x=x-N, src='계산')] if m else []); W, cg = C.tot(q); xs, _ = C.mc(q); h = C.hover(W, cg, -131, 664); r[n] = dict(CG=round(cg, 1), CG95=xs[2], 뒤한계까지95=round(AFT-xs[2], 1), 앞한계까지=round(cg-FWD, 1), 호버분=h['분'], A=h['전체A'])
        R[f'{m_} g'] = dict(짐판까지g=round(m, 1), 전체g=round(W, 1), 추력무게100=round(4*4644/W, 2), 추력무게80=round(4*3276/W, 2), 자리=r, 안쪽스파_3_8g_MPa=round(189*(1+1.35*m/W0)*W0/6707.9), 당길수있는g=round(3.8*200/(189*(1+1.35*m/W0)*W0/6707.9), 1))
        if m:      # 짐 가운데가 갈 수 있는 앞뒤 (무게중심만 보면)
            rear = ((W0+m)*AFT-(W0+m)*(C.mc(it)[0][2]-x0)-W0*x0)/m; fr = ((W0+m)*FWD-W0*x0)/m; R[f'{m_} g']['무게중심만_보면_앞뒤범위_페이지x'] = [round(fr+N), round(rear+N)]
    mx = 4*3276/1.8-W0; return dict(기준='뒤 = 95 % 무게중심이 중립점 - 8 % 시위 (292.9) 앞 / 앞 = 261 (25 % 시위, 예전 목표) / 추력무게 80 % 에서 1.8', 경우=R, 추력으로_최대짐g=round(mx-MNT), 추력으로_최대짐_뜻=f'순수한 짐 무게 (짐판 34 + 나사·인서트 = {MNT:.0f} g 은 이미 뺌). 안내 값 300 g (해석은 320 g 으로)', 짐자리_가운데_페이지x=(a+b)/2, 무게중심_페이지x=round(x0+N, 1))
def main():
    import cg_v3 as C; J = json.loads((C.ROOT/'results_2m/cg_2m.json').read_text(encoding='utf8')); W, x = C.tot(J['items']); m = W/1e3
    R = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 가정=__doc__, 무게kg=round(m, 3), 강도=strength(m), 강도_짐320g=strength(m+.354), 서스펜션_발하나={f'땅마찰 {a}, 관마찰 {b}': dict(처음N=round(float(v[1][0])), 끝N=round(float(v[1][-1])), 안걸림여유=round(v[3], 2)) for a, b in ((0, .2), (.4, .2), (.7, .2), (.7, .25)) for v in [suscurve(a, b)]}, 짐=payload(), 넘어짐각도=tip(x-63.75, 57.6), 넘어짐각도_짐320g=tip((W*(x-63.75)+354*202.5)/(W+354), (W*57.6-354*50)/(W+354)), 빈자리=dict(받침사이=FREE, 짐들어갈자리=ENV))
    print(json.dumps(R, ensure_ascii=False, indent=1))
    if len(sys.argv) > 1: pathlib.Path(sys.argv[1]).write_text(json.dumps(R, ensure_ascii=False, indent=1), encoding='utf8')
if __name__ == '__main__': main()
