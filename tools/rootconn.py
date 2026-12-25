"""12-19 날개 뿌리 자동 커넥터 (사용자: 날개를 밀어 끼우면 선도 같이 꽂히게). 오른쪽 기준, 왼쪽은 거울. 페이지 mm.
커넥터 = JX-9 (VTOL MPX 9+2): 전원 2 + 신호 9. 치수 = 판매 글 그림 (Amazon B0BL71JPNX 4번째 그림, https://m.media-amazon.com/images/I/51fydsN2FNL._SL1000_.jpg).
  적힌 값: 날개판 폭 30, 수 겉 23 x 깊이 11.3 (핀 끝까지 17.8), 암 코 21 x 8.0 + 판 2.5 (핀 끝까지 14.5), 전원 간격 15 (Ø3.5), 신호 2.54 간격 Ø0.7.
  그림에서 비율로 잰 값 (가정 ±0.3): 판 높이 11.0, 수 판 두께 2.65, 암 코 높이 8.7, 옆 홈 폭 3.3 깊이 3.0.
몸통 = 암 (소켓, 배터리 쪽이라 살아 있는 접점이 숨음). 날개 = 수 (핀, 통 안). 둘 다 바꿀 수 있는 꽂이에 듦 -> 다른 커넥터면 꽂이만 다시."""
import sys, pathlib, numpy as np, manifold3d as m3
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M
CX, CZ = 221.0, 75.5               # 커넥터 가운데
WIN, WOUT, WROOT = 49.5, 52.5, 52.7        # 몸통 옆벽 안면 / 겉면 / 날개 뿌리 면 (이 자리 벽은 곧은 평면)
FLW, FLH = 30.0, 11.0
FEM = dict(nose=(21.0, 8.7, 8.0), fl=2.5, tail=4.0); MAL = dict(shroud=(23.0, 11.0, 8.65), fl=2.65, tail=6.5, wall=.9)
F = WIN                            # 암 판 앞면 = 벽 안면
GAPY = 0.3                         # 다 끼웠을 때 수 통 앞 ~ 암 판 (커넥터가 날개 힘을 안 받게)
MY = F+GAPY                        # 수 통 앞면 y
FLOAT = 0.5                        # 날개 쪽 커넥터가 노는 양 (±)
HW, HH = 22.0, 8.2                 # 꽂이 반폭, 반높이
PS, CS = 19.0, 13.9                # 꽂이 나사 / 커넥터 나사 x (가운데에서)
TB, TW_ = 5.0, 4.0                 # 몸통 꽂이 / 날개 꽂이 두께
b = lambda hx, hz, y0, y1, x=CX: M.box(x-hx, x+hx, y0, y1, CZ-hz, CZ+hz)
cy = lambda dx, y0, y1, d: M.cyl((CX+dx, y0, CZ), (CX+dx, y1, CZ), d)
def add(*a): return M.add(*a)
FB = MY+MAL['shroud'][2]           # 수 판 앞면 = 날개 꽂이 뒷면 = 날개 주머니 턱
def old_holes(): return M.box(195, 249, 49, 100, 66, 85)      # 예전 XT60·6핀 구멍이 있던 자리 (음수에서 지움)
NEWWIN = __import__('os').environ.get('VTOL_WIN') == '1'      # 12-25 밤 견줌: 창 26 x 14.2, 아래 모서리 반지름 6.5, 위 3.2
def body_cut():
    wx, wz = MAL['shroud'][0]/2+FLOAT+.2, MAL['shroud'][1]/2+FLOAT+.2
    wx = 13. if NEWWIN else wx
    rr = lambda e, y0, y1: [M.cyl((CX+sx*(wx-R), y0, CZ+z), (CX+sx*(wx-R), y1, CZ+z), 2*(R+e)) for sx in (-1, 1) for R, z in (((6.5, -.5), (3.2, 4.)) if NEWWIN else ((3., -wz+3.), (2., wz+1-2.)))]
    k = [M.hull(*rr(0, 40, 60)), M.hull(*rr(0, WOUT-.8, WOUT-.79), *rr(.8, WOUT, WOUT+.01))]      # 12-25 밤: 네모 구석에 옆벽 힘이 몰림 (x 233, z 69) → 아래 구석 반지름 3 (수 커넥터 아래 구석이 3 mm 깎여 있어 ±0.5 놀아도 안 닿음), 위 구석 2 (창을 위로 1 mm 넓힘)
    for s in (-1, 1): k += [cy(s*PS, 40, 60, 2.8), M.hull(cy(s*PS, WOUT-1.5, WOUT-1.49, 2.8), cy(s*PS, WOUT-.2, WOUT+1, 5.2))]      # M2.5 접시머리, 머리는 겉면 아래로
    return add(*k)
def wing_cut():
    k = [b(HW+.3, HH+.1, 40, FB), b(FLW/2+FLOAT+.3, FLH/2+FLOAT+.3, FB-1, 78)]
    k.append(M.box(CX+10, 240.5, 69.5, 82, 69.9, 78.8))        # 신호 길 (x 235.5) 쪽으로
    k += [cy(s*CS, FB-1, FB+MAL['fl']+3.2, 5.4) for s in (-1, 1)]      # 12-20: 수 판 뒤 M2 잠금너트 자리 (너트 4.6 대각 + 틈)
    return add(*k, *[cy(s*PS, FB-1, FB+9, 2.1) for s in (-1, 1)])        # 꽂이 나사 M2.5x10 (Ø2.1 에 바로 틀어 넣음)
def holder_body():       # 벽 안쪽. 접시머리 M2.5x8 을 겉에서 조임. 암 판을 벽과 사이에 가둠
    o = b(HW, HH, WIN-TB, WIN)-add(b(FLW/2+.15, FLH/2+.15, WIN-FEM['fl']-.1, WIN+1), b(11.5, 4.9, 30, 60))
    o -= add(*[M.box(*sorted((CX+sx*(HW-1.2), CX+sx*(HW+1))), 30, 60, *sorted((CZ+sz*3.3, CZ+sz*(HH+1)))) for sx in (-1, 1) for sz in (-1, 1)])      # 12-26 네 귀를 1.2 덜어냄 (좌우·위아래 같게): 뒤 뚜껑 앞쪽 나사 (247.2, 43) 인서트 옆 살을 0.7 → 1.9 로
    return o-add(*[cy(s*PS, 30, 60, 2.1) for s in (-1, 1)])
def holder_wing():       # 날개 주머니 앞. 수 커넥터는 뒤에서 M2 나사 + 잠금너트로 헐겁게 (±0.5 놂)
    wx, wz = MAL['shroud'][0]/2+FLOAT-.1, MAL['shroud'][1]/2+FLOAT
    o = b(HW, HH-.1, FB-TW_, FB)-add(b(wx, wz, 30, 70), *[cy(s*CS, 30, 70, 2.2) for s in (-1, 1)], *[cy(s*CS, 30, FB-TW_+1.4, 4.2) for s in (-1, 1)], *[cy(s*PS, 30, 70, 2.8) for s in (-1, 1)], *[cy(s*PS, 30, FB-TW_+1.8, 5.2) for s in (-1, 1)])
    return o
def _d(w, h, y0, y1):     # 아래 두 모서리를 깎은 모양 (거꾸로 못 끼움)
    c = 3.0; return M.prism_y([(CX-w/2, CZ+h/2), (CX+w/2, CZ+h/2), (CX+w/2, CZ-h/2+c), (CX+w/2-c, CZ-h/2), (CX-w/2+c, CZ-h/2), (CX-w/2, CZ-h/2+c)], y0, y1)
def _fl(y0, y1): return b(FLW/2, FLH/2, y0, y1)-add(*[b(1.5, 1.65, y0-1, y1+1, CX+s*13.5) for s in (-1, 1)])
def female(dy=0):
    w, h, d = FEM['nose']; o = add(_d(w, h, F-.01, F+d), _fl(F-FEM['fl'], F), *[cy(s*7.5, F-FEM['fl']-3, F, 4.4) for s in (-1, 1)], b(3.2, 3.2, F-FEM['fl']-FEM['tail'], F-.5))
    return o-add(*[cy(s*7.5, F+.5, F+20, 3.7) for s in (-1, 1)], *[M.cyl((CX+i*2.54, F+.5, CZ+j*2.54), (CX+i*2.54, F+20, CZ+j*2.54), .9) for i in (-1, 0, 1) for j in (-1, 0, 1)])
def male():
    w, h, d = MAL['shroud']; t = MAL['wall']; o = _d(w, h, MY, MY+d)-_d(w-2*t, h-2*t, MY-1, MY+d-.2)
    return add(o, _fl(MY+d, MY+d+MAL['fl']), *[cy(s*7.5, MY+1.2, MY+d+MAL['fl']+3.5, 3.5) for s in (-1, 1)], b(3.2, 3.2, MY+d, MY+d+MAL['fl']+MAL['tail']), *[M.cyl((CX+i*2.54, MY+1.9, CZ+j*2.54), (CX+i*2.54, MY+d+1, CZ+j*2.54), .7) for i in (-1, 0, 1) for j in (-1, 0, 1)])
CONTACT = F+FEM['nose'][2]-(MY+1.2)          # 다 끼웠을 때 전원 핀이 들어간 길이 = 닿기 시작하는 날개 틈
