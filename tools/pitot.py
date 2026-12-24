"""12-19 피토관 (오른쪽 날개만): Matek ASPD-4525 키트. 날개에서 팔 것, 꽂이 (위·아래 반쪽), 칸 덮개, 보기용 모양.
키트 도면에 치수가 없음 -> 크기는 제조사 사진에서 잰 추정 (GH-4P 커넥터 폭 8.25 mm 기준, 오차 10~20 %). 그래서 관을 잡는 부분은 따로 뽑아 바꿀 수 있는 꽂이로 함."""
import math, numpy as np, manifold3d as m3, make_v3 as M
PT = dict(y=645.0, z=74.0, tube=4.0, expo=60.0, hole=17.0,      # 자리 / 관 지름 · 검은 몸통 앞 길이 · 끝에서 정압 구멍 (사진 추정)
          body=(16.0, 15.0, 8.0),                               # 검은 몸통 + 귀 + 옆 꼭지가 들어갈 빈 자리: x 길이, y 폭, z 높이
          xf=106.0, xw=124.0, xr=153.5,                               # 꽂이 앞 끝 / 날개 앞전 앞 굵은 부분 시작 / 뒤 끝
          hy=9.5, hz=6.0, gap=0.15, lug=(14.0, 163.0, 158.0, 11.0))     # 꽂이 네모 반폭·반높이, 날개 틈 / 바깥쪽 귀: 끝 y, 끝 x, 나사 x, 나사 y
BAY = dict(x0=153.0, x1=174.0, y0=598.0, y1=661.0, z1=79.5, z2=82.5, board=(17.5, 18.0, 10.5))      # 천장은 앞 79.5 -> 뒤 82.5 (날개 윗면 따라). 센서 칸 (밑으로 열림). 보드 크기는 사진 추정 + 여유
LIP, LIPY, TH, COV = 3.0, 6.0, 1.8, 0.2                                                    # 덮개 턱 폭 x / y, 덮개 두께, 둘레 틈
CH = dict(a=(235.5, 418.0, 74.35), b=(198.0, 602.5, 69.2), d=6.5, slot=(599.0, 606.0, 66.1, 69.3))      # 4가닥 선 길: 신호 길 끝 -> 센서 칸 뒤 -> 바깥 스파 밑 -> 칸
def scr(): return [(x, y) for y in (BAY['y0']-LIPY/2, BAY['y1']+LIPY/2) for x in (BAY['x0']+4, BAY['x1']-4)]
def slab(raw, g, th): r = M.box(BAY['x0']-LIP-g, BAY['x1']+LIP+g, BAY['y0']-LIPY-g, BAY['y1']+LIPY+g, 40, 80); return (raw ^ r)-raw.translate([0, 0, th])
def axis_cyl(x0, x1, d, dz=0): return M.cyl((x0, PT['y'], PT['z']+dz), (x1, PT['y'], PT['z']+dz), d)
def cuts(raw):
    y, z, g = PT['y'], PT['z'], PT['gap']; B = BAY
    sock = M.box(130, B['x0']+2, y-PT['hy']-g, y+PT['lug'][0]+g, z-PT['hz']-g, z+PT['hz']+g)
    bay = m3.Manifold.hull_points([(a, v, c) for v in (B['y0'], B['y1']) for a, c in ((B['x0'], 40), (B['x1'], 40), (B['x0'], B['z1']), (B['x0']+6, B['z2']), (B['x1'], B['z2']))])
    ch = M.cyl(CH['a'], CH['b'], CH['d'])+m3.Manifold.sphere(CH['d']/2, 48).translate(list(CH['b'])); sl = M.box(B['x1']-1, CH['b'][0], *CH['slot'])
    h = [M.cyl((x, v, 50), (x, v, 72), 1.7) for x, v in scr()]
    g_ = COV; rec = M.box(B['x0']-LIP-g_, B['x1']+LIP+g_, B['y0']-LIPY-g_, B['y1']+LIPY+g_, 40, 78)-raw.translate([0, 0, TH+.1]); rec = max(rec.decompose(), key=lambda q: q.volume())      # 겉면보다 1.9 mm 안쪽까지, 밑은 다 비움
    return M.add(sock, bay, ch, sl, rec, *h)
def holder():      # 꽂이: 축 높이에서 위·아래로 갈라 뽑음 (가른 면이 바닥 → 홈이 위로 열림)
    y, z = PT['y'], PT['z']; hy, hz = PT['hy'], PT['hz']; bx, by, bz = PT['body']
    sq = lambda x, a, b, c: [(x, y+s*q, z+t*r) for s in (-1, 1) for t in (-1, 1) for q, r in ((a, b-c), (a-c, b))]
    o = m3.Manifold.hull_points(sq(PT['xf'], 4.5, 4.5, 2)+sq(PT['xw'], hy+.0, hz, 2))+m3.Manifold.hull_points(sq(PT['xw'], hy, hz, .01)+sq(PT['xr'], hy, hz, .01))
    l1, lx, sx, sy = PT['lug']; o += M.box(142, lx, y+hy-1.5, y+l1, z-4, z+hz)       # 바깥쪽 귀: 덮개를 지나온 M2 나사 하나가 두 반쪽과 날개를 묶음
    o -= M.add(axis_cyl(90, PT['xw'], PT['tube']+.3), M.box(PT['xw']-1.5, PT['xw']-1.5+bx, y-by/2, y+by/2, z-bz/2, z+bz/2), M.box(PT['xw']-2+bx, 170, y-by/2, y+by/2, z-4, z+4), M.cyl((sx, y+sy, z-20), (sx, y+sy, z+20), 1.7))
    return tuple(max(q.decompose(), key=lambda v: v.volume()) for q in (o ^ M.box(0, 300, 0, 900, z, 200), o ^ M.box(0, 300, 0, 900, 0, z)))
def cover(raw):
    y, l, g = PT['y'], PT['lug'], .3; c = slab(raw, 0, TH); c -= M.box(BAY['x0']+8, BAY['x1']+LIP+1, *CH['slot'])      # 12-24: 센서 선 4가닥이 넘어가는 얕은 홈 (바깥 스파가 굵어져 선 길을 1 mm 내림)
    c -= M.add(M.box(100, PT['xr']+g, y-PT['hy']-g, y+l[0]+g, 0, 100), *[M.cyl((x, v, 40), (x, v, 80), 2.3) for x, v in scr()+[(l[2], y+l[3])]], M.cyl((BAY['x1']-3, y-4, 40), (BAY['x1']-3, y-4, 80), 1.6)); return max(c.decompose(), key=lambda q: q.volume())      # 마지막 = 물 빠짐 Ø1.6
def kit():      # 보기·겹침 검사용: (이름, 모양)
    import make_boom_mounts as BM; y, z = PT['y'], PT['z']; bx, by, bz = PT['body']; x0 = PT['xw']-1.2; L, W, H = BAY['board']; xb, yb = BAY['x1']-.5-L, BAY['y0']+8.5; tip = x0-PT['expo']
    pit = M.add(axis_cyl(tip+4, x0+1, PT['tube']), M.man(__import__('trimesh').creation.cone(PT['tube']/2, 4, sections=48)).rotate([0, -90, 0]).translate([tip+4, y, z]), M.box(x0, x0+14.5, y-3, y+3, z-3, z+3), M.box(x0+3, x0+9, y+2, y+7, z-1, z+1), BM.bead([(x0+9, y-2, z), (x0+16, y-5, z)], 3), axis_cyl(x0+14, x0+20, 2.5))
    zb = 69.3; bd = M.box(xb, xb+L, yb, yb+W, zb, zb+H)+M.add(*[M.cyl((a, yb+W-1, c), (a, yb+W+7, c), 2.5) for a, c in ((162.5, zb+4), (168.5, zb+7))])
    t = [BM.bead([(x0+21, y, z), (154, y, z+.5), (163, y-1.5, z+1.5), (167, y-5, z+2), (168.5, y-9, zb+7), (168.5, yb+W+8, zb+7)], 4), BM.bead([(x0+17.5, y-5.2, z), (152, y-5.2, z), (158, y-7, z), (161.5, y-10.5, zb+4), (162.5, yb+W+8, zb+4)], 4)]
    return [('피토관 (Matek ASPD-4525 키트)', pit, 'motor'), ('대기속도 센서 보드 4525', bd, 'motor'), ('피토 실리콘 튜브 2', M.add(*t), 'wire'), ('대기속도 센서 선 4가닥 (I2C)', BM.bead(lead(), 3), 'wire')]
def lead(): a, b = CH['a'], CH['b']; return [(130, -0, 64), (150, 30, 58), (200, 40, 44), (221, 40, 48), (221, 40, 71.5), (221, 43, 75.5), (221, 68, 75.5), (235.5, 73, 74.35), (235.5, 414, 74.35), tuple(a), tuple(b), (b[0]-3, b[1], 67.7), (172, b[1], 67.7)]      # 12-20: 몸통 옆벽 구멍 대신 뿌리 커넥터 (x 221, z 75.5) 를 지나 신호 길 (y 70~)
def run_mm(): q = np.array(lead(), float); return float(np.linalg.norm(np.diff(q, axis=0), axis=1).sum())
def tip_x(): return PT['xw']-1.2-PT['expo']
