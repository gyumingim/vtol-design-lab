"""12-23 2 m VTOL 보관통 (PLA). python tools/storage_case.py [--no-slice]
입력: results_2m/storage_parts.json (부품 상자·무게·깨지기 쉬운 곳), tools/storage_items.py (날개 묶음·몸통 묶음·V 판 실제 도형), 다리 STL (make_v3.OUT 07_, 08_).
방식 C = 틀 겸 격자 벽 (막힌 판 없이 마름모 격자 리브 8 mm) + 부품별 받침 (실제 도형 아래 면을 따라 깎음) + 찍찍이 끈 (격자 구멍으로 감음).
비교: A 막힌 껍데기 (같은 격자 + 겉판 0.8 mm), B 틀만 (모서리 각관 12 개 + 받침, 벽·뚜껑 없음), C 격자 벽.
출력: Desktop/출력_STL_보관통 (STL, 3mf, 읽어보기.txt), results_2m/storage_case.json, v3_3d/storage.glb + storage.json (3D 보기).
좌표 = 통 바깥 모서리 (0,0,0), x 길이 1080 (12-24: 몸통 묶음이 새 앞 모터로 1046.8 이 되어 1050 에서 늘림) (날개 길이 방향), y 폭 735 (0 = 경첩 쪽 날개 칸, 735 = 걸쇠 쪽 몸통 칸), z 높이 251."""
import sys, os, json, math, pathlib, datetime, time, zipfile, re
import numpy as np, trimesh, manifold3d as m3
from shapely.geometry import Polygon, MultiPolygon, box as sbox, Point
from shapely.ops import unary_union
from shapely import affinity
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M, storage_items as SI
ROOT = pathlib.Path(__file__).resolve().parent.parent
DESK = pathlib.Path(os.path.expanduser('~'))/'Desktop'; OUTD = DESK/'출력_STL_보관통'
V3D = pathlib.Path(os.environ.get('VTOL_3D', ROOT/'v3_3d'))
RHO = 1.24e-3                      # PLA g/mm3
L, W, H = 1080.0, 735.0, 251.0     # 바깥
DEP, RIB, CELL, BORD = 8.0, 1.0, 65.0, 1.6      # 판 두께 (격자 깊이), 리브 폭, 마름모 칸, 테두리
ZB, ZL = DEP, H-DEP                # 바닥 윗면, 뚜껑 아랫면
YD = 510.0                         # 칸막이 (날개 칸 | 몸통 칸) y 510~518
ZS = 107.0                         # 선반 아랫면 (선반 107~113)
INS_D, INS_L, THRU, CB_D, CB_L = 4.0, 6.5, 3.4, 6.4, 3.5     # 인서트 구멍 (M3 열 인서트 Ø4 x 5.7), 통과 구멍, 머리 자리
GAP = 1.5                          # 받침과 부품 사이 (펠트 1 mm 붙일 자리)
TAB = dict(neck=8.0, tip=12.0, len=6.0, cl=0.15)

# ---------------- 2D -> 3D
def cs(poly):
    g = poly.geoms if isinstance(poly, MultiPolygon) else [poly]; r = []
    for q in g:
        if q.is_empty: continue
        r.append(np.array(q.exterior.coords)[:-1]); r += [np.array(i.coords)[:-1] for i in q.interiors]
    return m3.CrossSection(r, m3.FillRule.EvenOdd)
def ext(poly, h): return m3.Manifold.extrude(cs(poly), h)
def frame(O, U, V): U, V = np.array(U, float), np.array(V, float); return np.array(O, float), U, V, np.cross(U, V)
def mat(O, U, V, N): return np.c_[U, V, N, O]          # 3x4: 로컬 (u, v, n) -> 세상
def cylz(x, y, z0, z1, d): return M.cyl((x, y, z0), (x, y, z1), d)

# ---------------- 격자 판 (타일)
class Panel:
    def __init__(s, name, O, U, V, Wp, Hp, nu, nv, grp, glue=True):
        s.name, s.Wp, s.Hp, s.nu, s.nv, s.grp, s.glue = name, Wp, Hp, nu, nv, grp, glue; s.O, s.U, s.V, s.N = frame(O, U, V); s.F = []
    def uv(s, p): d = np.array(p, float)-s.O; return float(d@s.U), float(d@s.V)
    def add(s, kind, p, **k): u, v = s.uv(p); s.F.append(dict(kind=kind, u=u, v=v, **k))
    def world(s, u, v, n): return s.O+u*s.U+v*s.V+n*s.N
def diamond_holes(Wp, Hp):
    a = (CELL-RIB)/2; out = []; R = int(max(Wp, Hp)/CELL*1.5)+3
    for i in range(-R, R+1):
        for j in range(-R, R+1):
            q = affinity.rotate(sbox(i*CELL-a, j*CELL-a, i*CELL+a, j*CELL+a), 45, origin=(0, 0))
            q = affinity.translate(q, CELL/2, CELL/2); b = q.bounds
            if b[2] < -1 or b[0] > Wp+1 or b[3] < -1 or b[1] > Hp+1: continue
            out.append(q)
    return out
def tabpoly(edge_u, vt, sgn, grow=0.0):     # u 쪽 이음 (edge_u 에서 sgn 방향으로 튀어나옴)
    n, t, l = TAB['neck']/2+grow, TAB['tip']/2+grow, TAB['len']+grow
    return Polygon([(edge_u-sgn*grow, vt-n), (edge_u+sgn*l, vt-t), (edge_u+sgn*l, vt+t), (edge_u-sgn*grow, vt+n)])
def tiles(P):
    """판 하나를 타일로. 돌려주는 것: [(이름, 출력 자세 manifold, 세상 변환 3x4, 정보)]"""
    us = np.linspace(0, P.Wp, P.nu+1); vs = np.linspace(0, P.Hp, P.nv+1); holes = diamond_holes(P.Wp, P.Hp); out = []
    for i in range(P.nu):
        for j in range(P.nv):
            u0, u1, v0, v1 = us[i], us[i+1], vs[j], vs[j+1]; tw, th = u1-u0, v1-v0
            R = sbox(0, 0, tw, th); inner = R.buffer(-BORD, join_style=2)
            hs = [affinity.translate(q, -u0, -v0).intersection(inner) for q in holes]; hs = [q for q in hs if not q.is_empty and q.area > 80]
            solid = R.difference(unary_union(hs)); add = []; cut2 = []; cut3 = []
            # 이음 (접착 도브테일): +u / +v 쪽 = 수, -u / -v 쪽 = 암
            tv = [th*.25, th*.75] if th > 100 else [th*.5]; tu = [tw*.25, tw*.75] if tw > 100 else [tw*.5]
            if i < P.nu-1:
                for vt in tv: add += [sbox(tw-8, vt-8, tw, vt+8), tabpoly(tw, vt, 1)]
            if i > 0:
                for vt in tv: add.append(sbox(0, vt-9, 11, vt+9)); cut2.append(tabpoly(0, vt, 1, TAB['cl']))
            if j < P.nv-1:
                for ut in tu: add += [sbox(ut-8, th-8, ut+8, th), Polygon([(y, x) for x, y in tabpoly(th, ut, 1).exterior.coords])]
            if j > 0:
                for ut in tu: add.append(sbox(ut-9, 0, ut+9, 11)); cut2.append(Polygon([(y, x) for x, y in tabpoly(0, ut, 1, TAB['cl']).exterior.coords]))
            for f in P.F:
                u, v = f['u']-u0, f['v']-v0
                if not (-0.01 <= u <= tw+0.01 and -0.01 <= v <= th+0.01): continue
                k = f['kind']
                if k in ('thru', 'ins_n'):
                    add.append(Point(u, v).buffer(5.5, 24).intersection(R))
                    if k == 'thru': cut2.append(Point(u, v).buffer(THRU/2, 16)); cut3.append(cylz(u, v, -1, CB_L, CB_D))
                    else: cut3.append(cylz(u, v, -1, INS_L, INS_D))
                elif k == 'ins_edge':
                    du, dv = (1, 0) if u < .5 else (-1, 0) if u > tw-.5 else (0, 1) if v < .5 else (0, -1)
                    a = np.array([u, v]); d = np.array([du, dv]); e = np.array([-dv, du])
                    add.append(Polygon([a-7*e, a+7*e, a+7*e+14*d, a-7*e+14*d]))
                    cut3.append(M.cyl((u-du*1, v-dv*1, DEP/2), (u+du*9, v+dv*9, DEP/2), INS_D))
                elif k == 'pad': add.append(sbox(u-f['w']/2, v-f['h']/2, u+f['w']/2, v+f['h']/2).intersection(R))
            for f in P.F:      # 12-24 나사 자리 (원판) 가 격자 칸 한가운데에 뜨면 리브까지 45도 다리로 이음 (예전엔 떨어진 섬 22개)
                u, v = f['u']-u0, f['v']-v0
                if f['kind'] in ('thru', 'ins_n') and -0.01 <= u <= tw+0.01 and -0.01 <= v <= th+0.01:
                    dk = Point(u, v).buffer(5.5, 24).intersection(R)
                    if dk.intersection(solid).area < .5*dk.area: add.append(affinity.rotate(sbox(u-CELL*.75, v-3, u+CELL*.75, v+3), 45, origin=(u, v)).intersection(R))
            shp = unary_union([solid, *add])
            if cut2: shp = shp.difference(unary_union(cut2))
            m = ext(shp, DEP)
            if cut3: m = m-M.add(*cut3)
            assert len(m.decompose()) == 1, f'{P.name} {i+1}-{j+1}: 떨어진 조각 {len(m.decompose())}'
            T = mat(P.O+u0*P.U+v0*P.V, P.U, P.V, P.N)
            nm = f'{P.name}_{i+1}{"" if P.nv == 1 else "-"+str(j+1)}'
            out.append((nm, m, T, dict(grp=P.grp, size=[round(tw, 1), round(th, 1), DEP], area=tw*th)))
    return out

# ---------------- 부품 놓기
def place(m, R=np.eye(3), t=(0, 0, 0)): return m.transform(np.c_[R, t])
def swap_xy(m):     # z 축으로 -90도 돌림: 통 x = 날개 y, 통 y = -날개 x (거울 아님)
    return m.transform(np.array([[0, 1., 0, 0], [-1., 0, 0, 0], [0, 0, 1., 0]]))
def build_items():
    S = SI.load(); it = {}
    w1 = swap_xy(S['wingR']); b = w1.bounding_box()      # 통 x = 날개 y, 통 y = 날개 x
    it['wing1'] = w1.translate([DEP+17.5-b[0], DEP+6-b[1], ZB+8-b[2]])
    w2 = swap_xy(S['wingL']); b2 = w2.bounding_box()     # 왼쪽 날개: 그대로 옮김 (뿌리가 반대 끝) -> 앞전이 같은 y
    it['_w2base'] = w2.translate([L-DEP-17.5-b2[3], DEP+6-b[1], ZB+8-b[2]])
    body = S['body']; bb = body.bounding_box(); it['body'] = body.translate([DEP+8.6-bb[0], 662-0.5*(bb[1]+bb[4]), ZB+4-bb[2]])
    vp = S['vpanel']; vb = vp.bounding_box()      # 판 자리 u (x), v (y 두께), w (z 길이) -> 통 x = w, y = u, z = v
    vp = vp.transform(np.array([[0, 0, 1., 0], [1., 0, 0, 0], [0, 1., 0, 0]])); vb = vp.bounding_box()
    it['_vp'] = vp.translate([-vb[0], -vb[1], -vb[2]])
    for k in ('legF', 'legR'): it[k] = S[k]      # 12-24 다리 ⊓ 틀 (눕힘)
    return it

# ---------------- 받침 (실제 도형 아래 면 따라)
def envelope(meshes, x0, x1, ys):
    """x0~x1 (받침 두께) 에서 y 마다 부품의 가장 낮은 z / 가장 높은 z. 없는 곳은 nan."""
    lo = np.full(len(ys), np.nan); hi = np.full(len(ys), np.nan)
    for m in meshes:
        t = M.tm(m)
        for x in np.linspace(x0-0.3, x1+0.3, 5):
            org = np.c_[np.full(len(ys), x), ys, np.full(len(ys), -100.0)]
            for sgn, arr, z in ((1, lo, -100.0), (-1, hi, 500.0)):
                org[:, 2] = z; loc, idx, _ = t.ray.intersects_location(org, np.tile([0, 0, sgn], (len(ys), 1)), multiple_hits=False)
                for p, k in zip(loc, idx):
                    if sgn > 0: arr[k] = p[2] if np.isnan(arr[k]) else min(arr[k], p[2])
                    else: arr[k] = p[2] if np.isnan(arr[k]) else max(arr[k], p[2])
    return lo, hi
def lowf(a): return np.min([a[np.clip(np.arange(len(a))+k, 0, len(a)-1)] for k in (-2, -1, 0, 1, 2)], 0)      # 12-24 옆으로도 2 mm 여유 (전엔 위아래 틈만 있어 비탈·에일러론 틈에서 0.07 mm)
def fillnan(a):
    a = a.copy(); ok = ~np.isnan(a)
    if not ok.any(): return a
    idx = np.arange(len(a)); a[~ok] = np.interp(idx[~ok], idx[ok], a[ok]); return a
def prof_to_x(poly, x0, T):      # (y,z) 단면 -> x0~x0+T 로 늘인 세상 도형, 출력 자세 (단면이 바닥) 도 같이
    m = ext(poly, T)               # 로컬 (y, z, x)
    Tm = np.array([[0, 0, 1., x0], [1., 0, 0, 0], [0, 1., 0, 0]])
    return m, Tm
def arch(name, lower, upper, x0, floor, ylo, yhi, T=10.0, post=8.0, cl=2.0, thick_lo=10.0, thick_up=8.0, lift_peg=5.0):
    """받침 문 (다리 2 + 아래 받침 띠) + 떼는 위 받침대. lower / upper = 아래·위 부품. 반환: [(이름, 단면, x0, T, 그룹)], 정보"""
    ys = np.arange(ylo, yhi+0.01, 1.0)
    lo1, hi1 = envelope([lower], x0, x0+T, ys); lo2, hi2 = envelope([upper], x0, x0+T, ys)
    have = ~np.isnan(lo1) | ~np.isnan(lo2); c0, c1 = ys[have].min(), ys[have].max()
    pa, pb = c0-cl-post, c1+cl+post
    yy = np.arange(c0-cl, c1+cl+0.01, 1.0); i0 = int(round(yy[0]-ylo)); n = len(yy)
    l1 = lowf(fillnan(lo1[i0:i0+n]))-GAP; h1 = np.nanmax(hi1); l2 = lowf(fillnan(lo2[i0:i0+n]))-GAP
    zbar = float(l2.min()-thick_up)
    band = Polygon([(yy[0], 0), *[(y, z) for y, z in zip(yy, l1)], (yy[-1], 0)]).intersection(sbox(yy[0]-1, -1e3, yy[-1]+1, 1e4))
    lowb = Polygon([*[(y, z) for y, z in zip(yy, l1)], *[(y, z-thick_lo) for y, z in zip(yy[::-1], l1[::-1])]])
    posts = [sbox(pa, floor, pa+post, zbar), sbox(pb-post, floor, pb, zbar), sbox(pa, floor, pa+post+8, floor+4), sbox(pb-post-8, floor, pb, floor+4)]
    pegs = [sbox(pa+post/2-2.5, zbar-0.01, pa+post/2+2.5, zbar+lift_peg), sbox(pb-post/2-2.5, zbar-0.01, pb-post/2+2.5, zbar+lift_peg)]
    low = unary_union([lowb.intersection(sbox(-1e4, floor, 1e4, 1e4)), *posts, *pegs]).buffer(0)
    l2f = np.r_[l2[0], l2, l2[-1]]; yf = np.r_[pa, yy, pb]
    bar = Polygon([(pa, zbar), *[(y, z) for y, z in zip(yf, l2f)], (pb, zbar)]).buffer(0)
    bar = bar.difference(unary_union([sbox(pa+post/2-2.75, zbar-1, pa+post/2+2.75, zbar+lift_peg+0.5), sbox(pb-post/2-2.75, zbar-1, pb-post/2+2.75, zbar+lift_peg+0.5)]))
    info = dict(c=[round(c0, 1), round(c1, 1)], 폭=round(pb-pa, 1), zbar=round(zbar, 1), 아래부품_위끝=round(float(h1), 1), 띠_아래부품_틈=round(float(zbar-h1), 1))
    return [(name+'_문', low, x0, T), (name+'_위받침대', bar, x0, T)], info
def saddle(name, mesh, x0, floor, ylo, yhi, T=10.0, cheek=0.0, ch_h=20.0):
    ys = np.arange(ylo, yhi+0.01, 1.0); lo, _ = envelope([mesh], x0, x0+T, ys); ok = ~np.isnan(lo); yy = ys[ok]; top = lowf(lo[ok])-GAP
    y0, y1 = yy.min(), yy.max(); pts = [(y0, floor), *[(y, z) for y, z in zip(yy, top)], (y1, floor)]
    p = Polygon(pts).buffer(0)
    if p.area > 3000: p = p.difference(p.buffer(-7, join_style=2).difference(sbox(-1e4, -1e4, 1e4, floor+7)))      # 속 비움
    if cheek: p = unary_union([p, sbox(y0-1-cheek, floor, y0-1, floor+ch_h), sbox(y1+1, floor, y1+1+cheek, floor+ch_h), sbox(y0-1-cheek, floor, y1+1+cheek, floor+min(4, top.min()-floor))])      # 밑띠도 부품에 안 닿게 (펠트 자리)
    return (name, p, x0, T), dict(y=[round(y0, 1), round(y1, 1)], 높이=[round(float(top.min()-floor), 1), round(float(top.max()-floor), 1)])

# ---------------- 손잡이 · 경첩 · 걸쇠 (출력 자세로 만들고 세상 변환)
def handle_shape():      # 단면 (길이 s, 높이 h) 를 22 로 늘임. 발 25 x 22, 나사 2개 (발 가운데 ±7)
    s = 150.0; out = sbox(0, 0, s, 8).union(sbox(0, 0, 25, 14)).union(sbox(s-25, 0, s, 14))
    arc = Polygon([(18, 8), (38, 42), (s-38, 42), (s-18, 8), (s-30, 8), (s-46, 30), (46, 30), (30, 8)])
    out = unary_union([out, arc]).difference(sbox(25, -1, s-25, 8))
    m = ext(out, 22.0)
    for x in (12.5-7, 12.5+7, s-12.5-7, s-12.5+7): m = m-M.cyl((x, -1, 11), (x, 15, 11), THRU)-M.cyl((x, 10, 11), (x, 50, 11), CB_D)
    return m, s
def hinge_parts():
    # 벽 날개: 판 40 (x) x 30 (z) x 4 + 마디 2 (Ø10, 길이 12). 뚜껑 날개: 판 40 x 26 (y) x 4 + 가운데 마디 13.6
    wl = M.box(-20, 20, -4, 0, H-DEP-30, H-DEP-2)
    k = lambda a, b: M.cyl((a, -6, H-DEP+3), (b, -6, H-DEP+3), 10)
    wl = M.add(wl, k(-20, -8), k(8, 20), M.box(-20, -8, -6, 0, H-DEP-6, H-DEP+3), M.box(8, 20, -6, 0, H-DEP-6, H-DEP+3))
    for x in (-10, 10): wl = wl-M.cyl((x, -10, H-DEP-17), (x, 2, H-DEP-17), THRU)
    wl = wl-M.cyl((-25, -6, H-DEP+3), (25, -6, H-DEP+3), THRU)
    ll = M.add(M.box(-20, 20, -6, 30, H, H+4), M.box(-7.6, 7.6, -6, 0, H-DEP+3, H+4), k(-7.6, 7.6))
    for x in (-10, 10): ll = ll-M.cyl((x, 17, H-2), (x, 17, H+6), THRU)
    ll = ll-M.cyl((-25, -6, H-DEP+3), (25, -6, H-DEP+3), THRU)
    return wl, ll
def latch():      # 앞벽 바깥 (y 735~740). 축 z 223. 탭 14 x 5, 위 끝 고리가 뚜껑 위 (z 251~255) 를 y 727 까지 덮음
    t = M.add(M.box(-7, 7, W+0.5, W+5.5, H-DEP-28, H+4), M.box(-7, 7, W-8, W+5.5, H, H+4))
    return t-M.cyl((0, W-1, H-DEP-20), (0, W+7, H-DEP-20), THRU)

def main(no_slice=False):
    t0 = time.time(); IT = build_items(); P = []; parts = []      # parts: (이름, 출력 자세 manifold, 세상 3x4, 정보)
    # ---- 판
    base = Panel('A_바닥', (0, 0, 0), (1, 0, 0), (0, 1, 0), L, W, 5, 4, '통')
    lid = Panel('B_뚜껑', (0, W, H), (1, 0, 0), (0, -1, 0), L, W, 5, 4, '뚜껑')
    back = Panel('C_뒷벽', (L, 0, ZB), (-1, 0, 0), (0, 0, 1), L, ZL-ZB, 5, 1, '통')
    front = Panel('D_앞벽', (0, W, ZB), (1, 0, 0), (0, 0, 1), L, ZL-ZB, 5, 1, '통')
    endL = Panel('E_옆벽_x0', (0, DEP, ZB), (0, 1, 0), (0, 0, 1), W-2*DEP, ZL-ZB, 4, 1, '통')
    endR = Panel('F_옆벽_x1080', (L, W-DEP, ZB), (0, -1, 0), (0, 0, 1), W-2*DEP, ZL-ZB, 4, 1, '통')
    div = Panel('G_칸막이', (L-DEP, YD, ZB), (-1, 0, 0), (0, 0, 1), L-2*DEP, ZL-ZB, 5, 1, '통')
    walls = [back, front, endL, endR, div]; Hw = ZL-ZB
    for Pn in walls:      # 바닥 이음: 벽 밑 인서트 (타일마다 1/4, 3/4) -> 바닥은 머리 자리 있는 통과 구멍
        us = np.linspace(0, Pn.Wp, Pn.nu+1)
        for a, b in zip(us[:-1], us[1:]):
            for f in (.25, .75):
                p = Pn.world(a+(b-a)*f, 0, DEP/2); Pn.add('ins_edge', p); base.add('thru', (p[0], p[1], 0))
    for Pn, longs in ((endL, None), (endR, None)):      # 세로 모서리: 옆벽 가장자리 인서트 (u 방향) -> 긴 벽 통과
        for u in (0, Pn.Wp):
            for v in (Hw*.25, Hw*.75):
                p = Pn.world(u, v, DEP/2); Pn.add('ins_edge', p); (back if p[1] < W/2 else front).add('thru', p)
    for u in (0, div.Wp):
        for v in (Hw*.25, Hw*.75):
            p = div.world(u, v, DEP/2); div.add('ins_edge', p); (endL if p[0] < L/2 else endR).add('thru', p)
    HX = (175.0, 540.0, 905.0)
    for x in HX:      # 경첩 (뒤), 걸쇠 (앞)
        for dx in (-10, 10): back.add('ins_n', (x+dx, 0, H-DEP-17)); lid.add('ins_n', (x+dx, 17, H))
        front.add('ins_n', (x, W, H-DEP-20)); lid.add('pad', (x, W-5, H), w=18, h=10)
    hs, hlen = handle_shape()
    HD = [('뚜껑', lid, np.array([L/2, W/2, H]), np.array([0, 1., 0]), np.array([0, 0, 1.])),
          ('옆 x0', endL, np.array([0, W/2, ZB+Hw*.78]), np.array([0, 1., 0]), np.array([-1., 0, 0])),
          ('옆 x1080', endR, np.array([L, W/2, ZB+Hw*.78]), np.array([0, -1., 0]), np.array([1., 0, 0]))]
    for nm, Pn, c, along, out in HD:
        for s in (-1, 1):
            for d in (-7, 7): Pn.add('ins_n', c+along*(s*(hlen/2-12.5)+d))
    P = [base, lid, back, front, endL, endR, div]
    for Pn in P:
        for nm, m, T, inf in tiles(Pn): parts.append((nm, m, T, inf))
    # 선반 5 장 (따로 놓는 판, 접착 없음) + 받침 띠 (턱) 10
    xs = np.linspace(DEP, L-DEP, 6); shelf_y = (YD+DEP+1, W-DEP-1)
    for i in range(5):
        Pn = Panel(f'H_선반', (xs[i]+0.5, shelf_y[0], ZS), (1, 0, 0), (0, 1, 0), xs[i+1]-xs[i]-1, shelf_y[1]-shelf_y[0], 1, 1, '선반', glue=False)
        for nm, m, T, inf in tiles(Pn): parts.append((f'H_선반_{i+1}', m, T, inf))
        for y0 in (YD+DEP, W-DEP-8):
            m = M.box(0, xs[i+1]-xs[i]-2, 0, 8, 0, 8); parts.append((f'I_선반턱_{i+1}_{"칸막이" if y0 < 600 else "앞벽"}', m, np.c_[np.eye(3), [xs[i]+1, y0, ZS-8]], dict(grp='통', size=[round(xs[i+1]-xs[i]-2, 1), 8, 8])))
    # ---- 부품 자리
    it = IT; w1 = it['wing1']
    # 날개 2 높이: 날개 1 과 6 mm 이상, 위 받침대가 날개 1 위로 5 mm 이상 (두 받침 자리에서)
    SX = (180.0, 900.0)
    def w2_at(dz): return it['_w2base'].translate([0, 0, dz])
    dz = 60.0
    while True:
        w2 = w2_at(dz); g = w1.min_gap(w2, 30)
        ok = g >= 6
        if ok:
            for x0 in SX:
                _, inf = arch('t', w1, w2, x0, ZB, 14, YD-2)
                if inf['띠_아래부품_틈'] < 5: ok = False
        if ok: break
        dz += 1.0
    w2 = w2_at(dz); it['wing2'] = w2
    VX = 12.0; LX = DEP+372.0; FX = 720.0      # 12-24 선반 위 자리 앞 끝: V 판 / 다리 두 벌 (겹침) / 앞 프롭
    vp1 = it['_vp'].translate([DEP+VX, YD+DEP+20.0, ZS+DEP+6]); vz = 22.0
    while True:
        vp2 = vp1.translate([0, 0, vz]); ok = vp1.min_gap(vp2, 30) >= 6
        if ok:
            for x0 in (DEP+VX+60, DEP+VX+270):
                _, inf = arch('t', vp1, vp2, x0, ZS+DEP, YD+DEP+2, W-DEP-2)
                if inf['띠_아래부품_틈'] < 4: ok = False
        if ok: break
        vz += 1.0
    it['vp1'], it['vp2'] = vp1, vp2
    lb = it['legR'].bounding_box(); it['legR'] = it['legR'].translate([LX-lb[0], YD+DEP+50-lb[1], ZS+DEP+.5-lb[2]]); r_ = it['legR'].bounding_box()
    lb = it['legF'].bounding_box(); it['legF'] = it['legF'].translate([(r_[0]+r_[3]-lb[0]-lb[3])/2, (r_[1]+r_[4]-lb[1]-lb[4])/2, r_[5]+1-lb[2]])      # 뒤 다리 위에 (사이 펠트 1 mm)
    # 상자 대신 (크기 = storage_parts.json, 폭·두께 추정)
    PX = ((DEP+32, DEP+32+457), (L-DEP-32-457, L-DEP-32))
    for i, (a, b) in enumerate(PX):
        it[f'prop{2*i+1}'] = M.box(a, b, 530, 550, ZB+4, ZB+54); it[f'prop{2*i+2}'] = M.box(a, b, 556, 576, ZB+4, ZB+54)
    it['spar'] = M.cyl((120, 591, ZB+16), (930, 591, ZB+16), 20)
    it['fprop'] = M.box(FX, FX+254, 560, 620, ZS+DEP+5, ZS+DEP+45); it['wrench'] = M.box(FX+20, FX+100, 660, 680, ZS+DEP+5, ZS+DEP+9)
    # ---- 받침
    cr = []; cinfo = {}
    for k, x0 in enumerate(SX):
        r, inf = arch(f'J_날개받침_{k+1}', w1, w2, x0, ZB, 14, YD-2); cr += [(n, p, x, T, '받침') for n, p, x, T in r]; cinfo[f'날개 받침 {k+1} (x {x0})'] = inf
    for k, x0 in enumerate((DEP+VX+60, DEP+VX+270)):
        r, inf = arch(f'K_V판받침_{k+1}', vp1, vp2, x0, ZS+DEP, YD+DEP+2, W-DEP-2); cr += [(n, p, x, T, '받침') for n, p, x, T in r]; cinfo[f'V 판 받침 {k+1} (x {x0})'] = inf
    for k, x0 in enumerate((173.0, 348.0, 748.0)):
        c, inf = saddle(f'L_몸통받침_{k+1}', it['body'], x0, ZB, 609.5, 714.5, cheek=4, ch_h=20 if k < 2 else 12)
        cr.append((*c, '받침')); cinfo[f'몸통 받침 {k+1} (x {x0})'] = inf
    comb = unary_union([sbox(527, ZB, 603.5, ZB+4), sbox(527, ZB, 529, ZB+36), sbox(551, ZB, 555, ZB+36), sbox(577, ZB, 580.5, ZB+36), sbox(601.5, ZB, 603.5, ZB+22), sbox(580, ZB, 602, ZB+5)])
    for k, x0 in enumerate((PX[0][0]+120, PX[0][1]-130, PX[1][0]+130, PX[1][1]-120)): cr.append((f'M_프롭빗_{k+1}', comb, x0, 10.0, '받침'))
    ucr = lambda y0, y1, z0, h: unary_union([sbox(y0-6, z0, y1+6, z0+5), sbox(y0-6, z0, y0-1, z0+5+h), sbox(y1+1, z0, y1+6, z0+5+h)])
    cr += [('N_앞프롭받침_1', ucr(560, 620, ZS+DEP, 15), FX+40, 10.0, '받침'), ('N_앞프롭받침_2', ucr(560, 620, ZS+DEP, 15), FX+200, 10.0, '받침'),
           ('N_렌치집게', ucr(660, 680, ZS+DEP, 6), FX+40, 40.0, '받침')]
    for n, p, x0, T, g in cr:
        m, Tm = prof_to_x(p, x0, T); parts.append((n, m, Tm, dict(grp=g, size=[round(v, 1) for v in np.ptp(np.array(p.bounds).reshape(2, 2), 0)]+[T])))
    LTH = 78.0
    for key in ('legR',):      # 다리: 네 귀 ㄱ 턱 (두 벌을 겹쳐 같이 잡음)
        bF, bR = it['legF'].bounding_box(), it['legR'].bounding_box(); b = [min(bF[i], bR[i]) if i < 3 else max(bF[i], bR[i]) for i in range(6)]; x0, y0, x1, y1 = b[0]-1.5, b[1]-1.5, b[3]+1.5, b[4]+1.5
        Lsh = Polygon([(0, 0), (22, 0), (22, 4), (4, 4), (4, 22), (0, 22)])
        for q, (cx, cy, rot) in enumerate(((x0, y0, 0), (x1, y0, 90), (x1, y1, 180), (x0, y1, 270))):
            g = affinity.rotate(affinity.translate(Lsh, -4, -4), rot, origin=(0, 0))
            m = ext(g, LTH); c, s = math.cos(math.radians(0)), 0
            parts.append((f'O_다리턱_{q+1}', m, np.c_[np.eye(3), [cx, cy, ZS+DEP]], dict(grp='받침', size=[22, 22, LTH])))
    # 손잡이 · 경첩 · 걸쇠
    for nm, Pn, c, along, out in HD:
        a = along; up = out; side = np.cross(a, up)      # 출력 자세: x = 손잡이 길이, y = 높이 (바깥), z = 폭 22
        R = np.c_[a, up, side]; o = c-a*hlen/2-side*11
        parts.append((f'P_손잡이_{nm}', hs, np.c_[R, o], dict(grp='손잡이', size=[hlen, 42, 22])))
    wl, ll = hinge_parts()
    for i, x in enumerate(HX):
        parts.append((f'Q_경첩_벽_{i+1}', wl.translate([0, 0, 0]), np.c_[np.eye(3), [x, 0, 0]], dict(grp='손잡이')))
        parts.append((f'Q_경첩_뚜껑_{i+1}', ll, np.c_[np.eye(3), [x, 0, 0]], dict(grp='뚜껑')))
        parts.append((f'R_걸쇠_{i+1}', latch(), np.c_[np.eye(3), [x, 0, 0]], dict(grp='손잡이')))
    # ---- 세상 자리 도형
    WM = {n: m.transform(T) for n, m, T, _ in parts}
    # ---- 간섭 검사 (manifold 불리언)
    items_w = {'날개 1 (오른쪽, 아래)': it['wing1'], '날개 2 (왼쪽, 위)': it['wing2'], '몸통 묶음': it['body'], 'V 판 1': vp1, 'V 판 2': vp2, '다리 앞 한 벌': it['legF'], '다리 뒤 한 벌': it['legR'],
               **{f'리프트 프롭 {i}': it[f'prop{i}'] for i in range(1, 5)}, '스파 Ø20': it['spar'], '앞 프롭': it['fprop'], '육각렌치': it['wrench']}
    chk = []; bad = []
    def bbo(a, b, e=0.0):
        A, B = a.bounding_box(), b.bounding_box(); return all(A[i] <= B[i+3]+e and B[i] <= A[i+3]+e for i in range(3))
    names = list(items_w)
    for i, a in enumerate(names):      # 부품 끼리
        for b in names[i+1:]:
            if bbo(items_w[a], items_w[b]):
                v = (items_w[a] ^ items_w[b]).volume()
                if v > 0.01: bad.append(f'{a} ↔ {b} 겹침 {v:.1f} mm3')
    mingap = {}
    for a in names:      # 부품 ↔ 통 조각 (받침은 닿지 않고 GAP 이상)
        for n, m in WM.items():
            if bbo(items_w[a], m, 2):
                v = (items_w[a] ^ m).volume()
                if v > 0.01: bad.append(f'{a} ↔ {n} 겹침 {v:.1f} mm3')
                else:
                    g = items_w[a].min_gap(m, 5); mingap[a] = min(mingap.get(a, 99), round(g, 2))
                    if n[0] in 'JKL' and g < 1.0: bad.append(f'{a} ↔ {n} 틈 {g:.2f} mm (펠트 1 mm 자리 없음)')
    cn = list(WM)       # 통 조각 끼리 (이음 틈 0.15 이므로 겹침 0 이어야)
    for i, a in enumerate(cn):
        for b in cn[i+1:]:
            if bbo(WM[a], WM[b], 0.01):
                v = (WM[a] ^ WM[b]).volume()
                if v > 0.05: bad.append(f'통 {a} ↔ {b} 겹침 {v:.2f} mm3')
    # 바깥 안에 다 있나
    allb = M.add(*WM.values()).bounding_box(); itb = M.add(*items_w.values()).bounding_box()
    inside_ok = itb[0] > DEP and itb[1] > DEP and itb[2] > ZB-0.01 and itb[3] < L-DEP and itb[4] < W-DEP and itb[5] < ZL
    if not inside_ok: bad.append(f'부품이 통 안쪽을 벗어남 {np.round(itb, 1).tolist()}')
    # 출력 크기 (240 이내)
    big = []
    for n, m, T, _ in parts:
        b = m.bounding_box(); e = [b[3]-b[0], b[4]-b[1], b[5]-b[2]]
        if max(e) > 240.01: big.append((n, [round(v, 1) for v in e]))
    if big: bad.append(f'출력 240 넘음 {big[:5]}')
    isl = [(n, len(m.decompose())) for n, m, T, _ in parts if len(m.decompose()) != 1]      # 몸 개수 = 1 (떠 있는 섬 없음)
    if isl: bad.append(f'떨어진 조각 {isl[:5]}')
    # ---- 무게 (부피 x 1.24, 출력 전 추정 — 슬라이스 값은 아래)
    vol = {}; cnt = {}
    for n, m, T, inf in parts: g = inf['grp']; vol[g] = vol.get(g, 0)+m.volume(); cnt[g] = cnt.get(g, 0)+1
    massC = {g: round(v*RHO, 0) for g, v in vol.items()}; totC = round(sum(vol.values())*RHO)
    area = sum(inf.get('area', 0) for n, m, T, inf in parts if n[0] in 'ABCDEFG')
    totA = round(totC+area*0.8*RHO)       # A: 같은 판에 겉판 0.8 mm (막힌 껍데기)
    edges = 4*L+4*W+4*(H-2*20); rail = (4*20*1.6)*edges*RHO      # B: 각관 20x20 벽 1.6 (12 모서리) + 받침·선반·손잡이
    totB = round(rail+(vol.get('받침', 0)+vol.get('선반', 0)+vol.get('손잡이', 0))*RHO)
    # 나사·인서트 셈
    nthru = sum(1 for Pn in P for f in Pn.F if f['kind'] == 'thru'); nins = sum(1 for Pn in P for f in Pn.F if f['kind'] in ('ins_n', 'ins_edge'))
    res = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), src='tools/storage_case.py; 입력 results_2m/storage_parts.json, tools/storage_items.py (날개·몸통·V 판 도형), 다리 STL 07_/08_ (' + str(M.OUT) + ')',
               방식='C 격자 벽 틀 + 받침', 바깥_mm=[L, W, H], 손잡이_포함_높이_mm=H+42, 안쪽_mm=[L-2*DEP, W-2*DEP, H-2*DEP],
               날개2_높이_dz=dz, V판2_높이=vz, 받침=cinfo, 부품_통_최소틈_mm=mingap, 간섭=bad, 조각수=len(parts), 조각수_묶음=cnt,
               무게_부피셈_g=dict(C_격자벽=totC, 묶음=massC, A_막힌껍데기=totA, B_틀만=round(totB)), 무게_참고='부피 x 1.24 g/cm3 (속 꽉 찬 셈, 출력 무게는 슬라이스 값을 봄)',
               나사=dict(통과_M3x12=nthru, 인서트_M3=nins, 손잡이_M3x12=12, 경첩_M3x12=12, 경첩축_M3x40=3, 걸쇠_M3x12=3))
    print(json.dumps({k: res[k] for k in ('바깥_mm', '날개2_높이_dz', 'V판2_높이', '부품_통_최소틈_mm', '간섭', '조각수', '무게_부피셈_g', '나사')}, ensure_ascii=False, indent=1), round(time.time()-t0), 's')
    return res, parts, WM, items_w, P, HD

# ---------------- 내보내기
ROTX = np.array([[1., 0, 0], [0, 0, 1.], [0, -1., 0]])      # 세상 y -> 출력 z (경첩·걸쇠: 얇은 쪽을 눕힘)
def fname(n): return n.replace(' ', '_')
def cfg_of(n):
    if n[0] in 'ABCDEFGH': return dict(wall_loops='2', sparse_infill_density='15%', brim_width='3')
    if n[0] in 'PQR': return dict(wall_loops='4', sparse_infill_density='40%', brim_width='3', **({'enable_support': '1'} if n[0] == 'Q' else {}))
    return dict(wall_loops='2', sparse_infill_density='15%', brim_width='3')
def export(res, parts, WM, items_w, P):
    import make_3mf as MF
    stl = OUTD/'STL'; stl.mkdir(parents=True, exist_ok=True)
    for f in stl.glob('*.stl'): f.unlink()
    for n, m, T, inf in parts:
        if n[0] in 'QR': m = m.transform(np.c_[ROTX, [0, 0, 0]])
        M.tm(m).export(stl/f'{fname(n)}.stl')
    # 판 묶음: 큰 판은 한 판에 하나, 작은 것은 make_3mf.layout 로 채움
    groups = [('PLA_보관통_1_바닥', 'A'), ('PLA_보관통_2_뚜껑', 'B'), ('PLA_보관통_3_벽', 'CDEF'), ('PLA_보관통_4_칸막이_선반', 'GHI'), ('PLA_보관통_5_받침_손잡이_경첩', 'JKLMNOPQR')]
    jobs = {}
    for job, keys in groups:
        names = sorted(fname(n) for n, *_ in parts if n[0] in keys); plates = []; cur = []
        for nm in names:
            p = MF.P(nm, cfg_of(nm)); _, t = MF.solid(stl, p); trial = cur+[(nm, t, p)]
            try: MF.layout(trial); cur = trial
            except AssertionError: plates.append(cur); cur = [(nm, t, p)]
        cur and plates.append(cur)
        jobs[job] = [(f'{job[-2:] if False else ""}{i+1}: '+', '.join(q[0] for q in pl)[:120], [q[2] for q in pl]) for i, pl in enumerate(plates)]
    return stl, jobs
def slice_all(stl, jobs):
    import make_3mf as MF
    from concurrent.futures import ThreadPoolExecutor
    d = OUTD; PR = MF.project('PLA', d)[0]; out = {}
    orig = MF.layout
    def lay(parts):      # P1S 앞왼쪽 못 쓰는 자리 (18 x 28) 를 피해 오른쪽으로 밈 (판 안에서 여유만큼, 최대 14 mm)
        if len(parts) == 1:      # 큰 판 하나: 긴 변을 y 로, 오른쪽에 붙임
            t, p = parts[0][1], parts[0][2]; e = t.extents[:2]; b = float(p['cfg'].get('brim_width', 9)); r = bool(e[0] > e[1]); sh = min(e)
            return {0: (MF.BED-4-b-sh/2, MF.BED/2, r)}
        pos = orig(parts); right = max(pos[i][0]+(t.extents[1] if pos[i][2] else t.extents[0])/2+float(p['cfg'].get('brim_width', 9)) for i, (_, t, p) in enumerate(parts))
        dx = max(0.0, min(14.0, MF.BED-2-right)); return {i: (x+dx, y, r) for i, (x, y, r) in pos.items()}
    MF.layout = lay
    only = os.environ.get('SC_ONLY', ''); jobs = {k: v for k, v in jobs.items() if any(o in k for o in only.split(','))}      # SC_ONLY=3_벽,4_ -> 그 묶음만 다시
    try: out = {k: v for k, v in json.loads((ROOT/'results_2m/storage_case.json').read_text(encoding='utf8')).get('슬라이스', {}).items() if k not in jobs} if only else {}
    except FileNotFoundError: out = {}
    for job, plates in jobs.items(): MF.build(stl, d/f'{job}.in.3mf', plates, PR)
    def go(n):
        o = d/f'{n}.3mf'; o.unlink(missing_ok=True); r = MF.cli(['--slice', '0', '--arrange', '0', '--orient', '0', '--export-3mf', o.name, f'{n}.in.3mf'], d); (d/f'{n}.log').write_bytes(r.stdout+r.stderr); return n, r.returncode, o.exists()
    with ThreadPoolExecutor(2) as ex: done = list(ex.map(go, jobs))
    for n, rc, ok in done:
        if not ok: out[n] = dict(실패=rc); continue
        s = zipfile.ZipFile(d/f'{n}.3mf').read('Metadata/slice_info.config').decode()
        pl = [dict(판=int(re.search(r'key="index" value="(\d+)"', b).group(1)), g=float(re.search(r'key="weight" value="([\d.]+)"', b).group(1)), 분=round(float(re.search(r'key="prediction" value="(\d+)"', b).group(1))/60, 1))
              for b in re.findall(r'<plate>(.*?)</plate>', s, re.S)]
        out[n] = dict(판수=len(pl), g=round(sum(p['g'] for p in pl)), 시간=round(sum(p['분'] for p in pl)/60, 1), 판=pl)
    for f in d.glob('*.in.3mf'): f.unlink()
    for f in d.glob('b_*.3mf'): f.unlink()
    for f in ('m.json', 'p.json', 'f_PLA.json', 'b.stl'): (d/f).unlink(missing_ok=True)
    return out
def viewer(parts, WM, items_w):
    """v3_3d/storage.glb + storage.json: 단계마다 움직일 묶음."""
    simp = lambda m, n: (lambda t: t.simplify_quadric_decimation(face_count=n) if len(t.faces) > n else t)(M.tm(m))
    node = {}
    def grp(n):
        if n.startswith('B_') or n.startswith('Q_경첩_뚜껑') or n == 'P_손잡이_뚜껑': return 'lid'
        if n.startswith('J_') and '위받침대' in n: return 'wbar'
        if n.startswith('K_') and '위받침대' in n: return 'vbar'
        if n.startswith('H_'): return 'shelf'
        if n[0] in 'JKLMNO': return 'cradle'
        if n[0] in 'PQR': return 'hw'
        return 'case'
    for n, m in WM.items(): node.setdefault(grp(n), []).append(M.tm(m))
    IK = {'날개 1 (오른쪽, 아래)': 'wing1', '날개 2 (왼쪽, 위)': 'wing2', '몸통 묶음': 'body', 'V 판 1': 'vp1', 'V 판 2': 'vp2', '다리 앞 한 벌': 'legF', '다리 뒤 한 벌': 'legR', '스파 Ø20': 'spar', '앞 프롭': 'fprop', '육각렌치': 'wrench'}
    for k, m in items_w.items():
        key = IK.get(k, 'props' if '프롭' in k else k); node.setdefault(key, []).append(simp(m, 30000) if key in ('wing1', 'wing2', 'body', 'vp1', 'vp2', 'legF', 'legR') else M.tm(m))
    sc = trimesh.Scene()
    for k, ts in node.items(): sc.add_geometry(trimesh.util.concatenate(ts), node_name=k, geom_name=k)
    sc.export(V3D/'storage.glb')
    steps = [dict(n='빈 통: 뚜껑 열기', mv=['lid'], how='lid_open'),
             dict(n='날개 오른쪽 (붐 접음, 프롭 뗌) 을 아래 받침 2 개 위에. 찍찍이 끈으로 받침 띠와 같이 감음', mv=['wing1']),
             dict(n='날개 위 받침대 2 개를 기둥 핀에 끼움', mv=['wbar']),
             dict(n='날개 왼쪽을 위 받침대 위에 (뿌리가 반대 끝). 끈', mv=['wing2']),
             dict(n='몸통 묶음 (꼬리관·가운데 블록 붙은 채) 을 몸통 받침 3 개 위에. 가운데 블록은 공중 (닿는 곳 없음)', mv=['body']),
             dict(n='리프트 프롭 4 (세워서 빗에) + 안쪽 스파 (빗 홈)', mv=['props', 'spar']),
             dict(n='선반 5 장을 턱 위에 얹음', mv=['shelf']),
             dict(n='다리 뒤 한 벌, 그 위에 앞 한 벌을 선반 귀 턱 안에 (⊓ 틀째 눕혀, 사이 펠트 1 mm, 끈)', mv=['legF', 'legR']),
             dict(n='V 판 1 을 V 받침 위에', mv=['vp1']),
             dict(n='V 위 받침대 2 개', mv=['vbar']),
             dict(n='V 판 2', mv=['vp2']),
             dict(n='앞 프롭 + 2 mm 육각렌치', mv=['fprop', 'wrench']),
             dict(n='뚜껑 닫고 앞 걸쇠 3 개 돌려 잠금', mv=['lid'], how='lid_close')]
    js = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), nodes=list(node), hinge=dict(y=-6, z=H-DEP+3), steps=steps, size=[L, W, H])
    (V3D/'storage.json').write_text(json.dumps(js, ensure_ascii=False, indent=1), encoding='utf8')
    return (V3D/'storage.glb').stat().st_size

def readme(res):
    S = res.get('슬라이스', {}); tg = sum(v.get('g', 0) for v in S.values()); th = sum(v.get('시간', 0) for v in S.values()); npl = sum(v.get('판수', 0) for v in S.values()); n = res['나사']
    L_ = [f"보관통 (날개폭 2000 VTOL), PLA. 만든 때 {res['made']} (tools/storage_case.py, 결과 results_2m/storage_case.json)", '',
          '[방식] 격자 벽 상자 = 틀 겸 벽 (막힌 판 없이 마름모 격자 리브 1.0 x 8 mm, 칸 65 mm) + 부품마다 받침 + 찍찍이 끈 (격자 구멍으로 감음).',
          f"  비교 (부피 x 1.24 셈): A 막힌 껍데기 {res['무게_부피셈_g']['A_막힌껍데기']} g / B 틀만 {res['무게_부피셈_g']['B_틀만']} g (벽·뚜껑 없음 -> 날개 옆이 그대로 드러남) / C 격자 벽 {res['무게_부피셈_g']['C_격자벽']} g -> C 고름.",
          f"[크기] 바깥 {res['바깥_mm'][0]:.0f} x {res['바깥_mm'][1]:.0f} x {res['바깥_mm'][2]:.0f} mm (뚜껑 손잡이 더하면 높이 약 {res['손잡이_포함_높이_mm']:.0f}), 안쪽 {' x '.join(str(int(v)) for v in res['안쪽_mm'])}.",
          f"[출력] PLA (프리셋 'PLA 비행기 213' + '비행기 위아래2', P1S 0.4, 판 설정은 3mf 안). 판 {npl} 장, 슬라이스 무게 {tg:.0f} g, 시간 {th:.1f} 시간 (슬라이서 예상).", '']
    for k, v in S.items(): L_.append(f"  {k}.3mf: 판 {v.get('판수')} 장, {v.get('g')} g, {v.get('시간')} 시간")
    L_ += ['', '[조립 순서]',
           '1. 바닥 20 장: 도브테일 (+u·+v 쪽 수, -u·-v 쪽 암) 을 위에서 눌러 끼우고 이음에 순간접착제 (또는 에폭시). 평평한 바닥에서.',
           '2. 벽 18 + 칸막이 5: 같은 방법으로 긴 판 5 장 (뒷벽·앞벽·옆벽 2·칸막이) 만들기.',
           '3. 모든 인서트 (M3 열 인서트) 를 인두로: 벽 밑 · 옆벽 가장자리 · 칸막이 끝 · 경첩·걸쇠·손잡이 자리 (뚜껑 위, 뒷벽, 앞벽, 옆벽 바깥).',
           '4. 벽 세우기: 바닥 밑에서 M3x12 (머리 자리 있음) 로 벽 밑 인서트에 조임. 세로 모서리는 긴 벽 바깥에서 M3x12 -> 옆벽 가장자리 인서트. 칸막이는 옆벽 바깥에서.',
           '5. 받침 붙이기 (접착, 자리는 3D 보기·읽어보기 아래 표): 날개 받침 문 2 (x 180, 900), 몸통 받침 3 (x 173, 348, 748), 프롭 빗 4, 선반 턱 10 (z 99~107). 받침 위에 펠트 1 mm.',
           '6. 선반 5 장은 붙이지 않음 (얹기). 선반 위에 V 판 받침 문 2, 다리 귀 턱 4, 앞 프롭 받침 2, 렌치 집게 접착.',
           '7. 뚜껑 20 장 붙여 한 판으로. 경첩 3 (벽 쪽 M3x12 2, 뚜껑 쪽 M3x12 2, 축 M3x40 + 나일록 너트), 걸쇠 3 (M3x12 + 와셔, 돌려서 잠금), 손잡이 3 (뚜껑 1, 옆 2; 각 M3x12 4).',
           '8. 넣는 순서 = 3D 보기 단계 (날개 오른쪽 -> 위 받침대 -> 날개 왼쪽 -> 몸통 -> 프롭·스파 -> 선반 -> 다리 -> V 판 -> 앞 프롭·렌치 -> 뚜껑).', '',
           '[살 것]',
           f"  M3x12 볼트 약 {n['통과_M3x12']+n['손잡이_M3x12']+n['경첩_M3x12']+n['걸쇠_M3x12']+10} 개 (판 이음 {n['통과_M3x12']}, 손잡이 12, 경첩 12, 걸쇠 3, 여유 10)",
           f"  M3 열 인서트 (Ø4 x 5.7) 약 {n['인서트_M3']+10} 개 (쓰는 곳 {n['인서트_M3']} + 여유)",
           '  M3x40 볼트 3 + M3 나일록 너트 3 (경첩 축), M3 와셔 6 (걸쇠)',
           '  찍찍이 끈 25 mm 폭 x 50 cm 10 개 정도 (날개 4, 몸통 3, V 판 2, 다리 2 / 길이는 추정)',
           '  펠트 테이프 1 mm (받침 윗면), 순간접착제 또는 2액 에폭시 (판 이음, 받침)', '',
           '[배터리는 넣지 않음] LiPo 는 불연 가방 (LiPo bag) 에 보관 전압으로 따로 둠: PLA 통은 타는 재료이고 격자라 불을 막지 못함, 비행기와 붙여 두면 불이 옮음. 통 안에 배터리 자리 없음.',
           '[가정·모르는 것] 프롭·앞 프롭·렌치는 상자 크기 (추정) 로 자리 잡음. 다리는 떼서 보관한다고 가정. 무게·시간은 슬라이서 값 (잰 값 아님). 격자 판 세기·떨어뜨림 견딤은 계산 안 함 (추정: 손으로 드는 운반용).',
           '[3D 보기] 저장소 v3_3d/storage.html (index.html 의 "보관통" 링크).', '',
           '[받침 자리] '+'; '.join(f"{k}: {v}" for k, v in res['받침'].items())]
    (OUTD/'읽어보기.txt').write_text('\n'.join(L_), encoding='utf-8-sig')
    return tg, th, npl

if __name__ == '__main__':
    res, parts, WM, items_w, P, HD = main()
    if res['간섭']: print('간섭 있음 -> 내보내지 않음'); sys.exit(1)
    print('glb', viewer(parts, WM, items_w))
    stl, jobs = export(res, parts, WM, items_w, P)
    res['판'] = {k: [n for n, _ in v] for k, v in jobs.items()}
    if '--no-slice' not in sys.argv: res['슬라이스'] = slice_all(stl, jobs)
    (ROOT/'results_2m/storage_case.json').write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding='utf8')
    print(readme(res)); print(json.dumps(res.get('슬라이스', res['판']), ensure_ascii=False)[:3000])
