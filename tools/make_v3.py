"""출력_STL_075_v3 만들기: v2 STL + fuselage.html 치수 -> 날개 카본관 구멍 + 붐-날개 이음 블록.
쓰는 법: python tools/make_v3.py [v2 폴더] [v3 폴더]     (v2 는 읽기만 함)
단위 mm, 좌표 = v2 STL 좌표 (x 뒤로, y 오른쪽, z 위). 관 크기·위치는 전부 v3_params.read() (페이지) 에서 온다."""
import sys, json, shutil, pathlib, math
import numpy as np, trimesh, manifold3d as m3
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import v3_params
DESK = pathlib.Path.home()/'Desktop'
# ---- v3 에서 정한 값 (페이지에 없는 것)
FIT = 0.4          # 관 구멍 = 관 지름 + 0.4 (Ø20.4 / Ø12.4, CG 시험 슬라이스와 같은 값)
PIN_FIT = 0.3      # 뒤 핀
BOOM_FIT = 0.3     # 이음 블록 붐 구멍 Ø25.3 (예전 안장과 같음, 나사로 조임)
RING = 2.1         # 스파 위쪽 고리 두께. 페이지 그림은 4 → 날개 윗면 밖으로 나와서 줄임
GAP = 0.3          # 블록 <-> 날개 주머니 틈 (예전 안장과 같음)
GROOVE = 0.3       # 붐 <-> 날개 밑면 틈
SLIT = 2.0         # 조임 틈
EAR = (6.0, 5.0)   # 조임 귀 두께: 인서트 쪽(안쪽, -y) / 나사 머리 쪽(바깥, +y)
SCR_Z, EAR_H = 19.7, 24.0   # 붐 중심에서 나사 축 / 귀 바닥까지
SCR_X = 13.0       # 나사 2개 앞뒤 위치 +-
D_CLR, D_INS = 3.4, 4.0     # M3 통과 / 인서트 구멍 (페이지 MOUNT.hole)
CUTS = [193.5, None, 461.25, 587.25]   # 조각 경계 = 예전 분할 (258, 446.5, 615, 783) x 0.75. None = 블록 주머니 바깥 면
ROD = (365*0.75, 3.2, 15.0)            # 조각끼리 맞추는 Ø3 핀: x (예전 365 x 0.75), 구멍 지름, 깊이
N = 128

def man(t):
    t = trimesh.Trimesh(t.vertices, t.faces, process=True)
    if t.volume < 0: t.invert()
    m = m3.Manifold(m3.Mesh(np.asarray(t.vertices, np.float32), np.asarray(t.faces, np.uint32)))
    if m.status() != m3.Error.NoError: raise SystemExit(f'매니폴드 아님: {m.status()}')
    return m
def tm(m):
    g = m.to_mesh(); t = trimesh.Trimesh(g.vert_properties[:, :3], g.tri_verts, process=False); t.merge_vertices(); return t
def cyl(a, b, d):      # 구멍이 작아지지 않게 다각형이 원 밖에 오도록 (외접)
    return man(trimesh.creation.cylinder(radius=d/2/math.cos(math.pi/N), segment=[a, b], sections=N))
def box(x0, x1, y0, y1, z0, z1): return m3.Manifold.cube([x1-x0, y1-y0, z1-z0]).translate([x0, y0, z0])
def add(*a): return m3.Manifold.batch_boolean(list(a), m3.OpType.Add)
def ext(a, u, d): a = np.asarray(a, float); u = np.asarray(u, float)-a; return tuple(a+u/np.linalg.norm(u)*d)
def prism_y(pts, y0, y1):   # (x,z) 다각형을 y 로 늘임
    h = m3.Manifold.hull_points([(x, y, z) for x, z in pts for y in (y0, y1)]); return h
def mir(m): return m.mirror([0, 1, 0])
def save(m, path, ax=None):
    t = tm(m)
    if ax is not None:
        t.vertices = t.vertices @ np.array(ax, float).T
        t.vertices -= t.bounds[0]
    if not t.is_watertight or t.volume <= 0 or np.linalg.det(np.array(ax) if ax is not None else np.eye(3)) < 0: raise SystemExit(f'나쁜 메시 {path}')
    t.export(path); print(f'{path.name:44s}', np.round(t.extents, 1), f'{t.volume/1000:8.2f} cm3')
UP_R = [[0, 0, 1], [1, 0, 0], [0, 1, 0]]     # 오른쪽 날개 조각: y(바깥) -> 출력 Z, 뿌리가 베드
UP_L = [[1, 0, 0], [0, 0, 1], [0, -1, 0]]    # 왼쪽: -y -> 출력 Z
UP_X = [[0, 1, 0], [0, 0, 1], [1, 0, 0]]     # 블록: 붐 축 x -> 출력 Z

def design(p):
    X, Z, Y, BZ = p['sparX'], p['sparZ'], p['boomY'], p['boomZ']
    rs, rb, hl, hw = p['sparD']/2, p['boomD']/2, p['jointLen']/2, p['boomD']/2+p['jointWall']
    a, b = p['oA'], p['oB']
    d = {}
    # 바깥 관 (비스듬한 축) 구멍은 안쪽 관 구멍 끝까지 이어서, 조각 안 나눈 날개에서도 뿌리 쪽에서 넣을 수 있음. Al Ø10 봉도 이 안을 지남
    d['bores'] = add(cyl((X, 30, Z), (X, p['sparEnd']+0.5, Z), p['sparD']+FIT),
                     cyl(ext(a, b, -(a[1]-p['sparEnd'])), ext(b, a, -1.0), p['oSparD']+FIT),
                     cyl((p['pinX'], 30, p['pinZ']), (p['pinX'], p['pinY1']+1, p['pinZ']), p['pinD']+PIN_FIT))
    # 블록 머리 (옆모습 x-z): 스파 고리 + 45도 어깨 (붐 축을 세워 출력할 때 서포트 없이) + 몸통 폭 +-hl
    def head(g, zlow):
        r = rs+FIT/2+RING+g; s = r*math.sqrt(2)
        arc = [(X+r*math.cos(t), Z+r*math.sin(t)) for t in np.linspace(math.pi/4, 3*math.pi/4, 33)]
        h = hl+g; z1 = min(Z, Z-(h-s))
        return arc+[(X+min(s, h), Z), (X-min(s, h), Z), (X+h, z1), (X-h, z1), (X+h, zlow), (X-h, zlow)]
    blk = add(prism_y(head(0, BZ-1), Y-hw, Y+hw), cyl((X-hl, Y, BZ), (X+hl, Y, BZ), 2*hw),
              box(X-hl, X+hl, Y-SLIT/2-EAR[0], Y+SLIT/2+EAR[1], BZ-EAR_H, BZ))
    cut = [cyl((X, Y-60, Z), (X, Y+60, Z), p['sparD']+FIT), cyl((X-60, Y, BZ), (X+60, Y, BZ), p['boomD']+BOOM_FIT),
           box(X-60, X+60, Y-SLIT/2, Y+SLIT/2, BZ-40, BZ)]
    for s in (-SCR_X, SCR_X):
        cut += [cyl((X+s, Y, BZ-SCR_Z), (X+s, Y+60, BZ-SCR_Z), D_CLR), cyl((X+s, Y-60, BZ-SCR_Z), (X+s, Y, BZ-SCR_Z), D_INS)]
    d['block'] = blk-add(*cut)
    d['pocket'] = prism_y(head(GAP, 30), Y-hw-GAP, Y+hw+GAP)        # 밑으로 뚫림 -> 블록을 밑에서 올려 넣음
    d['groove'] = cyl((0, Y, BZ), (500, Y, BZ), p['boomD']+2*GROOVE)
    d['pocketY'] = (Y-hw-GAP, Y+hw+GAP)
    return d

def main():
    src = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else DESK/'출력_STL_075_v2'
    dst = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else DESK/'출력_STL_075_v3'
    dst.mkdir(exist_ok=True)
    p = v3_params.read(); D = design(p)
    for f in sorted(src.glob('*.stl')):
        if not f.name.startswith('02_'): shutil.copy2(f, dst/f.name)
    raw = man(trimesh.load(next(src.glob('02_*+Y*'))))
    wing = raw-add(D['bores'], D['pocket'], D['groove'])
    save(wing, dst/'02_날개_오른쪽(+Y)_한덩어리_참고용_구멍있음_x0.75.stl')
    save(mir(wing), dst/'02_날개_왼쪽(-Y거울)_한덩어리_참고용_구멍있음_x0.75.stl')
    servo = man(trimesh.load(next(src.glob('04_*+Y*'))))
    cuts = [c or D['pocketY'][1] for c in CUTS]; ys = [0]+cuts+[800]
    rods = add(*[cyl((ROD[0], c-ROD[2], _midz(raw, c)), (ROD[0], c+ROD[2], _midz(raw, c)), ROD[1]) for c in cuts])
    w2 = wing-servo-rods
    for i in range(5):
        c = w2 ^ box(0, 600, ys[i], ys[i+1], -50, 200)
        save(c, dst/f'02_날개조각_오른쪽_{i+1}of5_세움_x0.75.stl', UP_R)
        save(mir(c), dst/f'02_날개조각_왼쪽_{i+1}of5_세움_x0.75.stl', UP_L)
    save(D['block'], dst/'20_붐날개_이음블록_PETG_같은것2개_x0.75.stl', UP_X)
    q = dict(p, cuts=cuts, rod=ROD, pocketY=D['pocketY'], fit=FIT)
    json.dump(q, open(sys.argv[3], 'w'), indent=1) if len(sys.argv) > 3 else None
def _midz(raw, y):
    s = raw ^ box(ROD[0]-.2, ROD[0]+.2, y-.2, y+.2, 0, 200); b = s.bounding_box(); return (b[2]+b[5])/2
if __name__ == '__main__': main()
