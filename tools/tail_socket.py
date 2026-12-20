"""출력 몸통 (조각 3·4) 의 꼬리관 자리 응력 손 계산. python tools/tail_socket.py [결과 json]
하중 = 100 km/h 에서 수평·수직 꼬리에 법선력 계수 1.2 (페이지와 같은 나쁜 쪽 가정). 예전 1425 꼬리도 같은 식으로.
단면 = 저장할 STL 모양을 x 마다 잘라 벽 1줄 (0.5 mm) 만 남김 (채움 5 % 는 0 으로 봄). 꼬리관은 앞 칸막이 (x0+3) 와 뒤 속이 찬 곳 가운데 두 자리에서 받쳐짐 -> 관 굽힘은 뒤에서 최대, 앞에서 0 까지 곧게 줄고 나머지를 몸통이 받음. '관 없이' = 그 몫을 0 으로 본 가장 나쁜 값. 조각 3·4 는 x 축을 세워 뽑으므로 굽힘 당김 = 층 사이 당김.
강도 (가정, 시험편 아님): 층 사이 당김 20, 층 안 50 MPa. 허용 = 강도 / 2.5 = 8, 20 MPa."""
import sys, json, pathlib, math, numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M, v3_params
from shapely.geometry import Polygon; from shapely.ops import unary_union
Q = .5*1.225*(100/3.6)**2*1.2      # N/m2 x CN
def prop(g):      # 넓이, 중심, Iyy Izz Iyz (구멍 포함)
    A = Sy = Sz = Iy = Iz = Iyz = 0.
    for P in getattr(g, 'geoms', [g]):
        for r, s in [(P.exterior, 1)]+[(q, -1) for q in P.interiors]:
            c = np.array(r.coords); y, z = c[:-1].T; y1, z1 = c[1:].T; k = y*z1-y1*z; k = k*np.sign(k.sum())*s
            A += k.sum()/2; Sy += ((y+y1)*k).sum()/6; Sz += ((z+z1)*k).sum()/6; Iz += ((y*y+y*y1+y1*y1)*k).sum()/12; Iy += ((z*z+z*z1+z1*z1)*k).sum()/12; Iyz += ((y*z1+2*y*z+2*y1*z1+y1*z)*k).sum()/24
    cy, cz = Sy/A, Sz/A; return A, cy, cz, Iy-A*cz*cz, Iz-A*cy*cy, Iyz-A*cy*cz
def stress(g, My, Mz, full):      # My = 위아래 굽힘, Mz = 옆 굽힘 (N mm). 가장 큰 |응력|
    A, cy, cz, Iy, Iz, Iyz = prop(g); d = Iy*Iz-Iyz**2; pts = np.vstack([np.array(P.exterior.coords) for P in getattr(full, 'geoms', [full])]); y, z = pts[:, 0]-cy, pts[:, 1]-cz
    return float(np.abs(((My*Iz-Mz*Iyz)*z+(Mz*Iy-My*Iyz)*y)/d).max())
def sec(m, x):
    import trimesh; t = M._tm(m); s = t.section(plane_origin=[x, 0, 0], plane_normal=[1, 0, 0]); g = Polygon()
    if s is None: return g
    for l in sorted((Polygon(l[:, 1:]).buffer(0) for l in s.discrete), key=lambda q: -q.area): g = g.symmetric_difference(l)
    return g
def main():
    p = v3_params.read(); t = p['tail']; mr = p['L']; x0 = mr-p['tbIn']; FP, COL, _, _ = M.fuselage(p, M.SRC)
    L = dict(예전=dict(SH=.405*.105, xH=911.25-75-.0, SV=.21*.1125, xV=830.6, zV=159.), 새=dict(SH=.525*.1125, xH=t['xTE']-.75*112.5, SV=.28125*.1425, xV=t['xTE']-.75*142.5, zV=t['zTop']-140.6)); L['예전']['xH'] = 915-.75*105
    out = {}
    for k, l in L.items():
        FH, FV = Q*l['SH'], Q*l['SV']; o = dict(수평꼬리힘N=FH, 수직꼬리힘N=FV, 몸통끝_위아래Nm=FH*(l['xH']-mr)/1e3, 몸통끝_옆Nm=FV*(l['xV']-mr)/1e3, 관앞끝_위아래Nm=FH*(l['xH']-x0)/1e3, 관앞끝_옆Nm=FV*(l['xV']-x0)/1e3, 비틀림Nm=FV*(l['zV']-46.5)/1e3)
        M0 = math.hypot(o['몸통끝_위아래Nm'], o['몸통끝_옆Nm']); F0 = math.hypot(FH, FV); Ls = mr-M.X_SOLID; q = 4*F0/Ls+6*M0*1e3/Ls**2; o.update(입술쪽_최대선하중Nmm=q, 관누름MPa=q/22, 입술고리당김MPa=q/2/1.0)      # 뒤 78 mm (속이 찬 곳) 만 받는 것으로. 고리 = 벽 2줄 x 0.5 mm
        o = {a: round(b, 2) for a, b in o.items()}; o['단면'] = []
        for x in [284, 288, 295, 310, 330, 345, 360, 380, 400, 420, 440, 455, 463, 467, 480, 500, 520, 540, 549, 555, 570, 590, 610, 625]:
            g = sec(FP[1] if x < M.BCUT[2] else FP[2] if x < M.BCUT[3] else FP[3], x); W = lambda w: unary_union([P.difference(P.buffer(-w)) for P in getattr(g, 'geoms', [g]) if P.area > 2]); a, b = FH*(l['xH']-x), FV*(l['xV']-x)
            xr, xf = (mr+M.X_SOLID)/2, x0+3; tb = lambda F, xq: 0 if x < xf else F*(xq-xr)*(x-xf)/(xr-xf) if x < xr else .9*F*(xq-x); a2, b2 = a-tb(FH, l['xH']), b-tb(FV, l['xV'])      # 뒤 속이 찬 곳: 관이 90 % (굽힘 강성 비, 관 2.6e8 / 몸통 벽 1줄 약 2e7 N mm2)
            o['단면'].append([x, round(W(.5).area), round(stress(W(.5), a, b, g), 1), round(stress(W(.5), a2, b2, g), 1), round(stress(W(1.), a2, b2, g), 1), round(stress(g, a2, b2, g), 1)])
        out[k] = o; print(k, {a: b for a, b in o.items() if a != '단면'}); print('  x, 벽 1줄 mm2, 관 없이·벽 1줄 MPa, 벽 1줄, 벽 2줄, 속이 찼을 때'); [print('  ', r) for r in o['단면']]
    if len(sys.argv) > 1: json.dump(dict(out, 허용='층 사이 8, 층 안 20 MPa (강도 20 / 50 가정, 2.5 로 나눔)'), open(sys.argv[1], 'w', encoding='utf8'), ensure_ascii=False, indent=1)
if __name__ == '__main__': main()
