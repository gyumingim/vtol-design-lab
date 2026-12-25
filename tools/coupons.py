"""재료 시편 3가지 (집 도구: 물통 + 여행용 손저울). python tools/coupons.py <출력 폴더>  (make_v3 이 부름)
세기 MPa = 끊긴 무게 kg x 9.81 / 목 넓이 mm2. 목을 작게 해서 층 사이 20 / 층 안 45 / 접착 5 MPa 가 모두 20~23 kg 이 되게 함."""
import sys, math, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M, numpy as np, manifold3d as m3
A_LAY = (4.0, 2.5); A_IN = (2.5, 2.0); A_GLU = (4.0, 5.0)      # 층 사이 목 (폭, 두께) / 층 안 목 (폭, 두께) / 접착 (겹침 길이, 폭) x 두 면
KG = {'층 사이 20 MPa': 20*A_LAY[0]*A_LAY[1]/9.81, '층 안 45 MPa': 45*A_IN[0]*A_IN[1]/9.81, '접착 5 MPa': 5*2*A_GLU[0]*A_GLU[1]/9.81}
def _dog(w, wn, L, gauge, end):      # 막대 윤곽 (x = 길이, 가운데 0). 끝 덩이 -> 목은 둥글게
    h = L/2; g = gauge/2; x = np.linspace(g, h-end, 30); y = wn/2+(w-wn)/2*((x-g)/(h-end-g))**2; up = [(h, w/2)]+[(a, b) for a, b in zip(x[::-1], y[::-1])]; up += [(-a, b) for a, b in up[::-1]]
    return up+[(a, -b) for a, b in up[::-1]]
def _ex(q, t): return m3.Manifold.extrude(m3.CrossSection([[tuple(map(float, a)) for a in q]], m3.FillRule.NonZero), t)
def _hole(x, d, t, land=.3, ang=35.):      # 12-25 밤: 가운데 (두께 한가운데 land mm) 만 d 로 좁고 양쪽 입구가 넓은 구멍. 고리가 저절로 두께 한가운데에 걸림 (치우치면 목에 굽힘이 더해져 거짓 불합격: 0.5 mm 에 겉면 응력 약 2배까지)
    h = (t-land)/2; r = d/2+h*math.tan(math.radians(ang)); c = lambda z, l, a, b: m3.Manifold.cylinder(l, a, b, 64).translate([x, 0, z]); return M.add(c(h-.01, land+.02, d/2, d/2), c(0, h, r, d/2), c(h+land, h, d/2, r), c(-1, 1.01, r, r), c(t-.01, 1.01, r, r))
def lay():      # 층 사이: 세워 뽑음 (z = 당기는 쪽). 목 4 x 2.5, 끝 16 x 8, 구멍 6.5
    L = 72.; a = _ex(_dog(16, A_LAY[0], L, 10, 16), 8).translate([0, 0, -4]); b = _ex(_dog(8, A_LAY[1], L, 10, 16), 16).translate([0, 0, -8]).rotate([90, 0, 0]); return ((a ^ b)-M.add(*[_hole(s*(L/2-8), 6.5, 8).translate([0, 0, -4]) for s in (1, -1)])).rotate([0, -90, 0])
def inl():      # 층 안: 눕혀 뽑음. 목 2.5 x 2 (두께 = 출력 높이)
    L = 90.; return _ex(_dog(18, A_IN[0], L, 14, 18), A_IN[1])-M.add(*[_hole(s*(L/2-9), 6.5, A_IN[1]) for s in (1, -1)])
def glue():      # 접착: 두 갈래 (틈 4.3) 사이에 혀 (두께 4) 를 4 mm 만 넣어 양면 접착. 눕혀 뽑음, 붙는 면 = 세로 벽 (몸통 고리와 같음)
    h = A_GLU[1]; ov = A_GLU[0]; f = M.add(M.box(-46, -8, -8, 8, 0, h), M.box(-10, 0, 2.15, 6, 0, h), M.box(-10, 0, -6, -2.15, 0, h))-_hole(-38, 6.5, h); t = M.add(M.box(-ov, 14, -2, 2, 0, h), M.box(12, 46, -8, 8, 0, h))-_hole(38, 6.5, h)-M.add(*[M.box(0, .6, s*2-.3, s*2+.3, -1, h+1) for s in (1, -1)]); return f, t      # 혀 옆 홈 = 4 mm 표시 (홈까지 넣음)
def parts():      # 층 사이 5 + 여분 1, 층 안 3 + 여분 1
    f, t = glue(); return {'41_시편1_층사이_세움_같은것6개_PLA.stl': lay(), '41_시편2_층안_눕힘_같은것4개_PLA.stl': inl(), '41_시편3_접착_갈래_같은것5개_PLA.stl': f, '41_시편3_접착_혀_같은것5개_PLA.stl': t}
def save_all(dst):
    for n, m in parts().items(): M.save(m, dst/n, np.eye(3))
if __name__ == '__main__':
    d = pathlib.Path(sys.argv[1]); save_all(d); print({k: round(v, 1) for k, v in KG.items()}); z = lay().bounding_box(); zs = (z[2]+z[5])/2; s = lay() ^ M.box(-20, 20, -20, 20, zs-.05, zs+.05); print('층 사이 목 넓이', round(s.volume()/.1, 2)); b = inl() ^ M.box(-.05, .05, -20, 20, -1, 9); print('층 안 목 넓이', round(b.volume()/.1, 2)); f, t = glue(); print('혀와 갈래 겹침', (f^t).volume(), '틈', round(f.min_gap(t, 5), 3))
