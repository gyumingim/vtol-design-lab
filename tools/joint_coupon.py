"""날개 조각 맞댐 이음 (에폭시만 / 에폭시 + 유리섬유 띠) 당김 시편. python tools/joint_coupon.py [출력 폴더] → STL 4개 + 3mf (프린터로 보내지 않음).
기둥 12 x 10 (모서리 R 2) x 30 = 날개와 같은 출력 (벽 1줄, 위아래 2겹, 자이로이드 5 %). 위 짝은 맞댈 면이 맨 위 (천장 2겹), 아래 짝은 맞댈 면이 판 바닥 = 날개 이음과 같은 짝. 통짜 = 이음 없이 60 mm (PLA 만의 한계를 재는 비교용).
고리 = 꽉 채움 20 x 12 x 26, 구멍 가운데 Ø8.5 이고 양쪽 입구로 갈수록 넓어짐 (봉이 두께 한가운데에만 닿음 → 줄이 가운데로 옴).
맞춤대 = V 홈 (기둥의 두 옆면만 닿음), 이음 자리는 파여 있어 풀이 안 묻음. 홈 바닥 높이 10 → 고리가 책상에서 7 mm 위. (12-25 독립 검사 뒤 고침)"""
import sys, os, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M, make_3mf as K, numpy as np, manifold3d as m3, math
A, B, R, LP, FL = 12., 10., 2., 30., 4.; BW, BT, ZT = 20., 12., 56.; HZ, HD, HF = 45., 8.5, 1.5; JZ, JL = 10., 54.
def rr(a, b, r, z0, z1): s = m3.CrossSection.square((a-2*r, b-2*r), True).offset(r, m3.JoinType.Round, circular_segments=48); return m3.Manifold.extrude(s, z1-z0).translate([0, 0, z0])
def hole():      # 가운데가 가장 좁은 구멍 (양쪽 입구 Ø8.5 + 2 x 1.5)
    c = lambda a, b, h: m3.Manifold.cylinder(h, a/2, b/2, 64); return M.add(c(HD, HD+2*HF, BT/2+.01), c(HD, HD+2*HF, BT/2+.01).rotate([180, 0, 0]), c(HD, HD, 1., ).translate([0, 0, -.5])).rotate([90, 0, 0]).translate([0, 0, HZ])
def post(): return M.add(rr(A, B, R, 0, LP+.01), m3.Manifold.batch_hull([rr(A, B, R, LP, LP+.01), rr(BW, BT, R, LP+FL, LP+FL+.01)]), rr(BW, BT, R, LP+FL, ZT))-hole()
def whole(): p = post(); return M.add(p.translate([0, 0, LP+ZT-LP]), p.rotate([180, 0, 0]).translate([0, 0, ZT]), rr(A, B, R, ZT-1, ZT+1))
def jig():
    v = lambda L, y, z: m3.Manifold.cube([40, L, 40]).rotate([0, -45, 0]).translate([0, y, z]); return M.box(-12, 12, 0, JL, 0, JZ+8)-v(JL+2, -1, JZ)-v(28, JL/2-14, JZ-2.1)
def parts(): p = post(); return {'42_이음시편_위짝_맞댈면이위': p.rotate([180, 0, 0]).translate([0, 0, ZT]), '42_이음시편_아래짝_맞댈면이바닥': p, '42_이음시편_통짜_이음없음': whole(), '42_이음시편_맞춤대': jig()}
if __name__ == '__main__':
    d = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else 'results_2m/joint_coupon').resolve(); d.mkdir(parents=True, exist_ok=True); w = pathlib.Path(os.environ.get('SC', d))/'coupon_w'; w.mkdir(exist_ok=True)
    for n, m in parts().items(): M.tm(m).export(d/f'{n}.stl'); print(n, '부피', round(m.volume()), '크기', np.round(m.bounding_box(), 2).tolist(), '덩어리', len(m.decompose()))
    # 맞춤대에 놓았을 때: 기둥을 45도 돌려 두 옆면이 홈에 닿게
    c = 1/math.sqrt(2); q = post().rotate([0, 0, 45]).rotate([90, 0, 0]); q = q.translate([(A-B)/2*c, 0, JZ+(A+B)/2*c]); q2 = q.mirror([0, 1, 0]).translate([0, JL/2, 0]); q1 = q.translate([0, JL/2, 0]); 
    for a in (q1, q2): print('맞춤대와 겹침 mm3', round((a ^ jig()).volume(), 2), '책상에서 높이 mm', round(a.bounding_box()[2], 2), '틈', round(a.min_gap(jig(), 2.), 3), a.bounding_box()[1::3])
    F = 440.; tm = BT/2; Wn = (BW-HD)*BT-2*HF*BT/2; e = ZT-HZ-HD/2; print('고리 (440 N = 45 kg): 옆 살', round(F/Wn, 1), 'MPa, 구멍 가장자리 3배로', round(3*F/Wn, 1), '/ 20, 위 다리 휨', round(F*(HD+e/2)/8/((BT-HF)*e*e/6), 1), '/ 45, 찢김 전단', round(F/2/(e*(BT-HF)), 1))
    per = 2*(A-2*R+B-2*R)+2*math.pi*R; print('둘레', round(per, 1)); b = dict(brim_width='5'); S = K.w(4, 100); H = ZT-LP+2
    pl = [('이음 시편: 위짝 6 + 아래짝 6 + 통짜 3 + 맞춤대 3', [K.P('42_이음시편_위짝', b, [(0, H, S)])]*6+[K.P('42_이음시편_아래짝', b, [(LP-2, ZT, S)])]*6+[K.P('42_이음시편_통짜', b, [(0, H, S), (2*ZT-H, 2*ZT, S)])]*3+[K.P('42_이음시편_맞춤대', dict(K.w(2, 10), brim_width='3'))]*3)]
    pr = K.project('PLA', w)[0]; K.build(d, w/'c.in.3mf', pl, pr); r = K.cli(['--slice', '0', '--arrange', '0', '--orient', '0', '--export-3mf', 'c.3mf', 'c.in.3mf'], w); print(r.returncode); (d/'이음시편_PLA.3mf').write_bytes((w/'c.3mf').read_bytes())
