"""날개 조각 맞댐 이음 (에폭시만 / 에폭시 + 유리섬유 띠) 당김 시편. python tools/joint_coupon.py [출력 폴더] → STL 3개 + 3mf (프린터로 보내지 않음).
기둥 12 x 10 (모서리 R 2) x 30 = 날개와 같은 출력 (벽 1줄, 위아래 2겹, 자이로이드 5 %). 고리 = 꽉 채움, Ø8.5 구멍. 위 짝은 맞댈 면이 맨 위 (천장 2겹), 아래 짝은 맞댈 면이 판 바닥 = 날개 이음과 같은 짝.
맞춤대 = V 홈 (기둥의 두 옆면만 닿음, 이음 자리는 파여 있어 풀이 안 묻음)."""
import sys, os, json, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M, make_3mf as K, numpy as np, manifold3d as m3, math
A, B, R, LP, FL = 12., 10., 2., 30., 8.; BW, BT, ZT = 28., 14., 64.; HZ, HD = 50., 8.5
def rr(a, b, r, z0, z1): s = m3.CrossSection.square((a-2*r, b-2*r), True).offset(r, m3.JoinType.Round, circular_segments=48); return m3.Manifold.extrude(s, z1-z0).translate([0, 0, z0])
def post(): return M.add(rr(A, B, R, 0, LP+.01), m3.Manifold.batch_hull([rr(A, B, R, LP, LP+.01), rr(BW, BT, R, LP+FL, LP+FL+.01)]), rr(BW, BT, R, LP+FL, ZT))-m3.Manifold.cylinder(BT+4, HD/2, HD/2, 64, True).rotate([90, 0, 0]).translate([0, 0, HZ])
def jig(L=54., clr=.0):      # V 홈 (90도), 가운데 26 mm 는 1.5 mm 더 파임 (풀·띠가 안 닿음). 기둥을 45도 돌려 모서리로 앉힘
    b = M.box(-13, 13, 0, L, 0, 14); v = m3.Manifold.cube([30, L+2, 30]).rotate([0, -45, 0]).translate([0, -1, 5]); w = m3.Manifold.cube([30, 28, 30]).rotate([0, -45, 0]).translate([0, L/2-14, 2.9]); return b-v-w
def parts(): p = post(); return {'42_이음시편_위짝_맞댈면이위': p.rotate([180, 0, 0]).translate([0, 0, ZT]), '42_이음시편_아래짝_맞댈면이바닥': p, '42_이음시편_맞춤대': jig()}
if __name__ == '__main__':
    d = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else 'results_2m/joint_coupon').resolve(); d.mkdir(parents=True, exist_ok=True); w = pathlib.Path(os.environ.get('SC', d))/'coupon_w'; w.mkdir(exist_ok=True)
    for n, m in parts().items(): M.tm(m).export(d/f'{n}.stl'); print(n, round(m.volume()), m.bounding_box())
    per = 2*(A-2*R+B-2*R)+2*math.pi*R; ar = A*B-(4-math.pi)*R*R; sh = 2*(A-2*R+B-2*R)+2*math.pi*(R-.245); print('둘레', round(per, 1), '껍질 가운데 둘레', round(sh, 1), '넓이', round(ar, 1)); b = dict(brim_width='6')
    pl = [('이음 시편 6쌍 (위짝 6 + 아래짝 6) + 맞춤대 2', [K.P('42_이음시편_위짝', b, [(0, ZT-LP+2, K.w(4, 100))])]*6+[K.P('42_이음시편_아래짝', b, [(LP-2, ZT, K.w(4, 100))])]*6+[K.P('42_이음시편_맞춤대', dict(K.w(2, 15), brim_width='3'))]*2)]
    pr = K.project('PLA', w)[0]; info = K.build(d, w/'c.in.3mf', pl, pr); r = K.cli(['--slice', '0', '--arrange', '0', '--orient', '0', '--export-3mf', 'c.3mf', 'c.in.3mf'], w); print(r.returncode, (r.stdout+r.stderr)[-300:].decode('utf8', 'replace'))
    f = w/'c.3mf'; (d/'이음시편_PLA.3mf').write_bytes(f.read_bytes())
