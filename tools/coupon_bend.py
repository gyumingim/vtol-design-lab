"""벽 굽힘 시편 (몸통과 같은 벽 3줄 1.32 mm 를 세워 뽑아 층 사이로 굽혀 부러뜨림) + 받침 + 누름대. python tools/coupon_bend.py <출력 폴더> [3mf 작업 폴더]
네 점 굽힘: 받침 이 사이 SPAN, 누름 이 사이 IN. 가운데 IN 안은 굽힘이 고르니 가장 약한 층에서 부러짐.
겉면 응력 MPa = 3 x 9.81 x kg x A / (폭 x 두께^2), A = (SPAN - IN)/2."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M, numpy as np, manifold3d as m3
T, W, SPAN, IN = 1.32, 30.0, 44.0, 16.0      # 벽 두께 (몸통 벽 3줄 실제값), 폭, 바깥·안쪽 이 사이
R, FOOT, Z0, END = 2.0, (8.0, 4.0), 11.0, 6.0      # 이 둥글기, 발 (두께, 높이), 발 밑에서 받침 이까지, 받침 이 밖 남는 길이
A = (SPAN-IN)/2; H = Z0+SPAN+END; BZ = 10.0      # BZ = 받침 바닥에서 판 밑면까지
def mpa(kg, t=T, w=W): return 3*9.81*kg*A/(w*t*t)
def kg(s, t=T, w=W): return s*w*t*t/(3*9.81*A)
def _ex(q, y0, y1):      # x-z 윤곽을 y 로 뽑음
    q = np.array(q, float); a = np.sum(q[:, 0]*np.roll(q[:, 1], -1)-np.roll(q[:, 0], -1)*q[:, 1]); q = q if a > 0 else q[::-1]
    return m3.Manifold.extrude(m3.CrossSection([[tuple(p) for p in q]]), y1-y0).rotate([90, 0, 0]).translate([0, y1, 0])
def plate():      # 세워 뽑음 (z = 층 쌓는 쪽 = 굽는 길이). 발은 45도로 벽까지 좁아지고 받침 이 전에 끝남
    a, b, t = FOOT[0]/2, FOOT[1], T/2; return _ex([(-a, 0), (a, 0), (a, b), (t, b+a-t), (t, H), (-t, H), (-t, b+a-t), (-a, b)], -W/2, W/2)
def _nose(x, z, up, y0, y1, root):      # 둥근 이: 꼭대기 (x, z), 뿌리 높이 root
    c = z-R if up else z+R; th = np.linspace(0, np.pi, 25); s = 1 if up else -1; return _ex([(x+R*np.cos(k), c+s*R*np.sin(k)) for k in th]+[(x-R, root), (x+R, root)], y0, y1)
YG = W/2+.6      # 판 옆 안내벽 안쪽
def frame():
    x0, B = SPAN/2, M.box; o = []
    for s in (1, -1): o += [B(*sorted((s*(x0-4), s*(x0+14))), -30, 30, 0, 5), _nose(s*x0, BZ, True, -YG-1, YG+1, 4.9)]
    for s in (1, -1): y = sorted((s*YG, s*(YG+3))); o += [B(-x0-4, x0+4, *y, 0, 6)]+[B(*sorted((k*(IN/2+R+.4), k*(x0+4))), *y, 0, 21) for k in (1, -1)]
    o += [B(x0+END+.4, x0+END+3.4, -12, 12, 0, 14)]      # 판 위 끝이 닿는 멈춤
    return M.add(*o)
def yoke():      # 쓰는 방향 (이가 아래). 뽑을 때는 뒤집음. 줄 홈 = y ±24
    z = BZ+T; b = M.box(-IN/2-R, IN/2+R, -28, 28, z+4, z+14); n = [_nose(s*IN/2, z, False, -YG+.3, YG-.3, z+4.1) for s in (1, -1)]
    return M.add(b, *n)-M.add(*[M.box(-20, 20, s*24-1.5, s*24+1.5, z+12, z+20) for s in (1, -1)]+[M.box(k*(IN/2+R)-1.2, k*(IN/2+R)+1.2, s*24-1.5, s*24+1.5, z, z+20) for s in (1, -1) for k in (1, -1)])
def box(): return M.box(-60, 60, -35, 35, 0, H)      # 버리는 상자 (한 줄 벽, 속·뚜껑 없음): 층마다 시간을 늘려, 프린터가 시편을 몸통보다 느리고 뜨겁게 뽑지 않게 함
NAME = ('42_시편4_벽굽힘_세움_같은것5개_PLA.stl', '42_시편4_굽힘받침_PLA.stl', '42_시편4_굽힘누름대_PLA.stl', '42_시편4_버리는상자_같은것2개_PLA.stl')
def parts(): return dict(zip(NAME, (plate(), frame(), yoke().rotate([180, 0, 0]).translate([0, 0, BZ+T+14]), box())))
def laid(): return plate().rotate([0, 90, 0]).translate([-(Z0+SPAN/2), 0, BZ+T/2])      # 시험하는 자리 (발 = -x 쪽, 이 두 개 가운데 = x 0)
def save_all(dst):
    for n, m in parts().items(): M.save(m, dst/n, np.eye(3))
BOXV = 29      # v2 (12-25 밤): 상자를 천천히 돌아 부러질 자리 (z 18~48) 의 층 시간을 몸통 2 (약 33초) 로. v1 은 100 mm/s, 15초
def slice3mf(src, d):      # make_3mf 는 구조 담당 파일이라 안 고치고, 작업 목록만 바꿔 부름. 프리셋·필라멘트 = 몸통 3mf 와 같은 것
    import make_3mf as K; P, w = K.P, K.w
    K.JOBS = {'PLA_0_먼저_벽굽힘시편_v2': ('PLA', [('벽 굽힘 5 (세움, 몸통 2 설정 + 벽 3줄) + 버리는 상자 2', [P('42_시편4_벽굽힘', dict(K.SU2, **w(3)))]*5+[P('42_시편4_버리는상자', dict(w(1, 0), top_shell_layers='0', bottom_shell_layers='0', outer_wall_speed='60'), [(18, 48, dict(w(1, 0), outer_wall_speed=str(BOXV)))])]*2),
        ('굽힘 받침 + 누름대', [P('42_시편4_굽힘받침', dict(w(3, 15), brim_width='3')), P('42_시편4_굽힘누름대', dict(w(4, 25), brim_width='3'))])])}
    sys.argv = ['make_3mf', str(src), str(d)]; K.main()
if __name__ == '__main__':
    d = pathlib.Path(sys.argv[1]); save_all(d); p, f, y = laid(), frame(), yoke(); print('A', A, 'H', H, 'kg/20MPa', round(kg(20), 3), 'MPa/kg', round(mpa(1), 3))
    for n, m in parts().items(): print(n, m.decompose().__len__(), '덩이', np.round(np.array(m.bounding_box()), 2), round(m.volume()/1000, 1), 'cm3')
    print('겹침 판-받침', (p^f).volume(), '판-누름대', (p^y).volume(), '받침-누름대', (f^y).volume(), '누름대 4 mm 내려갈 때', (f^y.translate([0, 0, -4])).volume()); print('틈 받침-누름대', round(f.min_gap(y, 5), 2))
    if len(sys.argv) > 2: slice3mf(d, sys.argv[2])
