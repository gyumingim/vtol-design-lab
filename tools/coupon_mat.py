"""재료 시편 41 을 몸통과 같은 조건으로 뽑게 3mf 를 다시 만듦 (12-25 밤). 시편은 coupons.py, 막대 여분 1개씩과 버리는 상자 2개를 더함. python tools/coupon_mat.py <출력 폴더> <작업 폴더>
앞 파일: 층 사이 막대가 층마다 7.7초라 프린터가 20 mm/s 까지 늦췄음. 몸통은 지시 속도 100 / 200 mm/s, 층 시간 가운데 값 조각 2 = 33초, 조각 3 = 18초 (gcode_speed.py).
상자는 한 줄 벽을 천천히 (BOXV) 돌아 층 시간을 조각 2 만큼 늘림 → 막대가 식는 시간이 몸통과 같고 막대 속도는 안 늦춰짐. 조각 2 에 맞춤 = 더 오래 식는 쪽 = 더 약하게 나올 쪽 (안전한 쪽, 추정)."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M, coupons as C, numpy as np
BOX = '41_버리는상자_같은것2개_PLA.stl'; BOXV = 22; FAST = 60; ZN = (20, 52)      # 목 둘레 높이 (목 = z 31~41) 에서만 천천히, 나머지는 빨리 (잡는 끝은 안 부러지는 곳이라 시간만 줄임)
def box(): b = C.lay().bounding_box(); return M.box(-50, 50, -30, 30, 0, b[5]-b[2])
if __name__ == '__main__':
    src, d = pathlib.Path(sys.argv[1]), sys.argv[2]; M.save(box(), src/BOX, np.eye(3)); import make_3mf as K; P, w = K.P, K.w      # make_3mf 는 안 고침 (작업 목록만 바꿔 부름)
    n, (mat, pl) = next((k, v) for k, v in K.JOBS.items() if '재료시편' in k); b = P('41_버리는상자', dict(w(1, 0), top_shell_layers='0', bottom_shell_layers='0', outer_wall_speed=str(FAST), brim_width='4'), [(*ZN, dict(w(1, 0), outer_wall_speed=str(BOXV)))])
    K.JOBS = {n: (mat, [('층 사이 5 + 여분 1 (세움) · 층 안 3 + 여분 1 (눕힘) + 버리는 상자 2', [pl[0][1][0]]*6+[pl[0][1][-1]]*4+[b]*2), pl[1]])}; sys.argv = ['make_3mf', str(src), d]; K.main()
