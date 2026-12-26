"""행정 56 mm 다리 (LANDING_LOADS.md) 의 틀·08 을 새 하중으로: fea_local 의 leg / corner 를 그대로 쓰고 경우만 바꿈. 발 하나 157 N·끌림 63 N·가로대 높이 굽힘 6.4 N·m (판정 경우의 최대) = 눌림 41 mm 에서 8.73 g 꼴. 20 mm 는 중간 순간용 단위 힘.
python tools/fea_leg56.py leg h=3 | corner h=1.5 [--cut]. FEA_WORK 의 geom.pkl 이 새 모양이어야 함. 계산값."""
import sys, pathlib, runpy; sys.path.insert(0, str(pathlib.Path(__file__).parent)); import fea_core as C, pickle
assert pickle.load(open(C.WORK/'geom.pkl', 'rb'))['meta']['SUS']['st'] == 56.; ng = 157*4/((6.976+C.PAY)*C.G0); g5 = 133*4/((6.976+C.PAY)*C.G0); C.LAND.clear(); C.REAL.clear(); PY = C.PAY
C.LAND.update({'판정 곧게': (ng, 0., 0., '4', 41., PY), '판정 발 마찰 옆 0.4': (ng, 0., .4, '4', 41., PY), '판정 발 마찰 뒤쪽 0.4': (ng, .4, 0., '4', 41., PY), '판정 발 마찰 앞쪽 0.4': (ng, -.4, 0., '4', 41., PY)})
import os; os.environ.get('PRE') and C.LAND.update({'판정 조임만': (.05, 0., 0., '4', 40.99, PY)})      # 나사 조임만 (발 힘은 거의 0)
if 'leg' in sys.argv: C.LAND.update({f'중간 {n}': (ng*.7, a, b, '4', 20., PY) for n, a, b in (('곧게', 0., 0.), ('옆', 0., .4), ('뒤쪽', .4, 0.), ('앞쪽', -.4, 0.))})
C.REAL.update({'참고 5 km/h 마찰 0.7 옆': (g5, 0., .7, '4', 25., PY), '참고 5 km/h 마찰 0.7 뒤쪽': (g5, .7, 0., '4', 25., PY)})
if 'ecc' in sys.argv:      # 발 원판 Ø34 의 닿는 끝 (중심에서 15.5 mm) 에 누름이 다 걸림, 끌림 굽힘과 더해지는 쪽: 157 N x 15.5 = 2.43 N·m. 마찰 0.4 에서 팔을 15.5/0.4 늘린 것과 같음 (0.7 참고도 같은 팔 = 나쁜 쪽)
    sys.argv.remove('ecc'); X0 = pickle.load; pickle.load = lambda *a, **k: (lambda d: (d['meta'].update(UG=d['meta']['UG']+15.5/.4) if isinstance(d, dict) and 'meta' in d else None, d)[1])(X0(*a, **k)); [C.LAND.pop(k) for k in list(C.LAND) if '중간' in k]
C.REAL.update({f'참고 돌·턱 가로대 8.5 Nm {n}': (ng, a, b, '4', 41., PY) for n, a, b in (('옆', 0., .53), ('뒤쪽', .53, 0.), ('앞쪽', -.53, 0.))} if 'sub' in sys.argv or 'corner' in sys.argv else {})      # 발이 돌이나 턱에 걸림: 157 N x .53 x 101.75 mm = 8.5 N·m
SB = 'sub' in sys.argv; SB and sys.argv.remove('sub'); T = 'fea_leg_sub.py' if SB else 'fea_corner_thick.py' if 'corner' in sys.argv else 'fea_local.py'; f = str(pathlib.Path(__file__).with_name(T)); sys.argv[0] = f; print('g', round(ng, 2), round(g5, 2)); runpy.run_path(f, run_name='__main__')
