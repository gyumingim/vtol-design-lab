"""집에서 하는 시험 조각과 구멍 안내 -> stl/TEST_glue.stl, JIG_bush8.stl, out/test.json. python make_test.py
시험 1 (풀, 카본-PLA): Ø28/26 자투리 관에 지렛대 고리를 길이 3 mm 만 붙이고 200 mm 끝에 추를 닮. 비틀림 전단만 걸림: tau = 2 T / (pi d^2 L).
시험 2 (C45 비틀림 확인): 완성한 C45 와 꼬리관을 진짜 옆판 두 장에 조립하고, 한 판은 책상에 물리고 다른 판에 지렛대를 달아 500 mm 끝에 추를 닮. 53 N·m = 1.2 x 44.
시험 3 (예비 꼬리관 비틀기): 비행용과 똑같이 만든 토막에 가로 핀 두 개를 끼우고 쇠판 두 장으로 서로 거꾸로 비틂. 풀이 떨어진 채 착지 56 x 2.0 = 112 N·m (69 x 1.2 = 82.8 보다 큼)."""
import sys, json; from jcom import *; Q = C['c45']; PN = Q['pins']; g_ = 9.81
D, Lg, AR, T_ = 28., 3., 200., 10.; tau = lambda kg: 2*kg*g_*AR/(np.pi*D**2*Lg); R3 = np.eye(3)
if 'calc' not in sys.argv:
    body = m3.Manifold.batch_hull([cyl((0, 0, 0), (0, 0, T_), 46), cyl((AR, 0, 0), (AR, 0, T_), 18)])
    save('TEST_glue', one(body-add(cyl((0, 0, -1), (0, 0, T_+1), D+.3), cyl((0, 0, Lg), (0, 0, T_+1), D+3), cyl((AR, 0, -1), (AR, 0, T_+1), 6))), R3, [('hub', cyl((0, 0, 0), (0, 0, T_), 44), 'solid')])
    save('JIG_bush8', cyl((0, 0, 0), (0, 0, 3), 18)+cyl((0, 0, 0), (0, 0, 21.5), 8.1)-cyl((0, 0, -1), (0, 0, 30), 3.3), R3, [])      # 옆판의 핀 구멍 (Ø8.2) 에 끼우는 드릴 안내. 턱이 바깥 덧판 (y 34.5~35) 에 닿고 끝은 관 1 mm 앞
kg = lambda T, a=.5: round(T/g_/a, 1)
O = dict(glue=dict(area_mm2=round(np.pi*D*Lg), arm_mm=AR, kg_allow_2p5=round(2.5/tau(1), 1), kg_pass_5=round(5/tau(1), 1)), twist=dict(arm_mm=500, kg_44=kg(44), kg_proof_53=kg(44*1.2)), tube=dict(arm_mm=750, T=112, kg=kg(112, .75), steps=[[T_, kg(T_, .75)] for T_ in (53, 82.8, 112)])); (HERE/'out/test.json').write_text(json.dumps(O, ensure_ascii=False, indent=1), encoding='utf8'); print(O)
