"""집에서 하는 시험 조각과 구멍 안내 -> stl/TEST_glue.stl, JIG_bush10.stl, PIN_plug.stl, out/test.json. python make_test.py
시험 1 (풀, 카본-PLA): Ø28/26 자투리 관에 지렛대 고리를 길이 3 mm 만 붙이고 200 mm 끝에 추를 닮. 비틀림 전단만 걸림: tau = 2 T / (pi d^2 L).
시험 2 (C45 비틀림): 진짜 C45 하나를 판자 두 장 사이에 나사로 물리고 500 mm 끝에 추를 닮."""
import sys, json; from jcom import *; Q = C['c45']; PN = Q['pins']; g_ = 9.81
D, Lg, AR, T_ = 28., 3., 200., 10.; tau = lambda kg: 2*kg*g_*AR/(np.pi*D**2*Lg); R3 = np.eye(3)
if 'calc' not in sys.argv:
    body = m3.Manifold.batch_hull([cyl((0, 0, 0), (0, 0, T_), 46), cyl((AR, 0, 0), (AR, 0, T_), 18)])
    save('TEST_glue', one(body-add(cyl((0, 0, -1), (0, 0, T_+1), D+.3), cyl((0, 0, Lg), (0, 0, T_+1), D+3), cyl((AR, 0, -1), (AR, 0, T_+1), 6))), R3, [('all', box((-30, -30, 0), (AR+20, 30, T_)), 'solid')])
    save('JIG_bush10', cyl((0, 0, 0), (0, 0, 3), 18)+cyl((0, 0, 0), (0, 0, 15), PN['hole']-.15)-cyl((0, 0, -1), (0, 0, 20), 3.3), R3, [])
    save('PIN_plug', cyl((0, 0, 0), (0, 0, PN['plug']), 7.8), R3, [('all', box((-9, -9, 0), (9, 9, 60)), 'solid')])
kg = lambda T, a=.5: round(T/g_/a, 1)
O = dict(glue=dict(area_mm2=round(np.pi*D*Lg), arm_mm=AR, kg_allow_2p5=round(2.5/tau(1), 1), kg_pass_5=round(5/tau(1), 1)), twist=dict(arm_mm=500, kg_44=kg(44), kg_69=kg(69), kg_pass_83=kg(69*1.2))); (HERE/'out/test.json').write_text(json.dumps(O, ensure_ascii=False, indent=1), encoding='utf8'); print(O)
