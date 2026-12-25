"""4판 후보 계수표: aero_model_r4 로 s6_db.py 를 그대로 돌려 aero_db_r4_candidate.json 을 만듦 (3판 aero_db.json 은 안 건드림). 그 뒤 3판과 비교 -> results/s9_r4.json"""
import sys, os, json, pathlib, runpy
H = pathlib.Path(__file__).resolve().parent; OUT = H/'aero_db_r4_candidate.json'; os.environ['DBOUT'] = str(OUT); sys.path.insert(0, str(H))
import aero_model as m3, aero_model_r4 as m4; sys.modules['aero_model'] = m4
runpy.run_path(str(H/'s6_db.py'), run_name='__main__'); from aerolib import *
d = json.loads(OUT.read_text(encoding='utf8')); o = json.loads((H/'aero_db.json').read_text(encoding='utf8')); d['meta']['판번호'] = '4-후보'; d['meta']['판'] = '4판 후보 (시험에 안 씀, 확정 아님). 3판과 다른 점: 꼬리 판 실속을 부드럽게, 옆미끄럼 피치·롤 보정을 25~150도 RANS 로 다시 맞춤. 나머지는 3판 식'; d['crosswind_90deg']['설명_주의'] = 'RANS 칸의 모델_같은조건 은 3판 모델 값'; OUT.write_text(json.dumps(d, ensure_ascii=False), encoding='utf8')
A, B = np.array(d['alpha_deg']), np.array(d['beta_deg']); D = {k: np.array(d['static'][k])-np.array(o['static'][k]) for k in d['static']}; ia = (A >= -8) & (A <= 12); R = {}
for b in (5., 10., 15., 20., 30., 45., 60., 90.): j = int(np.where(B == b)[0][0]); i0 = int(np.where(A == 0)[0][0]); R[str(b)] = {k: dict(받음각0_3판=float(np.array(o['static'][k])[i0, j]), 받음각0_4판=float(np.array(d['static'][k])[i0, j]), 받음각_8에서12_가장큰변화=float(np.abs(D[k][ia, j]).max())) for k in ('Cm', 'Cl', 'Cn', 'CY')}
J = json.loads((RES/'s7_side90.json').read_text(encoding='utf8'))['점']; c = dict(propA=0., propA0=0., propN=0., propCN=0., misc=0.); ab = lambda p: (0., p) if p <= 90 else (180., 180.-p); K = {}
for n, q in J.items(): a3, a4 = (m.total(*ab(q['psi']), 32/3.6, cfg=c) for m in (m3, m4)); K[n] = {k: dict(RANS=q[k], 반폭=q[k+'_반폭'], 모델3판=a3[k], 모델4판후보=a4[k]) for k in ('Cm', 'Cl', 'Cn', 'CY') if k in q}
T_ = {f'{a:g},{b:g}': dict(Cm_3판=m3.total(a, b, V)['Cm'], Cm_4판=m4.total(a, b, V)['Cm']) for V in (19.17,) for a in (0., 4., 8.) for b in (10., 15., 20., 25., 30., 35., 45.)}
save('s9_r4.json', dict(stamp(), RANS비교=K, 칸별변화=R, 튐_69kmh=T_)); print(json.dumps(dict(칸=R, 튐=T_, 비교={n: v['Cm'] for n, v in K.items()}), ensure_ascii=False, indent=0)[:7000])
