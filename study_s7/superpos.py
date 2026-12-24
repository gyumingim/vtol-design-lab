"""겹침 확인: 저장된 몸통 마디 변위 (fea_body --var=카본다리 의 pkl) 로 푼 착지 하나를 다른 착지들의 조합으로 재현. 새 풀이 없음. python study_s7/superpos.py <pkl> -> study_s7/superpos.json"""
import sys, json, pickle, gc, datetime, pathlib, numpy as np
d = pickle.load(open(sys.argv[1], 'rb')); k0 = [k for k in d if isinstance(d[k], dict)][0] if not isinstance(d, (list, tuple)) else 0
P = d[k0]; U = {}
for k in list(P): u = np.asarray(P[k][2], np.float64); U[k] = u-u.mean(0); P[k] = None
del d, P; gc.collect(); O = {}
def rel(t, w): r = sum(a*U[k] for k, a in w.items()); e = r-U[t]; return dict(무게={k: round(float(a), 3) for k, a in w.items()}, 오차_RMS_퍼센트=round(100*float(np.sqrt((e**2).sum()/(U[t]**2).sum())), 2), 최대점오차_퍼센트=round(100*float(np.linalg.norm(e, axis=1).max()/np.linalg.norm(U[t], axis=1).max()), 2))
s, r, f, r0, f0 = '네 발 15.6 g 곧게 + 짐', '네 발 15.6 g + 뒤로 끌림 0.4 + 짐', '네 발 15.6 g + 앞으로 끌림 0.4 + 짐', '네 발 15.6 g + 뒤로 끌림 0.4', '네 발 15.6 g + 앞으로 끌림 0.4'
O['곧게+짐 = (뒤로+앞으로)/2'] = rel(s, {r: .5, f: .5}); O['뒤로+짐 = 뒤로 + (앞으로+짐 - 앞으로)'] = rel(r, {r0: 1, f: 1, f0: -1})
for t, a, sg in (('참고 5 km/h 마찰 0.7 뒤로 (10.6 g) + 짐', r, 1), ('참고 5 km/h 마찰 0.7 앞으로 (10.6 g) + 짐', f, 1), ('참고 5 km/h 마찰 0.7 옆으로 (10.6 g) + 짐', '네 발 15.6 g + 옆 끌림 0.4 + 짐', 1)):
    q = 10.6/15.6; b = q*.7/.4*117.75/100.75; O[t+' (다른 끌림비·눌림에서, 모멘트 맞춤)'] = rel(t, {s: q-b, a: b})
    base = [k for k in (s, r, f, '네 발 15.6 g + 옆 끌림 0.4 + 짐') if k != t]; A = np.stack([U[k].ravel() for k in base], 1); w = np.linalg.lstsq(A.T@A, A.T@U[t].ravel(), rcond=None)[0]; O[t+' (최소제곱)'] = rel(t, dict(zip(base, w)))
for k, v in O.items(): print(k, v)
json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻=__doc__, 결과=O), open(pathlib.Path(__file__).with_suffix('.json'), 'w', encoding='utf8'), ensure_ascii=False, indent=1)
