"""S7 원래 계산의 추적: 배수를 하나씩 뺀 확률, 부서진 표본 10개를 끝까지. python study_s7/trace.py -> study_s7/trace.json"""
import sys, json, datetime, pathlib; H = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(H)); import numpy as np, s7
L = s7.land('착지'); N = 40000; Q0 = s7.strength(N); J3, JW = s7.ALL.index(('몸통 3', '층 사이')), s7.ALL.index(('날개 뿌리 (핀·껍질)', '층 사이')); S0, _ = s7.stress(L); OUT = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻=__doc__); T = OUT['배수 하나씩'] = {}
def put(k, S, Q=Q0): p, q = s7.prob(S, Q, False); T[k] = dict(전체=p['P1'], 전체100=p['P100'], 몸통3=float(q['P1'][J3]), 날개핀=float(q['P1'][JW])); print(k, {a: float(f'{b:.3g}') for a, b in T[k].items()}, flush=True)
put('원래 (등록 + 추가 1)', S0)
def alt(**k):
    old = {a: getattr(s7, a) for a in k}; [setattr(s7, a, b) for a, b in k.items()]
    try: return s7.stress(L)[0]
    finally: [setattr(s7, a, b) for a, b in old.items()]
KA2 = dict(s7.KA); KA2['몸통 3', '층 사이'] = 6.7/51.4*1.0; put('몸통 3 꼬리관 비: 최대 0.178 -> 곧은 경우 0.130', alt(KA=KA2))
T_ = s7.TB['지금']; sw = {k.replace('앞|', '#|').replace('뒤|', '앞|').replace('#|', '뒤|'): v for k, v in T_.items()}; put('앞뒤 방향 섞임 바로잡음 (오류)', alt(TB={'지금': sw}))
L15 = {**L, 'I': [(F, x*0, y*0) for F, x, y in L['I']]}; import copy
def noslide():      # 보 모델에서 미끄럼을 뺌 (텐서 쪽 끌림은 그대로)
    t = {k: T_[('곧게|' if '기울' not in k and '먼저' not in k else '곧게|')+k.split('|')[1]] for k in T_}; return alt(TB={'지금': t})
put('보 모델 3 m/s 미끄럼 뺌 (곧은 떨어짐만)', noslide())
put('흔들림 전혀 없음 (정적 텐서만)', alt(KA={k: 0 for k in s7.KA}, DAF2=np.ones(6), dafmax=lambda t: np.ones(6))); put('잔 칸·모자람·겹침 배수 뺌', alt(KB={k: 1. for k in s7.KB}, fine={k: 1. for k in s7.fine}, KSUP=1.)); put('전단 규칙 뺌 (당김 세기만)', S0, s7.strength(N, ten=True))
c = s7.PR['interlayer_tension_MPa'], s7.PR['interlayer_shear_MPa']; o = [x['cov_between_filament_printer'] for x in c]; [x.__setitem__('cov_between_filament_printer', 0.) for x in c]; put('기체 사이 흩어짐 뺌 (부품 안 0.14 / 0.20 만)', S0, s7.strength(N)); [x.__setitem__('cov_between_filament_printer', y) for x, y in zip(c, o)]
D = np.interp(L['v'], s7.V, s7.DAF2); qs = np.max([s7.comb('몸통 3|층 사이', s7.coef(F, x, y)) for F, x, y in L['I']], 0); jo, tl = s7.stress_old(L, '지금', True)[2]; pt = s7.BS['몸통 3|층 사이|p']; pts = OUT['표본 10개'] = []
r = np.random.default_rng(11); w = np.array([(Q0[:, J3] < s).mean() for s in S0[:, J3]]); order = r.choice(len(w), 10, False, w/w.sum()); import pandas as pd; d = pd.read_csv(s7.IN['착지']); d = d[d.foot_peak_N > 0].reset_index()
for i in order:
    F, x, y = L['I'][0]; c = s7.coef(F[i:i+1], x[i:i+1], y[i:i+1]); Z = s7.BS['몸통 3|층 사이']; TT = np.einsum('b,nbs->ns', c[0], Z); v = TT[:, 0]/2+np.sqrt((TT[:, 0]/2)**2+TT[:, 4]**2+TT[:, 5]**2); k = int(v.argmax()); b = Q0[:, J3][Q0[:, J3] < S0[i, J3]]; pts.append({'착지 번호': int(d.i[i]), '내려오는 속도': round(float(L['v'][i]), 2), '발 힘 N (앞오 앞왼 뒤오 뒤왼)': F[i].round(0).tolist(), '끌림비 [뒤+, 오른쪽+]': [round(float(x[i]), 2), round(float(y[i]), 2)], '텐서 xx yy zz yz xz xy': TT[k].round(2).tolist(), '자리': pt[k].round(0).tolist(), '정적 층 사이 MPa': round(float(qs[i]), 2), '흔들림 배수 (스파)': round(float(D[i]), 2), '꼬리관 응력 (표, 3 m/s) MPa': round(float(tl[i]), 1), 'x 0.178 = 쓴 응력': round(float(S0[i, J3]), 2), '부순 세기 (뽑힌 값의 가운데)': round(float(np.median(b)), 1), '그 세기의 자리 %': round(100*float((Q0[:, J3] < np.median(b)).mean()), 2)}); print(pts[-1], flush=True)
i = J3; b = np.array([Q0[a, i] for a in range(3000)]); json.dump(OUT, open(H/'trace.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
# 세기를 안다고 했을 때
