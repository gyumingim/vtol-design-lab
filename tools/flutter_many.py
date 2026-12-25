"""날개 떨림을 표본 많이로 (12-25 독립 검사 뒤): 표본 150개 한 번의 가장 낮은 값은 씨앗에 따라 119~135 로 흔들려서, 씨앗 12개 x 150 = 1800개로 봄.
python tools/flutter_many.py [결과 json]. 무게추는 cg_2m 의 고른 값과 견줌 값. 입력 범위가 가정이라 % 는 진짜 확률이 아님 (계산 추정)."""
import sys, json, numpy as np, flutter as F
B = ('대칭자유', '반대칭'); T0 = list(F.TIPS)
def run(ns, nose=None, n=150):
    F.TIPS[:] = [(k, nose/2e3 if nose is not None and '무게추' in k else m, x) for k, m, x in T0]; r = [np.array([min(F.wing(p, spar=(14., 12.), bc=b)[0]*3.6 for b in B) for p in F.lhs(F.WR, n, s)]) for s in ns]; F.TIPS[:] = T0; v = np.concatenate(r)
    return dict(표본=len(v), 가장낮음=round(float(v.min())), p1=round(float(np.quantile(v, .01))), p5=round(float(np.quantile(v, .05))), 가운데=round(float(np.median(v))), 아래120몫=round(float((v < 120).mean()), 4), 씨앗마다_가장낮음=[round(float(q.min())) for q in r])
if __name__ == '__main__':
    g0 = round(sum(m for k, m, x in T0 if '무게추' in k)*2e3); assert g0 > 0, T0; R = {'고른 값 (덮개 없음)': dict(무게추g=g0, **run(range(1, 13)))}; print(R, flush=True)
    for g in (165, 135, 120): R[f'같은 무게표, 무게추만 {g} g'] = dict(무게추g=g, **run(range(1, 13), g)); print(g, R[f'같은 무게표, 무게추만 {g} g'], flush=True)
    if len(sys.argv) > 1: json.dump(R, open(sys.argv[1], 'w', encoding='utf8'), ensure_ascii=False, indent=1)
