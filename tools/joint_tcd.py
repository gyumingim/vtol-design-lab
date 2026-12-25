"""날개 조각 맞댐 접착 판정법. 2026-12-25 17:08 에 두꺼운 끝면·점점 두꺼운 벽·유리섬유 띠를 이 방법으로 읽기 '전에' 정함 (그 전에 본 것: 지금 안의 반지름 2 / 1 / 0.45 mm 값, 1.2·3 mm 끝면의 반지름 2 mm 값). 결과를 보고 바꾸지 않음.
방법 = 임계 거리법 (TCD) 의 선 평균: 바깥 가장자리에서 안쪽으로 2L 까지 평균한 풀 면의 당김·전단 <= s0, L = (1/pi) (Kc/s0)^2, Kc^2 = Gc E'.
  식과 '고분자는 s0 가 보통 세기의 2~3 배': D. Taylor, ECF15, https://gruppofrattura.it/ocs/index.php/esis/ECF15/paper/download/8644/4716
Gc = 55 J/m2 (0.055 N/mm) = 찾은 값 가운데 아래쪽 (출력 ABS / 카본 PLA 겹 사이 55~82.5: https://www.researchgate.net/publication/335837334 , 검색 요약으로만 읽음). 우리 PLA-에폭시 풀 값이 아님 → 가정. 폴리아미드 접착은 400 +- 100 (https://www.sciencedirect.com/science/article/pii/S0143749624000423 , 요약).
E' = 3000 / (1 - 0.35^2). s0 는 5 (저장소 접착 값), 10, 15 MPa (1, 2, 3 배) 셋 모두로 읽고 가장 낮은 안전율을 씀. 합격선 2.0 그대로. 합격이어도 '계산값, 실물 시험 전'."""
import numpy as np
S_BOND, GC, EP = 5., .055, 3000/(1-.35**2)
CRIT = {k*S_BOND: 2/np.pi*GC*EP/(k*S_BOND)**2 for k in (1, 2, 3)}      # s0 -> 2L mm
def edge(P, N, y0, step=1., rin=None):      # 이음 자리 바깥 둘레 점과 안쪽 방향 (x, z)
    m = (np.abs(P[:, 1]-y0) < 1.) & (np.abs(N[:, 1]) < .3); m = m & rin(P) if rin else m; p, n = P[m][:, [0, 2]], -N[m][:, [0, 2]]; k = np.unique(np.round(p/step).astype(int), axis=0, return_index=True)[1]; n = n[k]; return p[k], n/np.linalg.norm(n, axis=1)[:, None]
def prep(pj, e, n, half=.75):      # 가장자리 점마다: 안쪽 깊이 2L, 둘레 방향 +-0.75 mm 띠 안의 풀 면 점
    from scipy.spatial import cKDTree; q = pj[:, [0, 2]]; t = cKDTree(q); o = {}
    for s0, D in CRIT.items():
        o[s0] = []
        for a, b in zip(e, n): i = np.array(t.query_ball_point(a+b*D/2, D/2+half+.3), int); r = q[i]-a if len(i) else np.zeros((0, 2)); d = r@b; w = r@np.array([-b[1], b[0]]); o[s0].append(i[(d > -.3) & (d < max(D, .5)) & (np.abs(w) < half)] if len(i) else i)
    return o
def read(T, A, idx):      # T (점, 3) = 풀 면 힘/넓이 (당김 = 1번), A = 점 넓이 몫 → s0 마다 (안전율, 가장자리 번호, MPa)
    o = {}
    for s0, L in idx.items():
        t = np.array([(T[i]*A[i, None]).sum(0)/A[i].sum() if len(i) and A[i].sum() > 0 else np.zeros(3) for i in L]); q = np.hypot(np.maximum(t[:, 1], 0), np.hypot(t[:, 0], t[:, 2])); j = int(q.argmax()); o[s0] = (s0/float(q[j]), j, float(q[j]))
    return o
def line(T, A, idx, D):      # 가장자리 점마다 깊이 D 안의 (당김, 전단) 힘 N/mm: 응집 영역 값과 비교할 '필요한 힘'
    o = np.zeros((len(idx), 2))
    for k, i in enumerate(idx):
        if len(i) and A[i].sum() > 0: t = (T[i]*A[i, None]).sum(0)/A[i].sum(); o[k] = max(t[1], 0)*D, np.hypot(t[0], t[2])*D
    return o
