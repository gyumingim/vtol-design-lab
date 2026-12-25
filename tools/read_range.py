"""상자 풀이에서 읽는 곳 정하기 (12-26). 여백은 상자가 살을 실제로 자른 면에만 둠: 몸통 바닥처럼 상자가 살 밖으로 나간 쪽까지 빼면 진짜 겉면이 안 읽힘 (다리 바닥 z 0~3 이 그랬음).
inside(P, N, bx, mg) -> (읽는 곳 함수, 자른 면 목록).  note(P, W, bx, inn, excl) = 상자 안 진짜 겉면 가운데 안 읽은 것의 개수·넓이·범위를 한 줄로 (경고)."""
import numpy as np
def cuts(P, N, bx): return [(a, i) for a in range(3) for i in (0, 1) if ((np.abs(P[:, a]-bx[a][i]) < 1e-2) & (np.abs(N[:, a]) > .99)).any()]
def inside(P, N, bx, mg):
    c = cuts(P, N, bx); L = [[bx[a][0]+mg if (a, 0) in c else -1e9, bx[a][1]-mg if (a, 1) in c else 1e9] for a in range(3)]
    return (lambda x: np.all([(x[:, a] > L[a][0]) & (x[:, a] < L[a][1]) for a in range(3)], 0)), c
def note(P, N, W, bx, inn, excl=None, name=''):
    c = cuts(P, N, bx); on = np.zeros(len(P), bool)
    for a, i in c: on |= (np.abs(P[:, a]-bx[a][i]) < 1e-2) & (np.abs(N[:, a]) > .99)
    r = inn(P); e = excl(P) if excl is not None else np.zeros(len(P), bool); f = lambda m: f'{int(m.sum())}점 {W[m].sum():.0f} mm2 '+(' '.join(f'{q} {P[m, a].min():.1f}~{P[m, a].max():.1f}' for a, q in enumerate('xyz')) if m.any() else '')
    ok = r & ~e & ~on; print(f'읽은 범위 {name}: {f(ok)} | 자른 면 {["xyz"[a]+"-+"[i] for a, i in c]}'); s = ~r & ~on
    if s.any(): print(f'경고, 안 읽은 진짜 겉면 {name}: 여백·범위 밖 {f(s)}')
    if (r & e & ~on).any(): print(f'경고, 안 읽은 진짜 겉면 {name}: 힘·받침 넣은 자리 {f(r & e & ~on)}', flush=True)
