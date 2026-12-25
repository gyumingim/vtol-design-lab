"""12-26 얇은 껍질 (벽 한 줄, 뒤가 속채움) 의 응력 읽기. 겉면 안쪽 방향 (n) 을 지나는 힘은 바깥에서 0, 안쪽에서도 속채움이 줄 수 있는 만큼 (수십 분의 1 MPa) 뿐이다.
그런데 칸 하나에 껍질과 속채움이 같이 들어 있으면 속채움의 큰 전단 변형이 껍질 것으로 읽혀 n 방향 성분이 수십 MPa 로 나온다. 그래서 면 안 변형 셋만 쓰고 n 방향 힘은 0 으로 둔다 (평면 응력).
proj(S, N) : S (점, 깊이, 6) = fea_surf.field 가 준 응력. 두꺼운 살에는 쓰지 않는다. 계산값, 실물 시험 전."""
import fea_core as C, numpy as np
def proj(S, N):
    e = np.einsum('ab,...b->...a', np.linalg.inv(C.C0), S.astype(float)); T = np.zeros(S.shape[:-1]+(3, 3))
    for k, (i, j) in enumerate(C.VOI): T[..., i, j] = T[..., j, i] = e[..., k]/(1 if k < 3 else 2)
    a = np.where(np.abs(N[:, :1]) < .7, [[1., 0, 0]], [[0, 0, 1.]]); t1 = np.cross(N, a); t1 /= np.linalg.norm(t1, axis=1)[:, None]; t2 = np.cross(N, t1); B = np.stack([t1, t2], 1)
    q = np.einsum('nai,nzij,nbj->nzab', B, T, B); nu = C.NU; s = np.empty_like(q); k = 1/(1-nu*nu)
    s[..., 0, 0] = k*(q[..., 0, 0]+nu*q[..., 1, 1]); s[..., 1, 1] = k*(q[..., 1, 1]+nu*q[..., 0, 0]); s[..., 0, 1] = s[..., 1, 0] = q[..., 0, 1]/(1+nu)
    R = np.einsum('nai,nzab,nbj->nzij', B, s, B); return np.stack([R[..., i, j] for i, j in C.VOI], -1).astype(np.float32)
