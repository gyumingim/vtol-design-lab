"""날개만 3D: 날개 길이 방향으로 늘인 줄맞춘 겉면 (시위 방향이 촘촘). python wing3d.py <이름> <r>  (r = 간격 배율, 1.5 거침 / 1 보통) -> _work/<이름>.su2"""
from prism3d import *; from mesh3d import foil_pts
def wing_surface(r, wash=-2.):
    from scipy.interpolate import CubicSpline
    n = int(round(56/r)); up, lo = foil_pts(); s = (1-np.cos(np.linspace(0, np.pi, n+1)))/2; s = .75*s+.25*np.linspace(0, 1, n+1)
    def res(P): d = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]; return CubicSpline(d, P)(s*d[-1])
    U, L = res(up), res(lo)[1:]; te = (L[-1]+U[0])/2; sec = np.vstack([te[None], U, L]); m = len(sec)      # 뒷전 가운데 점 + 위 (뒤->앞) + 아래 (앞->뒤)
    k = int(round(34/r)); y1 = 408.75*np.linspace(0, 1, int(round(16/r))+1); t = np.linspace(0, 1, k+1); y2 = 408.75+591.25*(1-(1-t)**1.0)*1.; b = 4.2; y2 = 408.75+591.25*np.tanh(1.9*t)/np.tanh(1.9); y = np.r_[y1, y2[1:]]
    def at(y_, q): a = -np.radians(2.+np.clip((y_-408.75)/591.25, 0, 1)*wash); return np.c_[146.625+204*(q[:, 0]*np.cos(a)-q[:, 1]*np.sin(a)), np.full(len(q), y_), 78+204*(q[:, 0]*np.sin(a)+q[:, 1]*np.cos(a))]
    P = np.vstack([at(v, sec) for v in y]); F = []
    for j in range(len(y)-1):
        for i in range(m): a, b_, c, d = j*m+i, j*m+(i+1) % m, (j+1)*m+(i+1) % m, (j+1)*m+i; F += [[a, b_, c], [a, c, d]] if (i+j) % 2 else [[a, b_, d], [b_, c, d]]
    # 끝면: 위 i 와 아래 i 를 잇는 줄에 안쪽 점 3 개
    base = (len(y)-1)*m; iu = base+1+np.arange(n+1); il = np.r_[iu[-1], base+n+2+np.arange(n)][::-1]; R = [iu]; X = [P]; nxt = len(P); K = 3
    for q in range(1, K+1):
        w = q/(K+1); A = (1-w)*P[iu[:-1]]+w*P[il[:-1]]
        if q == 2: A[0] = P[base]
        ids = nxt+np.arange(n); X.append(A); nxt += n; R.append(np.r_[ids, iu[-1]])
    R.append(il); P = np.vstack(X); R[2] = R[2].copy(); dup = R[2][0]; R[2][0] = base
    def add(a, b_, c):
        if len({a, b_, c}) == 3: F.append([a, b_, c])
    for q in range(K+1):
        for i in range(n): a, b_, c, d = R[q][i], R[q][i+1], R[q+1][i+1], R[q+1][i]; add(a, d, b_); add(b_, d, c)
    F = np.array(F); # 뒷전 가운데 점과 1·3 줄 첫 점: 1, 3 줄 첫 점은 뒷전 옆변 위에 있음 -> 뒷전 옆변에 맞게 합침
    u1, l1 = iu[0], il[0]; F[F == R[1][0]] = u1; F[F == R[3][0]] = l1; F = F[(F[:, 0] != F[:, 1]) & (F[:, 1] != F[:, 2]) & (F[:, 0] != F[:, 2])]
    u, inv = np.unique(F, return_inverse=True); P = P[u]; F = inv.reshape(-1, 3); import trimesh; M = trimesh.Trimesh(P, F, process=False); trimesh.repair.fix_winding(M); F = np.array(M.faces); c = P[F]; nn = np.cross(c[:, 1]-c[:, 0], c[:, 2]-c[:, 0])
    if (c.mean(1)[:, 1]*nn[:, 1]).sum() < 0: F = F[:, ::-1]
    e = np.sort(np.vstack([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]]), 1); ue, ct = np.unique(e, axis=0, return_counts=True); op = ue[ct == 1]; print('마디', len(P), '면', len(F), '열린 변', len(op), '(y=0 아닌 것', int((P[op][:, :, 1].max(1) > 1e-9).sum()), ') 겹친 변', int((ct > 2).sum())); return P, F
if __name__ == '__main__':
    n, r = sys.argv[1], float(sys.argv[2]); wash = float(sys.argv[3]) if len(sys.argv) > 3 else -2.; P, F = wing_surface(r, wash); np.savez(WORK/f'surf_{n}.npz', P=P, F=F, L=np.full(len(F), 'wing')); make(n, 1.5*r, .02*r, 8., 1.2**r)
