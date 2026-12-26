"""12-26 날개 껍질 (한 줄 0.45 mm) 국부 좌굴: 평평한 얇은 판 (Kirchhoff, 16 자유도 BFS 요소, 1 mm) 을 G-code 에서 잰 자이로이드 닿는 자리에서만 스프링으로 받침. 껍질의 굽은 모양이 주는 도움은 뺌 (나쁜 쪽).
받침 단단함 k (N/mm3, 닿은 넓이마다) = Ec x pi/파장 / 닿는 몫. Ec = 속채움 강성: 해석이 쓴 0.3 rho^1.5 E (rho 4.3 % → 8 MPa), 그 1/3, Bean 2022 (doi 10.3390/app12042180, 식 12, 22 % 밑은 시험 없음) → 62 MPa.
python tools/skin_buckle.py <sup npy> x0 y0(자료 시작) [t=.45]. 계산값, 실물 시험 전."""
import sys, numpy as np, scipy.sparse as sp; from scipy.sparse.linalg import eigsh, splu
E, nu = 3000., .36
def shp():      # 1 차원 에르미트 (0..1, 길이 1): 값, 1차, 2차
    g = np.array([-.7745966692, 0, .7745966692])/2+.5; w = np.array([5, 8, 5])/18; x = g
    H = np.array([1-3*x**2+2*x**3, x-2*x**2+x**3, 3*x**2-2*x**3, -x**2+x**3]); H1 = np.array([-6*x+6*x**2, 1-4*x+3*x**2, 6*x-6*x**2, -2*x+3*x**2]); H2 = np.array([-6+12*x, -4+6*x, 6-12*x, -2+6*x]); return w, H, H1, H2
def patch(sup, t, k, S, edge='cl'):
    """sup (nx, ny) 칸마다 닿는 몫, S = (sx, sy, txy) MPa (누름 -). -> 가장 작은 좌굴 배수"""
    nx, ny = sup.shape; w, H, H1, H2 = shp(); D = E*t**3/12/(1-nu*nu); kk = np.arange(4); I = [(a, b) for a in range(4) for b in range(4)]
    K0, KG, KF = np.zeros((16, 16)), np.zeros((16, 16)), np.zeros((16, 16)); F_ = lambda A, B, i, j: np.array([A[a, i]*B[b, j] for a, b in I])
    for i in range(3):
        for j in range(3):
            W = w[i]*w[j]; xx, yy, xy, n, dx, dy = F_(H2, H, i, j), F_(H, H2, i, j), F_(H1, H1, i, j), F_(H, H, i, j), F_(H1, H, i, j), F_(H, H1, i, j)
            K0 += W*D*(np.outer(xx, xx)+np.outer(yy, yy)+nu*(np.outer(xx, yy)+np.outer(yy, xx))+2*(1-nu)*np.outer(xy, xy)); KF += W*np.outer(n, n); KG += W*t*(S[0]*np.outer(dx, dx)+S[1]*np.outer(dy, dy)+S[2]*(np.outer(dx, dy)+np.outer(dy, dx)))
    nid = lambda i, j: (i*(ny+1)+j)*4; ex, ey = np.meshgrid(np.arange(nx), np.arange(ny), indexing='ij'); ex, ey = ex.ravel(), ey.ravel(); con = np.stack([nid(ex+a//2, ey+b//2)+(a % 2)*2+(b % 2) for a, b in I], 1); N = (nx+1)*(ny+1)*4
    A = lambda M, s: sp.csc_matrix(((s[:, None, None]*M).ravel(), (np.repeat(con, 16, 1).ravel(), np.tile(con, (1, 16)).ravel())), shape=(N, N)); one = np.ones(len(ex)); K = A(K0, one)+A(KF, k*sup.ravel()); G = A(KG, one)
    ii, jj = np.meshgrid(np.arange(nx+1), np.arange(ny+1), indexing='ij'); b = ((ii == 0) | (ii == nx) | (jj == 0) | (jj == ny)).ravel(); fx = np.zeros(N, bool); fx[np.where(b)[0]*4] = True; fr = np.where(~fx)[0]; K, G = K[fr][:, fr], G[fr][:, fr]
    mu, v = eigsh(-G, 1, K, which='LA', tol=1e-4); return 1/mu[0]
if __name__ == '__main__':
    a = [v for v in sys.argv[1:] if '=' not in v]; t = float(dict(v.split('=') for v in sys.argv[1:] if '=' in v).get('t', .45)); print('시험: 네 변 받친 40x40 판, 한쪽 누름 1 MPa: 셈', round(patch(np.zeros((40, 40)), t, 0, (-1, 0, 0)), 3), '식 4 pi2 D/(b2 t)', round(4*np.pi**2*E*t**2/12/(1-nu**2)/1600, 3)); print('시험: 고른 스프링 k=2, 한쪽 누름: 셈', round(patch(np.ones((60, 60)), t, 2., (-1, 0, 0)), 2), '식 2 sqrt(kD)/t', round(2*np.sqrt(2*E*t**3/12/(1-nu**2))/t, 2))
    H, V = np.load(a[0]); x0, y0 = float(a[1]), float(a[2]); nx = 80 if len(a) < 4 else int(a[3]); i = int((x0-140)*2); s = H[i:i+2*nx].astype(float); ny = s.shape[1]//2; s = s[:, :2*ny].reshape(nx, 2, ny, 2).mean((1, 3)); f = s.mean(); print('닿는 몫', round(f, 2), '조각', nx, 'x', ny, 'mm')
    for nm, Ec in (('해석 값 8', 8.), ('그 1/3', 2.7), ('Bean 62', 62.)):
        k = Ec*np.pi/10/f; print(f'속채움 E {nm} MPa, k {k:.1f}:', {q: round(float(patch(s, t, k, S)), 1) for q, S in dict(전단=(0, 0, 1), 길이쪽누름=(0, -1, 0), 앞뒤누름=(-1, 0, 0), 전단과누름같이=(0, -1, 1)).items()}, 'MPa 에서 좌굴')
