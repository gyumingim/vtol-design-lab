"""12-25 핀 구멍 자리 2차원 닿음 풀이 (극좌표 4마디, 평면 변형). 3차원 칸 격자는 핀이 닿는 좁은 자리에서 칸을 줄일수록 값이 커져 (0.99 -> 0.27) 못 씀.
딱딱한 핀 반지름 5.0, 구멍 5.15, 바깥 반지름 14 를 붙잡음, 마찰 없음, 밀기만. 힘은 벽 두께 t 에 고르게 (핀이 안 기운다고 봄; 기울면 더 큼). python tools/pin_bearing2d.py [t=5.5] [frac=1]. 층은 x 에 수직."""
import sys, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
from scipy.spatial import cKDTree
opt = dict(a.split('=') for a in sys.argv[1:]); t = float(opt.get('t', 5.5))*float(opt.get('frac', 1)); E, nu, RP, RH, RO = 3000., .35, 5., float(opt.get('rh', 5.15)), 14.
CS = {'뒤로 끌림': (-177, -214), '앞으로 끌림': (92, 176), '옆 끌림 왼쪽': (-139, -1), '옆 끌림 오른쪽': (20, -40), 'V 꼬리 + 3.8 g': (-50, 101), '참고 뒤로 5 km/h': (-191, -269), '참고 앞으로 5 km/h': (129, 243), '참고 순간 앞으로': (173, 326)}
nt, nr = int(opt.get('nt', 720)), int(opt.get('nr', 90)); r = RH+(RO-RH)*(np.expm1(3.*np.linspace(0, 1, nr+1))/np.expm1(3.)); th = np.arange(nt)*2*np.pi/nt
R, T = np.meshgrid(r, th, indexing='ij'); X = np.stack([R*np.cos(T), R*np.sin(T)], -1).reshape(-1, 2); i, j = np.meshgrid(np.arange(nr), np.arange(nt), indexing='ij'); n = lambda a, b: a*nt+b % nt; q = np.stack([n(i, j), n(i+1, j), n(i+1, j+1), n(i, j+1)], -1).reshape(-1, 4)
D = E/((1+nu)*(1-2*nu))*np.array([[1-nu, nu, 0], [nu, 1-nu, 0], [0, 0, (1-2*nu)/2]]); K = 0; g = .57735
def Bm(s, u):
    dN = .25*np.array([[-(1-u), 1-u, 1+u, -(1+u)], [-(1-s), -(1+s), 1+s, 1-s]]); J = np.einsum('ak,mkx->max', dN, X[q]); dJ = np.linalg.det(J); d = np.einsum('mxa,ak->mxk', np.linalg.inv(J), dN); B = np.zeros((len(q), 3, 8)); B[:, 0, 0::2] = d[:, 0]; B[:, 1, 1::2] = d[:, 1]; B[:, 2, 0::2] = d[:, 1]; B[:, 2, 1::2] = d[:, 0]; return B, dJ
Ke = 0
for s in (-g, g):
    for u in (-g, g): B, dJ = Bm(s, u); Ke = Ke+np.einsum('mai,ab,mbj,m->mij', B, D, B, dJ)
dof = np.stack([2*q, 2*q+1], -1).reshape(-1, 8); N = 2*len(X); K = sp.csr_matrix((Ke.ravel(), (np.repeat(dof, 8, 1).ravel(), np.tile(dof, (1, 8)).ravel())), (N, N)); fix = np.zeros(N, bool); fix[-2*nt:] = True; K = K+sp.diags(np.where(fix, 1e9, 0.)); w = RH*2*np.pi/nt; nrm = X[:nt]/RH; kn = 1e6
B0, _ = Bm(0, 0); c = X[q].mean(1); tr = cKDTree(c); area = np.einsum('mij->m', np.zeros((len(q), 1, 1)))+1; _, dJ0 = Bm(0, 0)
for nm, F in CS.items():
    F = np.array(F, float)/t; e = F/np.linalg.norm(F); act = nrm@e > .97
    for it in range(60):
        G = sp.csr_matrix((nrm[act].ravel(), (np.repeat(np.arange(act.sum()), 2), (2*np.where(act)[0][:, None]+[0, 1]).ravel())), (act.sum(), N)); H = -sp.csr_matrix(nrm[act]); C = sp.hstack([G, H]); A = sp.block_diag([K, 1e-9*sp.eye(2)])+C.T@C*(kn*w); f = np.zeros(N+2); f[N:] = F; f -= C.T@np.full(act.sum(), kn*w*(RH-RP))
        x = sl.spsolve(A.tocsc(), f); gap = (x[:2*nt].reshape(-1, 2)*nrm).sum(1)-nrm@x[N:]+(RH-RP); new = gap < 0
        if (new == act).all(): break
        act = new
    s = np.einsum('ab,mbi,mi->ma', D, B0, x[dof]); near = np.where(np.linalg.norm(c, axis=1) < RH+4)[0]; L = tr.query_ball_point(c[near], 1.); M = np.array([(s[l]*dJ0[l, None]).sum(0)/dJ0[l].sum() for l in L]); y = nu*(M[:, 0]+M[:, 1]); vm = np.sqrt(.5*((M[:, 0]-M[:, 1])**2+(M[:, 1]-y)**2+(y-M[:, 0])**2)+3*M[:, 2]**2)
    lay = np.sqrt((np.maximum(M[:, 0], 0)/20)**2+(M[:, 2]/11.4)**2); a, b = int(vm.argmax()), int(lay.argmax()); pr = -kn*gap[act]
    print(f'{nm}: 힘 {np.hypot(*F)*t:.0f} N, 닿은 폭 {act.sum()*w:.2f} mm, 가장 큰 누름 {pr.max():.1f} MPa | 1 mm 평균: 층 안 (von Mises) {vm[a]:.1f} -> {45/vm[a]:.2f} {c[near][a].round(1)}, 층 사이 (당김 20·전단 11.4) {1/lay[b]:.2f} {c[near][b].round(1)}', flush=True)
