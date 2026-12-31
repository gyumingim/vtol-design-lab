"""답을 아는 시험: 입체 풀이의 칸 (neck_fe.Ke) 과 푸는 법이 맞는지 봄.  python fe_known.py
막대 6 x 6 x 40 mm 를 한쪽 끝에 고정하고 당김 (F/A) 과 옆으로 밀기 (굽힘 M/I, 처짐 PL^3/3EI + 전단) 를 손 식과 견줌. 부품 세기가 아니라 계산기 자체의 점검"""
import numpy as np, neck_fe as N_
def run(h, F, a=6., L=40., Em=2300.):
    N_.q = h; K_, CB = N_.Ke(); S = np.array([round(a/h), round(a/h), round(L/h)]); I = np.argwhere(np.ones(S, bool)); N = S+1; cor = np.array([(i, j, k) for i in (0, 1) for j in (0, 1) for k in (0, 1)]); el = (I[:, None]+cor)@np.array([N[1]*N[2], N[2], 1]); nn = N.prod(); dof = (3*el[:, :, None]+np.arange(3)).reshape(-1, 24); fr = np.ones(3*nn); g = el[I[:, 2] == 0][:, [0, 2, 4, 6]].ravel(); fr[(3*g[:, None]+np.arange(3)).ravel()] = 0      # 바닥 면 점 고정
    f = np.zeros(3*nn); g = el[I[:, 2] == S[2]-1][:, [1, 3, 5, 7]].ravel(); [np.add.at(f, 3*g+j, F[j]/len(g)) for j in range(3)]; dg = np.bincount(dof.ravel(), np.tile(np.diag(K_), len(I)), 3*nn); A = lambda u: np.bincount(dof.ravel(), (u[dof]@K_).ravel(), 3*nn)*fr; u = np.zeros(3*nn); R = f*fr; z = R/dg; p = z.copy(); rz = R@z
    for it in range(20000):
        Ap = A(p); al = rz/(p@Ap); u += al*p; R -= al*Ap
        if np.linalg.norm(R) < 1e-8*np.linalg.norm(f): break
        z = R/dg; rn = R@z; p = z+rn/rz*p; rz = rn
    s = u[dof]@CB.T; P = (I+.5)*h; m = np.abs(P[:, 2]-L/2) < h; return s, P, m, u.reshape(-1, 3)[g].mean(0)/Em
if __name__ == '__main__':
    for h in (1., .5):
        s, P, m, d = run(h, (0, 0, 360.)); print(f'칸 {h}: 당김 {s[m, 2].mean():.3f} MPa (손 10.000), 늘어남 {d[2]:.4f} mm (손 {10*40/2300:.4f})', flush=True)
        s, P, m, d = run(h, (36., 0, 0)); Iy = 6**4/12; ref = 36*(40-P[m, 2])*(P[m, 0]-3)/Iy; e = np.abs(P[m, 0]-3) > 3-h; print(f'칸 {h}: 굽힘 겉 칸 (풀이/손) {np.abs(s[m, 2][e]).mean()/np.abs(ref[e]).mean():.3f}, 처짐 {d[0]:.3f} mm (손 {36*40**3/3/2300/Iy+36*40*1.2/36/(2300/2.72):.3f}), 전단 {np.abs(s[m, 5]).mean():.3f} (손 1.000)', flush=True)
