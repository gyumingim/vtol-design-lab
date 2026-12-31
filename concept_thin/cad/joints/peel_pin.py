"""PLA-카본 풀 시편 (봉 밀기): 카본 띠 2.0 × 20 을 PLA 막대 10 × 20 × 130 에 붙이고 Ø3 봉을 틈으로 민다.
봉 가운데에서 금 끝까지 a 일 때 떨어지는 힘 G (J/m²) 를 2차원 (평면응력) 으로 푼다: 봉이 벌린 양이 같을 때 G = -dU/da.
python peel_pin.py -> out/peel_pin.json   (카본-카본 시편은 cc=True: 아래도 2 mm 카본 띠. 손 계산 3 E t³ D² / (8 a⁴) 와 견줌)"""
import json, time, sys, numpy as np, scipy.sparse as sp
from pathlib import Path; from scipy.sparse.linalg import spsolve; H = Path(__file__).parent
S = 1/np.sqrt(3)
def ke(E, G, nu, a, b):      # 네모 요소 (굽힘 잠김 없게 모드 두 개 더함), 폭 1
    D = np.array([[E/(1-nu*nu), nu*E/(1-nu*nu), 0], [nu*E/(1-nu*nu), E/(1-nu*nu), 0], [0, 0, G]]); X = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]]); K = np.zeros((12, 12))
    for s in (-S, S):
        for t in (-S, S):
            B = np.zeros((3, 12))
            for i, (p, q) in enumerate(X):
                dx, dy = p*(1+q*t)/4*2/a, q*(1+p*s)/4*2/b; B[:, 2*i:2*i+2] = [[dx, 0], [0, dy], [dy, dx]]
            dx, dy = -2*s*2/a, -2*t*2/b; B[:, 8:10] = [[dx, 0], [0, 0], [0, dx]]; B[:, 10:12] = [[0, 0], [0, dy], [dy, 0]]
            K += B.T@D@B*a*b/4
    return K[:8, :8]-K[:8, 8:]@np.linalg.solve(K[8:, 8:], K[8:, :8])
def U(a, Ec, Ep=3000., tb=10., tg=.2, tc=2., D=3., L=130., x0=5., hx=.25, cc=False):
    ys = np.r_[np.linspace(0, tb, 26), tb+np.linspace(0, tg, 3)[1:], tb+tg+np.linspace(0, tc, 9)[1:]]; nx = round(L/hx); ny = len(ys)-1; xs = np.arange(nx+1)*hx
    n = lambda i, j: i*(ny+1)+j; N = (nx+1)*(ny+1); jc = 27      # 금 = 풀과 카본 사이 (y = tb+tg), 금 구간의 카본 아래 점을 따로 둠
    nc = round((x0+a)/hx); low = n(np.arange(nx+1), jc); up = low.copy(); up[:nc] = N+np.arange(nc); N += nc; I, J, V = [], [], []
    for j in range(ny):
        E, G, nu = ((Ec, 5000., .05) if cc else (Ep, Ep/2.7, .35)) if j < 25 else (2000., 740., .35) if j < 27 else (Ec, 5000., .05); k = ke(E, G, nu, hx, ys[j+1]-ys[j]); i = np.arange(nx)
        q = np.stack([n(i, j) if j != 27 else up[i], n(i+1, j) if j != 27 else up[i+1], n(i+1, j+1), n(i, j+1)], 1); d = (q[:, :, None]*2+np.arange(2)).reshape(-1, 8)
        I += [np.repeat(d, 8, 1).ravel()]; J += [np.tile(d, (1, 8)).ravel()]; V += [np.tile(k.ravel(), nx)]
    K = sp.csc_matrix((np.concatenate(V), (np.concatenate(I), np.concatenate(J))), (2*N, 2*N)); ip = round(x0/hx); pen = 1e9; c = np.zeros(2*N); c[2*up[ip]+1] = 1; c[2*low[ip]+1] = -1
    fix = np.zeros(2*N); fix[[2*n(nx, 0), 2*n(nx, 0)+1, 2*n(nx-40, 0)+1]] = 1e6; f = np.zeros(2*N)
    A = K+sp.diags(fix); y = spsolve(A.tocsc(), c); F = D/(c@y); return .5*F*D, F      # N·mm / mm 폭, 봉이 미는 힘 N / mm
def G(a, Ec, d=1., **k): return (U(a-d, Ec, **k)[0]-U(a+d, Ec, **k)[0])/(2*d)*1000      # N/mm = 1000 J/m²
if __name__ == '__main__':
    R = {}; A = [30, 35, 40, 45, 50, 55, 60, 65, 70, 75]
    for nm, Ec, k in (('카본 45', 45e3, {}), ('카본 55', 55e3, {}), ('카본 65', 65e3, {}), ('카본 45, 띠 1.9', 45e3, dict(tc=1.9)), ('카본 45, 풀 0.3', 45e3, dict(tg=.3)), ('카본 45, PLA 2000', 45e3, dict(Ep=2000.))):
        R[nm] = {a: round(G(a, Ec, **k), 1) for a in A}; t = k.get('tc', 2.); print(nm, R[nm], '손', {a: round(3*Ec*t**3*9/(8*a**4)*1000) for a in A}, flush=True)
    R['칸 0.5 (카본 45)'] = {a: round(G(a, 45e3, hx=.5), 1) for a in (40, 60)}; R['봉 힘 N (카본 55, 폭 20)'] = {a: round(U(a, 55e3)[1]*20, 1) for a in A}; R['카본 겉 당김 MPa (손, 카본 55)'] = {a: round(3*55e3*2*3/(2*a*a)) for a in A}
    g = R['카본 45']; f = lambda g0: round(float(np.exp(np.interp(-np.log(g0), [-np.log(v) for v in g.values()], np.log(list(g))))), 1); R['a 한계 mm (카본 45)'] = {q: f(q) for q in (50, 100, 200)}
    W, C = dict(D=2.75, Ep=2000.), dict(cc=True, tb=2., tg=.3)      # 가장 나쁜 읽기: 자루 2.95 가 빈 풀 틈 (0.2 / 0.3) 에 빠지고, 카본 45 GPa, PLA 2000
    AC = [25, 30, 35, 40, 43, 44, 45, 50, 53, 55, 60, 64]; AP = [35, 36, 40, 42, 44, 45, 46, 48, 49, 50, 55, 60]
    R['PLA-카본, 가장 나쁜 읽기'] = {a: round(G(a, 45e3, **W), 1) for a in AP}; R['카본-카본 (2.0+2.0, 풀 0.3), 틈 3.0'] = {a: round(G(a, 45e3, **C), 1) for a in AC}
    R['카본-카본, 가장 나쁜 읽기 (2.65)'] = {a: round(G(a, 45e3, D=2.65, **C), 1) for a in AC}; R['카본-카본 봉 힘 N (카본 55, 폭 20)'] = {a: round(U(a, 55e3, **C)[1]*20, 1) for a in AC}
    R['만든 시각'] = time.strftime('%F %T'); print({k: v for k, v in R.items() if '카본 ' not in k[:3] or '나쁜' in k}); (H/'out/peel_pin.json').write_text(json.dumps(R, ensure_ascii=False, indent=1), encoding='utf8')
