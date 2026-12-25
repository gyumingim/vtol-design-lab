"""유리섬유 띠 (0/90 한 겹 + ±45 한 겹) 가 껍질에서 벗겨지는가: 당김 + 비틀림 (껍질을 둘레로 미는 힘) 을 같이 넣은 2차원 응집 풀이. 2026-12-25.
나쁘게 본 가정: 맞댄 면의 풀은 이미 다 떨어짐 (띠만 건넘). 띠-껍질 사이 풀 = 세기 5 MPa, 인성 Gc (당김·밀림 구분 없이 같은 값, 합친 벌어짐). 띠가 껍질 바깥에 있어서 생기는 휨 (벗기는 힘) 도 들어감.
단면 = 깊이 x (띠 -0.2~0, 껍질 0~0.49, 자이로이드 5 %), 날개 길이 y (이음 = 0, 대칭). 비틀림은 면 밖 움직임 (둘레 방향) 으로 따로 풀고 풀에서만 합침.
띠 물성 (가정, 손적층 섬유 약 35 %): 0/90 E 12.3 G 2.5, ±45 E 9.3 G 5.6 GPa → 두 겹 평균 당김 10.8, 밀기 4.05 GPa. 계산값, 실물 시험 전."""
import numpy as np, scipy.sparse as sp, json
from scipy.sparse.linalg import splu
E0, NU, EC, T = 3000., .35, .3*.05**1.5*3000, .49; G0 = E0/2/(1+NU)
Q = lambda s: (np.array([s*(s-1)/2, 1-s*s, s*(s+1)/2]), np.array([s-.5, -2*s, s+.5])); a_ = np.sqrt(.6); GP = [(-a_, 5/9), (0, 8/9), (a_, 5/9)]
def iso(E): return np.array([[1-NU, NU, 0], [NU, 1-NU, 0], [0, 0, (1-2*NU)/2]])*E/((1+NU)*(1-2*NU))
def mesh(xs, ys, mat, sc=None):      # mat(x) → (면내 3x3, 면밖 [Gx, Gy]); 9절점. 돌려줌 = 면내 K, 면밖 K
    nx, ny = len(xs)-1, len(ys)-1; W = 2*nx+1; n = W*(2*ny+1); ex, ey = [q.ravel() for q in np.meshgrid(np.arange(nx), np.arange(ny), indexing='ij')]; hx, hy = np.diff(xs)[ex], np.diff(ys)[ey]; con = np.stack([2*ex+k+(2*ey+l)*W for l in range(3) for k in range(3)], 1)
    M = [mat((xs[i]+xs[i+1])/2) for i in range(nx)]; C = np.array([m[0] for m in M])[ex]; G = np.array([m[1] for m in M])[ex]; C, G = (C, G) if sc is None else (C*(k_ := sc((xs[ex]+xs[ex+1])/2, (ys[ey]+ys[ey+1])/2))[:, None, None], G*k_[:, None]); K = np.zeros((len(ex), 18, 18)); H = np.zeros((len(ex), 9, 9))
    for s, w1 in GP:
        for t, w2 in GP:
            (A, dA), (B_, dB) = Q(s), Q(t); gx = np.outer(B_, dA).ravel()[None]*2/hx[:, None]; gy = np.outer(dB, A).ravel()[None]*2/hy[:, None]; B = np.zeros((len(ex), 3, 18)); B[:, 0, 0::2] = gx; B[:, 1, 1::2] = gy; B[:, 2, 0::2] = gy; B[:, 2, 1::2] = gx; J = hx*hy/4*w1*w2
            K += np.einsum('eai,eab,ebj,e->eij', B, C, B, J, optimize=True); H += np.einsum('ei,ej,e->eij', gx, gx, J*G[:, 0])+np.einsum('ei,ej,e->eij', gy, gy, J*G[:, 1])
    asm = lambda K, d, N: sp.coo_matrix((K.ravel(), (np.repeat(d, d.shape[1], 1).ravel(), np.tile(d, (1, d.shape[1])).ravel())), shape=(N, N)).tocsr()
    return asm(K, np.stack([2*con, 2*con+1], 2).reshape(-1, 18), 2*n), asm(H, con, n), W, n
def cond(K, fix, u0, ib, tn, pr=None):      # 풀 자리 자유도로 줄임: 힘 = S xb + U g,  끝 반력 = U a + b xb
    N = K.shape[0]; free = np.setdiff1d(np.arange(N), fix); inn = np.setdiff1d(free, ib); LU = splu(K[inn][:, inn].tocsc()); f0 = K@u0; Z = LU.solve(K[inn][:, ib].toarray()); zi = LU.solve(f0[inn]); S = K[ib][:, ib].toarray()-K[ib][:, inn]@Z; g = f0[ib]-K[ib][:, inn]@zi; k = np.asarray(K[tn].sum(0)).ravel(); return (S, g, float(k@u0-k[inn]@zi), k[ib]-k[inn]@Z)+((pr@u0-pr[:, inn]@zi, pr[:, ib].toarray()-pr[:, inn]@Z) if pr is not None else ())
def run(N=3.77, q=1.52, Gc=.055, s0=5., half=12.5, t=.2, Et=10800., Gt=4050., dy=.25, D=14., Lf=40., bare=0., steps=None, L2=0., ramp=0., hold=False):      # steps = 겹마다 한쪽 폭 (껍질 쪽부터), 계단으로 얇아지는 띠. L2 = 이음에서 이만큼은 껍질 벽 2줄 (안쪽으로 두꺼워짐), 끝 ramp mm 는 톱니 끝 (고르게 펴서 셈)
    nl = len(steps) if steps else 0; half = steps[0] if steps else half
    yt = np.linspace(0, half, int(round(half/dy))+1); yu = np.r_[yt, np.arange(half+dy, L2+4+dy/2, dy)] if L2 else yt; yb = np.r_[yu, yu[-1]+np.cumsum(dy*1.25**np.arange(60))]; yb = np.r_[yb[yb < Lf*.98], Lf]; xb = np.r_[np.linspace(0, T, 6), T+np.cumsum(.12*1.25**np.arange(40))]; xb = np.r_[xb[xb < D*.97], D]; xb = np.sort(np.r_[xb[np.abs(xb-2*T) > .06], 2*T]) if L2 else xb
    K1, H1, W1, n1 = mesh(np.linspace(-t, 0, max(3, nl+1)), yt, lambda x: (np.array([[min(6000., 1.2*Et), .3*Et if Et < 5000 else 1800, 0], [.3*Et if Et < 5000 else 1800, Et, 0], [0, 0, min(1500., Gt)]]), (min(1500., Gt), Gt)), (lambda x, y: np.where(y < np.array(steps)[np.clip((-x/(t/nl)).astype(int), 0, nl-1)], 1., 1e-4)) if nl else None); K2, H2, W2, n2 = mesh(xb, yb, lambda x: (iso(E0), (G0, G0)) if x < T else (iso(EC), (EC/2.7, EC/2.7)), (lambda x, y: np.where((x > T) & (x < 2*T), 1+(E0/EC-1)*np.clip((L2-y)/max(ramp, 1e-6), 0, 1), 1.)) if L2 else None)
    m = 2*len(yt)-1; a, b = np.arange(m)*W1+W1-1, n1+np.arange(m)*W2; n = n1+n2; K = sp.block_diag([K1, K2]).tocsr(); H = sp.block_diag([H1, H2]).tocsr(); top = n1+(2*len(yb)-2)*W2+np.arange(W2); y0 = np.arange(W1)
    u0 = np.zeros(2*n); u0[2*top+1] = 1; w0 = np.zeros(n); w0[top] = 1; sym = 2*(n1+np.arange(2*len(yb)-1)*W2+W2-1); sym = np.r_[sym, 2*(n1+np.arange(2*len(yb)-1)*W2+10)] if hold else sym      # hold = 껍질 안쪽 면이 두께 방향으로 못 움직임 (벽이 안 휨)
    ib = np.r_[2*a, 2*a+1, 2*b, 2*b+1]; ib = ib[~np.isin(ib, 2*y0+1)]; iz = np.r_[a, b]; iz = iz[~np.isin(iz, y0)]; ny2 = 2*len(yb)-1; ks = 10; Yb = np.interp(np.arange(ny2), np.arange(0, ny2, 2), yb); nt = lambda j, i: 2*(j*W1+i)+1; nb = lambda j, i: 2*(n1+j*W2+i)+1      # 겉면 늘어남: 띠 (바깥, 안쪽) 이음 자리, 껍질 (바깥, 안쪽) 마디 칸마다
    pp = [(nt(2, 0), nt(0, 0), yt[1]), (nt(2, W1-1), nt(0, W1-1), yt[1])]+[(nb(j+2, i), nb(j, i), Yb[j+2]-Yb[j]) for i in (0, ks) for j in range(0, ny2-2, 2)]; pr = sp.csr_matrix((np.tile([1., -1.], len(pp))/np.repeat([q_[2] for q_ in pp], 2), (np.repeat(np.arange(len(pp)), 2), np.array([q_[:2] for q_ in pp]).ravel())), shape=(len(pp), 2*n)); A = cond(K, np.r_[2*top+1, sym, 2*y0+1], u0, ib, 2*top+1, pr); B = cond(H, np.r_[top, y0], w0, iz, top)
    P = {k: i for i, k in enumerate(ib)}; Pz = {k: i for i, k in enumerate(iz)}; J = lambda P, p, r, N: sp.csr_matrix(([v for i in range(m) for v, k in ((1, p[i]), (-1, r[i])) if k in P], ([i for i in range(m) for k in (p[i], r[i]) if k in P], [P[k] for i in range(m) for k in (p[i], r[i]) if k in P])), shape=(m, N)).toarray()
    Jn, Jt, Jz = J(P, 2*b, 2*a, len(ib)), J(P, 2*b+1, 2*a+1, len(ib)), J(Pz, b, a, len(iz)); w = np.zeros(m)      # 벌어짐 = 껍질 - 띠 (안쪽 +)
    for i in range(len(yt)-1): w[2*i:2*i+3] += (yt[i+1]-yt[i])/6*np.array([1, 4, 1])
    kn = 3000/.1; e0, ef = s0/kn, 2*Gc/s0; dmg = np.zeros(m); ypos = np.interp(np.arange(m), np.arange(0, m, 2), yt); dmg[ypos < bare] = 1.; dmx = np.where(dmg > 0, 1e3, 0.); neg = np.zeros(m)
    def sol(U, V, dmg, neg):
        kk = kn*(1-dmg)*w; kc = np.where(neg > 0, kn*w, kk); x = np.linalg.solve(A[0]+(Jn.T*kc)@Jn+(Jt.T*kk)@Jt, -U*A[1]); z = np.linalg.solve(B[0]+(Jz.T*kk)@Jz, -V*B[1]); sol.e = U*A[4]+A[5]@x; return Jn@x, Jt@x, Jz@z, U*A[2]+A[3]@x, V*B[2]+B[3]@z
    f = sol(1., 1., dmg, neg); r = q/N*f[3]/f[4]; U1 = N/f[3]; out = []; E_ = None      # U1 = 필요한 힘이 나는 끝 움직임 (다 붙었을 때)
    for c in 1.06**np.arange(80):
        for it in range(150):
            dn, dt, dz, Nn, qq = sol(c*U1, c*U1*r, dmg, neg); neg = (dn < 0).astype(float); de = np.sqrt(np.maximum(dn, 0)**2+dt**2+dz**2); dx = np.maximum(dmx, de); d = np.where(dx <= e0, 0, np.minimum(1, ef*(dx-e0)/np.maximum(dx*(ef-e0), 1e-12))); d = np.maximum(d, dmg); ch = np.abs(d-dmg).max(); dmg = d
            if ch < 1e-3: break
        else: break      # 더는 안 맞음 = 무너짐. 마지막으로 맞은 단계까지만 씀
        dmx = dx
        if E_ is None: m_ = (len(pp)-2)//2; sh = 3370*sol.e[2:].reshape(2, m_)*N/Nn; jj = np.unravel_index(sh.argmax(), sh.shape); E_ = dict(띠겉MPa=[round(float(v*Et*N/Nn), 1) for v in sol.e[:2]], 껍질당김MPa=round(float(sh.max()), 1), 자리y=round(float(Yb[2*jj[1]]), 1), 쪽='바깥안쪽'[2*jj[0]:2*jj[0]+2]); E_.update({f'y{a_}~{b_}': round(float(sh[:, (Yb[::2][:m_] >= a_) & (Yb[::2][:m_] < b_)].max()), 1) for a_, b_ in ((0, half-2), (half-2, half+3), (half+3, L2-3), (L2-3, L2+4), (L2+4, Lf)) if b_ > a_} if L2 else {})
        out.append((c, Nn, qq, float(ypos[dmg > .999].max()) if (dmg > .999).any() else 0., float(np.maximum(dn[1:], 0).max()*1e3)))
        if len(out) > 3 and Nn < .95*max(o[1] for o in out): break
        if dmg.min() > .999: break
    p = max(out, key=lambda o: np.hypot(o[1], o[2])); return dict(버티는배수=round(float(np.hypot(p[1], p[2])/np.hypot(N, q)), 2), 당김=round(float(p[1]), 2), 전단=round(float(p[2]), 2), 그때벗겨진mm=round(p[3], 2), 필요한힘에서=E_)
if __name__ == '__main__':
    R = {}; L = {'1-2 정적 (당김 3.77 전단 1.52)': (3.77, 1.52), '1-2 참고 (3.56, 2.50)': (3.56, 2.5), '1-2 참고 전단 큰 쪽 (0, 2.60)': (.05, 2.6), '2-3 정적 (2.76, 0.84)': (2.76, .84)}
    for k, (N, q) in L.items():
        for G in (.0275, .055, .11): R[f'{k} Gc {G}'] = run(N, q, G); print(k, G, R[f'{k} Gc {G}'], flush=True)
    N, q = 3.77, 1.52
    for nm, kw in {'칸 반 (0.125)': dict(dy=.125), '띠 폭 반 (한쪽 6 mm)': dict(half=6.), '띠 폭 한쪽 20 mm': dict(half=20.), '가운데 한쪽 3 mm 안 붙음': dict(bare=3.), '한 겹 0/90 만 (0.1, 12300, 2500)': dict(t=.1, Et=12300., Gt=2500.), '띠 물성 반': dict(Et=5400., Gt=2025.), '풀 세기 2.5': dict(s0=2.5), '풀 세기 10': dict(s0=10.)}.items(): R[nm] = run(N, q, **kw); print(nm, R[nm], flush=True)
    import joint_czm as Z
    for c in (.4, 1.2):
        for G in (.0275, .055, .11): R[f'띠 없이 끝면 {c} Gc {G}'] = Z.run(cap=c, Gc=G)['최대힘']; print('띠 없이', c, G, R[f'띠 없이 끝면 {c} Gc {G}'], flush=True)
    print(json.dumps(R, ensure_ascii=False))
