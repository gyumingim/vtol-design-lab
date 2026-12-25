"""몸통 이음 2-3 (맞댄 3 mm 벽 + 안쪽 입술 겹침 8 mm) 과 1-2 (고리 2 mm, 겹침 8 mm) 의 두 번째 판정 = 응집 영역 (joint_czm 과 같은 풀 법칙: 세기 5 MPa, Gc 0.055 N/mm. 당김과 전단을 섞은 벌어짐 하나로 봄 = 나쁜 쪽).
2차원 평면 변형 띠: 벽 3 mm 는 이음 둘레가 꽉 참 (band23). 바깥 PLA 띠 (두께, 폭, 접착) 도 견줌. 먼 끝을 고르게 당김, 벽은 휠 수 있음. 돌려줌 = 버티는 최대 힘 N/mm. 필요 = joint_body.json 의 '껍질 힘'.  python tools/joint_body_czm.py"""
import numpy as np, scipy.sparse as sp, json, sys, datetime, pathlib
from scipy.sparse.linalg import splu
E0, NU = 3000., .35
def run(wall=3., lap=8., lipt=2., tape=(0., 0.), s0=5., Gc=.055, d=.25, L=30., butt=True, guide=False, col=False):
    """col = 떨어진 고리 (양쪽 다 접착, 이음 앞 14). guide = 벽이 옆으로 못 휨 (둥근 몸통이 잡아 줌, 좋은 쪽)"""
    tt, tw = tape; nt = int(round(tt/.2)) if tt else 0; y = np.r_[np.linspace(-tt, 0, nt+1)[:-1] if nt else [], np.arange(0, wall+1e-9, d), wall+np.arange(d, lipt+1e-9, d)]; f = np.r_[np.arange(0, 14, d), 14+np.cumsum(d*1.2**np.arange(1, 40))]; f = np.r_[f[f < L*.97], L]; x = np.r_[-f[::-1][:-1], f]
    el, own = [], []      # 조각: 0 = 왼 벽(+입술), 1 = 오른 벽, 2 = 띠, 3 = 떨어진 고리
    for j in range(len(y)-1):
        ym = (y[j]+y[j+1])/2
        for i in range(len(x)-1):
            xm = (x[i]+x[i+1])/2
            if ym < 0: p = 2 if abs(xm) < tw/2 else -1
            elif ym < wall: p = 0 if xm < 0 else 1
            else: p = (3 if col else 0) if (-14 if col else -9) < xm < lap else -1
            if p >= 0: el.append((i, j)); own.append(p)
    el, own = np.array(el), np.array(own); X2, Y2 = [np.interp(np.arange(2*len(v)-1)/2, np.arange(len(v)), v) for v in (x, y)]; nx2 = len(X2); key = {}; pos = []; con = np.empty((len(el), 9), int)
    for e, ((i, j), p) in enumerate(zip(el, own)):
        for a in range(9): k = (2*i+a % 3, 2*j+a//3, p); con[e, a] = key.setdefault(k, len(key)); (len(pos) < len(key)) and pos.append((X2[k[0]], Y2[k[1]]))
    pos = np.array(pos); n = len(pos); hx = x[el[:, 0]+1]-x[el[:, 0]]; hy = y[el[:, 1]+1]-y[el[:, 1]]; K = np.zeros((len(el), 18, 18)); C = np.array([[1-NU, NU, 0], [NU, 1-NU, 0], [0, 0, (1-2*NU)/2]])*E0/((1+NU)*(1-2*NU)); a_ = np.sqrt(.6); q = lambda s: (np.array([s*(s-1)/2, 1-s*s, s*(s+1)/2]), np.array([s-.5, -2*s, s+.5]))
    for s, ws in ((-a_, 5/9), (0, 8/9), (a_, 5/9)):
        for t, wt in ((-a_, 5/9), (0, 8/9), (a_, 5/9)):
            Nx, dx = q(s); Ny, dy = q(t); gx = np.einsum('l,k->lk', Ny, dx).ravel()[None]*2/hx[:, None]; gy = np.einsum('l,k->lk', dy, Nx).ravel()[None]*2/hy[:, None]; B = np.zeros((len(el), 3, 18)); B[:, 0, 0::2] = gx; B[:, 1, 1::2] = gy; B[:, 2, 0::2] = gy; B[:, 2, 1::2] = gx; K += np.einsum('eai,ab,ebj,e->eij', B, C, B, hx*hy/4*ws*wt, optimize=True)
    dd = np.stack([2*con, 2*con+1], 2).reshape(-1, 18); K = sp.coo_matrix((K.ravel(), (np.repeat(dd, 18, 1).ravel(), np.tile(dd, (1, 18)).ravel())), shape=(2*n, 2*n)).tocsc()
    iv = {v: k for k, v in key.items()}; pr = []      # 풀 쌍 (마디 a, b, 법선, 몫)
    for (i, j, p), m in key.items():
        for q_ in range(p+1, 4):
            m2 = key.get((i, j, q_))
            if m2 is None: continue
            if {p, q_} == {0, 1} and not butt and Y2[j] < wall-1e-9: continue
            ax = 0 if {p, q_} == {0, 1} and abs(X2[i]) < 1e-9 and Y2[j] < wall-1e-9 else 1; v = (Y2 if ax == 0 else X2); u = j if ax == 0 else i; h = np.gradient(v)[u]; w_ = (4/3 if u % 2 else 2/3)*h; pr.append((m, m2, ax, w_))
    pr = [z for z in pr]; na, nb = np.array([z[0] for z in pr]), np.array([z[1] for z in pr]); ax = np.array([z[2] for z in pr]); w = np.array([z[3] for z in pr]); ends = [np.where((np.abs(pos[:, 0]-v) < 1e-6) & (pos[:, 1] >= -1e-9) & (pos[:, 1] <= wall+1e-9))[0] for v in (-L, L)]
    fix = np.r_[2*ends[0], 2*ends[1], 2*ends[0][:1]+1, 2*ends[1][:1]+1]; fix = np.r_[fix, 2*np.where((np.abs(pos[:, 1]-wall/2) < d/3) & ([iv[m][2] < 2 for m in range(n)]))[0]+1] if guide else fix; fix = np.unique(fix); un = np.zeros(2*n); un[2*ends[1]] = 1.
    J = np.unique(np.r_[2*na, 2*na+1, 2*nb, 2*nb+1]); J = np.setdiff1d(J, fix); free = np.setdiff1d(np.arange(2*n), fix); inn = np.setdiff1d(free, J)
    Ks = K+sp.diags(np.full(2*n, 1e-7)); LU = splu(Ks[inn][:, inn].tocsc()); Z = LU.solve(Ks[inn][:, J].toarray()); f0 = Ks@un; zi = LU.solve(f0[inn]); S = Ks[J][:, J].toarray()-Ks[J][:, inn]@Z; g = f0[J]-Ks[J][:, inn]@zi; tn = 2*ends[1]; Kt = np.asarray(Ks[tn].sum(0)).ravel(); Nu = Kt@un-Kt[inn]@zi; Nb = Kt[J]-Kt[inn]@Z
    ix = -np.ones(2*n, int); ix[J] = np.arange(len(J)); m = len(pr); G = np.zeros((2*m, len(J)))      # 벌어짐: [법선, 전단]
    for c in range(2):
        for nd, sg in ((nb, 1), (na, -1)):
            dof = ix[2*nd+(ax if c == 0 else 1-ax)]; k = dof >= 0; G[np.arange(m)[k]+c*m, dof[k]] += sg
    yb = pos[na, 1]; sgn = np.where((ax == 1) & (yb < 1e-6), -1., 1.); G[:m] *= sgn[:, None]      # 띠 (2) 는 벽 위: 법선 방향 뒤집음
    kn = 3000/.1; e0, df = s0/kn, 2*Gc/s0; dmx = np.zeros(m); D = np.zeros(m); best = 0; out = []
    for U in np.linspace(.001, .35, 350)*L/30:
        for it in range(200):
            op = np.ones(m) if it == 0 and U < .0011 else op; k_ = np.r_[kn*np.where(op > 0, 1-D, 1.), kn*(1-D)]*np.r_[w, w]; xb = np.linalg.solve(S+(G.T*k_)@G, -U*g); o = G@xb; op2 = (o[:m] > 0).astype(float); dl = np.hypot(np.maximum(o[:m], 0), o[m:]); dn = np.maximum(dmx, dl); D2 = np.where(dn <= e0, 0, np.minimum(1, df*(dn-e0)/np.maximum(dn*(df-e0), 1e-12))); ch = np.abs(D2-D).max()+np.abs(op2-op).max(); D, op = D2, op2
            if ch < 1e-3: break
        dmx = dn; N = float(U*Nu+Nb@xb); out.append((U, N)); best = max(best, N)
        if N < .5*best: break
    return round(best, 1)
if __name__ == '__main__':
    R = {}
    for nm, kw in {'2-3 지금 (맞댐 + 입술 8)': {}, '2-3 맞댐이 안 붙음': dict(butt=False), '2-3 겹침 5.5': dict(lap=5.5), '1-2 고리 (맞댐 + 고리 14/8)': dict(col=True), '2-3 + PLA 띠 0.6 x 20': dict(tape=(.6, 20.)), '2-3 + PLA 띠 1.0 x 24': dict(tape=(1., 24.)), '2-3 + PLA 띠 1.0 x 24, 맞댐 안 붙음': dict(tape=(1., 24.), butt=False)}.items():
        for gd in (False, True): R[f'{nm} | {"벽이 옆으로 안 휨" if gd else "벽이 휨 (나쁜 쪽)"}'] = v = run(guide=gd, **kw); print(nm, '옆 잡음' if gd else '휨', v, 'N/mm', flush=True)
    R['칸 반으로 (지금, 휨)'] = run(d=.125); print('칸 0.125', R['칸 반으로 (지금, 휨)'])
    json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻=__doc__, 버팀_N_mm=R), open(pathlib.Path(__file__).parents[1]/'results_2m/joint_body_czm.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
