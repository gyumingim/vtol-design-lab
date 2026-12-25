"""맞댐 이음의 두 번째 판정 = 응집 영역 (2차원 평면 변형, 이음 면 대칭, 깊이 방향 x 와 날개 길이 방향 y). 2026-12-25 17:12, 결과를 보기 전에 정함.
까닭: joint_tcd 의 평균은 '두꺼운 몸의 모서리' 를 생각한 식이라, 0.4 mm 끝면처럼 얇아서 힘을 안쪽으로 못 나르는 경우에 너무 좋게 볼 수 있음 → 풀이 실제로 벌어지는 것까지 풂. 두 방법 가운데 낮은 쪽을 씀.
풀: 두 직선 (당김) 법칙, 세기 5 MPa, 풀리는 데 드는 일 Gc 0.055 N/mm (아래쪽, joint_tcd 에 출처) 와 0.2, 0.4 (폴리아미드 접착 값) 도 참고로. 처음 강성 3000/0.1 N/mm3.
껍질 0.49 mm (0.5 x 유량 0.98) + 끝면 + 자이로이드 5 % (E = 0.3 rho^1.5 E). 먼 끝 (40 mm) 의 단면 전체를 같은 만큼 당김 (날개는 스파가 정한 만큼 휘므로). 돌려줌 = 껍질이 버티는 최대 힘 N/mm.
필요한 힘 = 뒤로 끌림+짐에서 껍질의 (휨 + 비틀림) 합친 힘. 계산값, 실물 시험 전."""
import numpy as np, scipy.sparse as sp, sys, json
from scipy.sparse.linalg import splu
E0, NU, EC = 3000., .35, .3*.05**1.5*3000
def run(cap=.4, taper=(0, 0), tape=(0, 0, 0), s0=5., Gc=.055, D=14., Lf=40., dx=.1, tcore=EC, hold=False, at=None):      # at = 이 힘 N/mm 에서 껍질 응력도 돌려줌 (층 사이 당김 yy, 전단 xy 의 자리마다 최대)
    gr = lambda a, L: np.concatenate([np.arange(0, a, dx), a+np.cumsum(np.r_[0, dx*1.18**np.arange(200)])]); f = lambda v, L: np.r_[v[v < L*.985], L]; xs, ys = f(gr(3., D), D), f(gr(4., Lf), Lf); nx, ny = len(xs)-1, len(ys)-1
    X2 = np.empty(2*nx+1); X2[::2] = xs; X2[1::2] = (xs[1:]+xs[:-1])/2; Y2 = np.empty(2*ny+1); Y2[::2] = ys; Y2[1::2] = (ys[1:]+ys[:-1])/2; W = 2*nx+1; n = W*(2*ny+1); id_ = lambda i, j: i+j*W      # 9절점 사각형
    a = np.sqrt(.6); gp = [(-a, 5/9), (0, 8/9), (a, 5/9)]; q = lambda s: (np.array([s*(s-1)/2, 1-s*s, s*(s+1)/2]), np.array([s-.5, -2*s, s+.5])); I, J, V = [], [], []
    ex, ey = np.meshgrid(np.arange(nx), np.arange(ny), indexing='ij'); ex, ey = ex.ravel(), ey.ravel(); hx, hy = (xs[1:]-xs[:-1])[ex], (ys[1:]-ys[:-1])[ey]; con = np.stack([id_(2*ex+k, 2*ey+l) for l in range(3) for k in range(3)], 1); K = np.zeros((len(ex), 18, 18)); C = np.array([[1-NU, NU, 0], [NU, 1-NU, 0], [0, 0, (1-2*NU)/2]])/((1+NU)*(1-2*NU))
    for s, ws in gp:
        for t, wt in gp:
            Nx, dNx = q(s); Ny, dNy = q(t); px, py = xs[ex]+hx*(s+1)/2, ys[ey]+hy*(t+1)/2; tw = .49 if not taper[0] else .49+(taper[1]-.49)*np.clip(1-py/taper[0], 0, 1); E = np.where((px < tw) | (py < cap), E0, tcore)
            gx = np.einsum('l,k->lk', Ny, dNx).ravel()[None]*2/hx[:, None]; gy = np.einsum('l,k->lk', dNy, Nx).ravel()[None]*2/hy[:, None]; B = np.zeros((len(ex), 3, 18)); B[:, 0, 0::2] = gx; B[:, 1, 1::2] = gy; B[:, 2, 0::2] = gy; B[:, 2, 1::2] = gx; K += np.einsum('eai,ab,ebj,e->eij', B, C, B, E*hx*hy/4*ws*wt, optimize=True)
    d = np.stack([2*con, 2*con+1], 2).reshape(-1, 18); K = sp.coo_matrix((K.ravel(), (np.repeat(d, 18, 1).ravel(), np.tile(d, (1, 18)).ravel())), shape=(2*n, 2*n)).tolil()
    if tape[0]:      # 겉 (x = 0) 의 띠: 막 요소. 대칭이라 이음을 가로질러 이어짐 (y = 0 에서 uy = 0)
        for j in range(ny):
            if ys[j+1] <= tape[0]/2+1e-9: k = tape[1]*tape[2]/(ys[j+1]-ys[j])/3*np.array([[7, -8, 1], [-8, 16, -8], [1, -8, 7]]); m = [2*id_(0, 2*j+l)+1 for l in range(3)]; K[np.ix_(m, m)] += k
    K = K.tocsr(); w = np.zeros(W)
    for i in range(nx): w[2*i:2*i+3] += (xs[i+1]-xs[i])/6*np.array([1, 4, 1])
    kn = 3000/.1; d0, df = s0/kn/2, Gc/s0      # 반쪽 모형: 벌어짐 = 2 uy → 풀 스프링은 uy 기준 강성 2 kn
    top = np.array([id_(i, 2*ny) for i in range(W)]); left = 2*np.array([id_(2*nx, j) for j in range(2*ny+1)]); left = np.r_[left, 2*np.array([id_(2*int(round(.5/dx)), j) for j in range(1, 2*ny+1)])] if hold else left; bot = np.arange(W)*2+1; tpn = bot[0] if tape[0] else None; fix = np.r_[2*top+1, left]; fix = np.r_[fix, tpn] if tape[0] else fix; free = np.setdiff1d(np.arange(2*n), fix); out = []; best = 0.
    ib = [i for i in range(W) if not (tape[0] and i == 0)]; b = bot[ib]; inn = np.setdiff1d(free, b); LU = splu(K[inn][:, inn].tocsc()); x0 = np.zeros(2*n); x0[2*top+1] = 1.; f0 = K@x0; Z = LU.solve(K[inn][:, b].toarray()); zi = LU.solve(f0[inn]); S = K[b][:, b].toarray()-K[b][:, inn]@Z; g = f0[b]-K[b][:, inn]@zi      # 풀 면의 마디로만 줄임 (선형 부분은 한 번만 풂)
    tn = 2*top+1; Kt = np.asarray(K[tn].sum(0)).ravel(); Nu = Kt@x0-Kt[inn]@zi; Nb = Kt[b]-Kt[inn]@Z; wb = w[ib]; dmg, dmx = np.zeros(len(b)), np.zeros(len(b)); e0 = s0/kn
    for U in np.linspace(.0008, .6, 750)*Lf/40:
        for it in range(150):
            xb = np.linalg.solve(S+np.diag(2*kn*(1-dmg)*wb), -U*g); dmx_ = np.maximum(dmx, 2*xb); ds = np.where(dmx_ <= e0, 0, np.minimum(1, 2*df*(dmx_-e0)/np.maximum(dmx_*(2*df-e0), 1e-12))); ch = np.abs(ds-dmg).max(); dmg = ds
            if ch < 1e-4: break
        dmx = dmx_; N = float(U*Nu+Nb@xb); out.append((round(float(U), 4), round(N, 3), round(float(wb[dmg > .999].sum()), 2))); best = max(best, N)
        if at and N >= at and 'PB' not in dir():      # 처음으로 그 힘에 이른 때 (풀이 풀린 만큼 반영)
            PB = 1; u_ = U*x0; u_[b] = xb; u_[inn] = -(Z@xb)-U*zi; ue = u_[d]; sg = {}
            for s_ in (-1., 0., 1.):
                for t_ in (-.77, 0., .77):
                    Nx, dNx = q(s_); Ny, dNy = q(t_); gx = np.einsum('l,k->lk', Ny, dNx).ravel()[None]*2/hx[:, None]; gy = np.einsum('l,k->lk', dNy, Nx).ravel()[None]*2/hy[:, None]; e1, e2, e3 = (gx*ue[:, 0::2]).sum(1), (gy*ue[:, 1::2]).sum(1), (gy*ue[:, 0::2]+gx*ue[:, 1::2]).sum(1); syy = E0*(C[0, 1]*e1+C[1, 1]*e2); sxy = E0*C[2, 2]*e3; k = xs[ex+1] < .5+1e-6; yy = ys[ey]+hy*(t_+1)/2
                    for v, sf, nm in ((syy, 20., '층 사이 당김'), (np.abs(sxy), 11.4, '층 사이 전단')):
                        for a_, b_ in ((max(cap, .4)+.01, max(cap, .4)+3), (0, max(cap, .4)), (max(cap, .4)+3, 25)):
                            m = k & (yy >= a_) & (yy < b_); i = np.where(m)[0][np.argmax(v[m])]; o = (round(sf/float(v[i]), 2), round(float(v[i]), 1), round(float(yy[i]), 2), round(float(xs[ex[i]]+hx[i]*(s_+1)/2), 2)); kk = f'{nm} y {a_:.1f}~{b_:.1f}'; sg[kk] = min(sg.get(kk, (1e9,)), o)
            run.shell = sg
        if N < .6*best: break
    m = max(out, key=lambda t: t[1]); return dict(최대힘=m[1], 그때벌어진깊이mm=m[2], 끝=out[-1], **(dict(껍질=run.shell) if at else {}))
if __name__ == '__main__':
    R = {}
    CS = {'가 0.4': {}, '나 0.8': dict(cap=.8), '나 1.2': dict(cap=1.2), '나 2': dict(cap=2.), '나 3': dict(cap=3.), '다 6 mm, 2 mm': dict(taper=(6, 2.)), '다 12 mm, 3 mm': dict(taper=(12, 3.)), '나 2 + 다 12, 3': dict(cap=2., taper=(12, 3.)), '라 유리 25 x 0.1': dict(tape=(25, .1, 15000.)), '나 1.2 + 라': dict(cap=1.2, tape=(25, .1, 15000.))}
    for nm, kw in CS.items():
        for G in (.055, .2, .4): R[f'{nm} Gc {G}'] = run(Gc=G, **kw); print(nm, G, R[f'{nm} Gc {G}'], flush=True)
    R['칸 반으로 (0.4, Gc 0.055)'] = run(dx=.05); print('칸 0.05', R['칸 반으로 (0.4, Gc 0.055)'])
    print(json.dumps(R, ensure_ascii=False))
