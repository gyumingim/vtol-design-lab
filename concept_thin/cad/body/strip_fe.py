"""뒤덮개 (CR) 의 뚜껑 자리 띠 x 164~180, y -91 을 진짜 G-code 로 입체 풀이 (0.2 mm). 창의 가장자리는 전체 풀이 (joint_fe.py, keep) 의 옮김·돌림을 그대로 주고, 창 안의 닿는 힘과 압력도 그대로 옮김
python strip_fe.py 만들기   (3mf 를 읽음)      python strip_fe.py 풀기 전체풀이이름   -> out/strip_fe.json.  기준: 2 mm 평균 1.5, 한 칸 (0.6 mm) 1.2"""
import sys; from neck_fe import *; from scipy.spatial import cKDTree; from scipy.signal import fftconvolve as fc
B_ = (160., 184., -99., -78., 88., 101.); NM = '_win_띠.npz'
def build():
    import neck_lines as NL; D, lo, H_, w = NL.win('6_뒤덮개', 'CR', B_, q); np.savez_compressed(OUT/NM, D=D.astype(np.float32), lo=lo, sha=hashlib.sha256((HERE/'3mf/6_뒤덮개.3mf').read_bytes()).hexdigest()); print(D.shape, int((D > .3).sum()))
def run(jn):
    t0 = time.time(); Z = np.load(OUT/NM); D, lo = np.minimum(Z['D'], 1.), Z['lo']; S = D > .3; J = np.load(OUT/f'_glob_{jn}_CR.npz'); GV, Gg, Tn = J['V'], J['g'], J['Tn']; L, _ = nd.label(S); n_ = np.bincount(L.ravel()); n_[0] = 0; S = L == n_.argmax(); I = np.argwhere(S); E = D[S]; N = np.array(S.shape)+1
    print('칸', len(I), '버린 칸', int((D > .3).sum()-len(I)), flush=True); cor = np.array([(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)]); nid = lambda c: c[..., 0]*N[1]*N[2]+c[..., 1]*N[2]+c[..., 2]; un, el = np.unique(nid(I[:, None]+cor), return_inverse=True); el = el.reshape(-1, 8); nn = len(un); dof = (3*el[:, :, None]+np.arange(3)).reshape(-1, 24)
    ij = np.stack([un//(N[1]*N[2]), un//N[2]%N[1], un % N[2]], 1); X = lo+ij*q; fx = ((ij == 0) | (ij == N-1)).any(1); free = np.repeat(~fx, 3); K0 = K_*2300.
    A0 = lambda u: np.bincount(dof.ravel(), ((u[dof]@K0)*E[:, None]).ravel(), 3*nn); dg = np.bincount(dof.ravel(), np.outer(E, np.diag(K0)).ravel(), 3*nn); P = lo+(I+.5)*q
    # 가장자리: 가까운 껍질 점 여섯의 옮김 + 돌림 x 팔
    m = np.flatnonzero(Tn > 0); d, k = cKDTree(GV[m]).query(X[fx], 6); k = m[k]; w = 1/(d+.2)**2; w /= w.sum(1, keepdims=True); arm = X[fx][:, None]-GV[k]; print('가장자리 점', int(fx.sum()), '껍질까지 mm', np.percentile(d[:, 0], [50, 99]).round(2))
    inn = np.flatnonzero(((GV > np.array(B_[::2])+.2) & (GV < np.array(B_[1::2])-.2)).all(1)); T_ = cKDTree(P); R = []
    ball = np.stack(np.meshgrid(*[np.arange(-5, 6)]*3, indexing='ij')); ball = ((ball**2).sum(0) <= 25).astype(float); cub = np.ones((3, 3, 3)); G = lambda v: (lambda a: (a.__setitem__(S, v), a)[1])(np.zeros(S.shape)); far = np.min([np.minimum(P[:, i]-B_[2*i], B_[2*i+1]-P[:, i]) for i in range(3)], 0) > 2.
    for nm, (U, C_, F0) in zip(J['names'], J['D'].astype(float)):
        ub = np.zeros((nn, 3)); ub[fx] = (w[..., None]*(U[k, :3]+np.cross(U[k, 3:], arm))).sum(1); f = np.zeros((nn, 3)); Q = C_[inn, :3]+F0[inn, :3]
        for i, q_ in zip(inn, Q):
            if np.abs(q_).max() < 1e-6: continue
            j = T_.query_ball_point(GV[i], 1.2) or T_.query(GV[i], 8)[1]; np.add.at(f, el[j].ravel(), np.repeat(q_[None]/len(j)/8, 8*len(j), 0))
        u = ub.ravel().copy(); r = (f.ravel()-A0(u))*free; fn = np.linalg.norm(r); z = r/dg; p = z.copy(); rz = r@z
        for it in range(8000):
            Ap = A0(p)*free; a = rz/(p@Ap); u += a*p; r -= a*Ap
            if np.linalg.norm(r) < 1e-5*fn: break
            z = r/dg; rn = r@z; p = z+rn/rz*p; rz = rn
        sg = 2300*u[dof]@CB.T; o = {}
        for t, kr in (('평균', ball), ('한칸', cub)):
            wt = np.maximum(fc(G(E), kr, 'same'), 1e-3)[S]; v = np.stack([fc(G(E*sg[:, j]), kr, 'same')[S]/wt for j in range(6)], 1); M = np.zeros((len(v), 3, 3)); M[:, 0, 0], M[:, 1, 1], M[:, 2, 2] = v[:, :3].T; M[:, 0, 1] = M[:, 1, 0] = v[:, 3]; M[:, 1, 2] = M[:, 2, 1] = v[:, 4]; M[:, 0, 2] = M[:, 2, 0] = v[:, 5]; s = np.stack([np.linalg.eigvalsh(M)[:, 2]/20, v[:, 0]/11.4], 1)*far[:, None]; i, j = np.unravel_index(s.argmax(), s.shape); o[t] = [round(float(1/s[i, j]), 2), ('당김', '층 사이')[j], P[i].round(1).tolist()]
        R.append(dict(하중=str(nm), **o, 창안_힘=Q.sum(0).round(1).tolist(), 번=it)); print(R[-1], f'{time.time()-t0:.0f}s', flush=True)
    R.sort(key=lambda v: min(v['평균'][0]/1.5, v['한칸'][0]/1.2)); json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 전체풀이=jn, sha=str(Z['sha']), 칸=len(I), rows=R), open(OUT/'strip_fe.json', 'w', encoding='utf8', newline='\n'), ensure_ascii=False, indent=1); print('가장 나쁜 것', R[0])
if __name__ == '__main__': build() if sys.argv[1] == '만들기' else run(sys.argv[2])
