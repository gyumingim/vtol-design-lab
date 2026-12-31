"""나사 자리 둘레의 얇은 살을 진짜 G-code 로 입체 풀이 (0.2 mm 정육면체).  python neck_fe.py 만들기 -> out/_win_*.npz (3mf 를 읽음)   python neck_fe.py 풀기 [이름 ...] -> out/neck_fe.json
힘 = 전체 풀이에서 그 나사가 부품을 미는 힘 (nose_fe, joint_fe 의 나사힘). 나사 머리 Ø5.5 가 자리 고리를 누름. 옆 힘은 두 가지로: 자리면 (머리 마찰) 과 구멍 벽 (나사가 벽을 미는 것). 창의 가장자리는 고정. 세기는 가정: 당김 20, 층 사이 11.4 MPa (층은 x 로 쌓임)
평균 = 반지름 1 mm 공 안의 플라스틱 평균 (기준 1.8), 한 칸 = 0.6 mm 정육면체 평균 (기준 1.2). 나사를 조이는 힘은 안 넣음 (재지 않은 값)"""
import sys, json, time, datetime, hashlib, numpy as np; from body_lib import *; from scipy import ndimage as nd
q = .2; W = {}      # 이름: (판, 부품, 창 x0 x1 y0 y1 z0 z1, 축 (0 x 1 y 2 z), 나사 x y z, 자리면, 구멍 반지름)
for s, t in ((1, '오른'), (-1, '왼')):
    yy = lambda a, b: (a, b) if s > 0 else (-b, -a)
    W[f'코_아래_{t}'] = ('1_코', 'B0', (-52, -37, *yy(35, 52), 47, 71), 1, (-44.5, 44.625*s, 59.), 42.5*s, 1.7); W[f'코_위_{t}'] = ('1_코', 'B0', (-52, -37, *yy(33, 52), 68, 92), 1, (-44.5, 43.7*s, 80.), 41.6*s, 1.7)
    W[f'뒤덮개_272_{t}'] = ('6_뒤덮개', 'CR', (262, 282, *yy(57, 77), 82, 92), 2, (272., 67.*s, 0.), 86.3, 1.7)
W['뒤덮개_177'] = ('6_뒤덮개', 'CR', (167, 187, 84, 99, 88, 101), 2, (177., 94., 0.), 95.03, 1.7); W['뒤덮개_190'] = ('6_뒤덮개', 'CR', (180, 200, -99, -84, 87, 100), 2, (190., -94., 0.), 94.3, 1.7)
W['뒤덮개_334'] = ('6_뒤덮개', 'CR', (323, 339, -10, 10, 95, 104), 2, (334., 0., 0.), 99.97, 1.7)
def every():      # 덮개 나사 모두: 이름 = 앞덮개_x_y / 뒤덮개_x_y (새 판은 이걸로 봄)
    import body as BO
    for s in BO.bodyscrews(): f = s.x < BO.S2; W[f"{'앞' if f else '뒤'}덮개_{s.x:g}_{s.y:g}"] = (('5_앞덮개', 'CF') if f else ('6_뒤덮개', 'CR'))+((s.x-10, s.x+10, s.y-10, s.y+10, round(s.z-s.p-2.4, 1), round(s.z+3+10*s.sl, 1)), 2, (s.x, s.y, 0.), s.z-s.hd, 1.7)
JN = 'nS2'      # 힘을 읽을 전체 풀이 (--힘 이름)
def make(ns):
    import neck_lines as NL
    for n, (pl, p, b, *_) in ((k, W[k]) for k in ns or W): D, lo, H_, w = NL.win(pl, p, b, q); np.savez_compressed(OUT/f'_win_{n}.npz', D=D.astype(np.float32), lo=lo, sha=hashlib.sha256((HERE/f'3mf/{pl}.3mf').read_bytes()).hexdigest()); print(n, D.shape, '찬 칸', int((D > .3).sum()), flush=True)
def Ke(nu=.36):      # 정육면체 8 점, E = 1, 변 q
    g = np.array([-1, 1])/3**.5; C = np.zeros((6, 6)); C[:3, :3] = nu; C[range(3), range(3)] = 1-nu; C[range(3, 6), range(3, 6)] = (1-2*nu)/2; C /= (1+nu)*(1-2*nu); S = np.array([(a, b, c) for a in (-1, 1) for b in (-1, 1) for c in (-1, 1)])
    def B(p):
        N = np.stack([S[:, i]*np.prod([1+S[:, j]*p[j] for j in range(3) if j != i], 0)/8*2/q for i in range(3)]); o = np.zeros((6, 24)); o[0, 0::3], o[1, 1::3], o[2, 2::3] = N; o[3, 0::3], o[3, 1::3] = N[1], N[0]; o[4, 1::3], o[4, 2::3] = N[2], N[1]; o[5, 0::3], o[5, 2::3] = N[2], N[0]; return o
    return sum(B((a, b, c)).T@C@B((a, b, c)) for a in g for b in g for c in g)*(q/2)**3, C@B((0, 0, 0))
K_, CB = Ke()
def cases(n):      # [(하중 이름, 힘 xyz)]
    p, sx, sy, sz = W[n][1], *W[n][4]
    if p == 'B0': J = json.load(open(OUT/'nose_fe_2.json', encoding='utf8'))['res']; r = [(k, min(v['나사힘'], key=lambda s: abs(s[0]-sx)+abs(s[1]-sy)+abs(s[2]-sz))[3:]) for k, v in J.items()]
    else: J = json.load(open(OUT/f'joint_{JN}.json', encoding='utf8'))['res']; r = [(k, min(v['나사힘'], key=lambda s: abs(s[0]-sx)+abs(s[1]-sy))[2:]) for k, v in J.items()]
    return [(k, np.array(f, float)*(.5 if '1 kg' in k else 1.)) for k, f in r]      # 손끝 누름은 0.5 kg 으로 (쪽지의 한도)
def solve(n):
    t0 = time.time(); Z = np.load(OUT/f'_win_{n}.npz'); D, lo = np.minimum(Z['D'], 1.), Z['lo']; _, _, b, ax, sc, seat, rh = W[n]; S = D > .3; X = [lo[i]+(np.arange(S.shape[i])+.5)*q for i in range(3)]
    edge = np.zeros(S.shape, bool); edge[[0, -1]] = 1; edge[:, [0, -1]] = 1; edge[:, :, [0, -1]] = 1; L, _ = nd.label(S); keep = np.unique(L[edge & S]); S &= np.isin(L, keep[keep > 0]); I = np.argwhere(S); E = D[S]; N = np.array(S.shape)+1
    nid = lambda c: c[..., 0]*N[1]*N[2]+c[..., 1]*N[2]+c[..., 2]; cor = np.array([(a, b_, c) for a in (0, 1) for b_ in (0, 1) for c in (0, 1)]); el = nid(I[:, None]+cor); un, el = np.unique(el, return_inverse=True); el = el.reshape(-1, 8); nn = len(un); dof = (3*el[:, :, None]+np.arange(3)).reshape(-1, 24)
    ij = np.stack([un//(N[1]*N[2]), un//N[2]%N[1], un % N[2]], 1); fx = ((ij == 0) | (ij == N-1)).any(1); free = np.repeat(~fx, 3)
    A = lambda u: np.bincount(dof.ravel(), ((u[dof]@K_)*E[:, None]).ravel(), 3*nn)*free; dg = np.bincount(dof.ravel(), np.outer(E, np.diag(K_)).ravel(), 3*nn)
    o = [i for i in range(3) if i != ax]; P = np.stack([X[i][I[:, i]] for i in range(3)], 1); r = np.hypot(P[:, o[0]]-sc[o[0]], P[:, o[1]]-sc[o[1]]); s = 1 if ax == 2 else np.sign(sc[1]); d = (P[:, ax]-seat)*s; ring = (r > rh) & (r < 2.75) & (d < 0) & (d > -.45); assert ring.sum() > 50, (n, ring.sum()); U = []; C_ = cases(n); c = max((F_*(np.arange(3) != ax) for _, F_ in C_), key=np.linalg.norm); c = c/np.linalg.norm(c)      # c = 가장 센 옆 힘의 방향
    wall = (r > rh-.05) & (r < rh+.35) & (d < 0) & (d > -1.5); w_ = np.where(wall, np.clip(((P-np.array(sc))@c)/np.maximum(r, .1), 0, None), 0.); MODE = [('자리면 '+'xyz'[k], ring/ring.sum(), np.eye(3)[k]) for k in range(3)]+[('구멍 벽', w_/w_.sum(), c)]; KN = []
    for k, wt, dr in MODE:
        f = np.zeros(3*nn); i_ = np.flatnonzero(wt); [np.add.at(f, 3*el[i_].ravel()+j, np.repeat(wt[i_]*dr[j]/8, 8)) for j in range(3)]; f *= free; u = np.zeros(3*nn); R = f.copy(); z = R/dg; p = z.copy(); rz = R@z
        for it in range(6000):
            Ap = A(p); a = rz/(p@Ap); u += a*p; R -= a*Ap
            if np.linalg.norm(R) < 1e-5*np.linalg.norm(f): break
            z = R/dg; rn = R@z; p = z+rn/rz*p; rz = rn
        U.append(u); KN.append(round(float(2300/(f@u)))); print(n, k, dr.round(2), '번', it, '단단함 N/mm (E 2300)', KN[-1], f'{time.time()-t0:.0f}s', flush=True)
    sg = np.stack([u[dof]@CB.T for u in U]); G = lambda v: (lambda a: (a.__setitem__(S, v), a)[1])(np.zeros(S.shape)); ball = np.stack(np.meshgrid(*[np.arange(-5, 6)]*3, indexing='ij')); ball = ((ball**2).sum(0) <= 25).astype(float); cub = np.ones((3, 3, 3)); from scipy.signal import fftconvolve as fc
    def smooth(k): w = np.maximum(fc(G(E), k, 'same'), 1e-3)[S]; return np.stack([np.stack([fc(G(E*sg[i][:, j]), k, 'same')[S]/w for j in range(6)], 1) for i in range(4)])
    av, ce = smooth(ball), smooth(cub); far = np.min([P[:, i]-b[2*i] for i in range(3)]+[b[2*i+1]-P[:, i] for i in range(3)], 0) > 1.6; res = []
    def sf(q_): T = np.zeros((len(q_), 3, 3)); T[:, 0, 0], T[:, 1, 1], T[:, 2, 2] = q_[:, :3].T; T[:, 0, 1] = T[:, 1, 0] = q_[:, 3]; T[:, 1, 2] = T[:, 2, 1] = q_[:, 4]; T[:, 0, 2] = T[:, 2, 0] = q_[:, 5]; return np.stack([np.linalg.eigvalsh(T)[:, 2]/20, q_[:, 0]/11.4], 1)*far[:, None]
    for nm, F_, G_ in [(k_, f_, np.r_[f_, 0.]) for k_, f_ in C_]+[(k_+' / 옆 힘은 구멍 벽', f_, np.r_[f_*(np.arange(3) == ax), np.linalg.norm(f_*(np.arange(3) != ax))]) for k_, f_ in C_ if (f_*(np.arange(3) != ax))@c > .7*np.linalg.norm(f_*(np.arange(3) != ax))]:
        a, c1 = sf(np.tensordot(G_, av, 1)), sf(np.tensordot(G_, ce, 1)); i, j = np.unravel_index(a.argmax(), a.shape); m = c1.max(1); k = int(m.argmax()); res.append(dict(하중=nm, 힘=F_.round(1).tolist(), 평균=round(float(1/max(a.max(), 1e-6)), 2), how=('당김', '층 사이')[j], at=P[i].round(1).tolist(), 한칸=round(float(1/max(m[k], 1e-6)), 2), 한칸_자리=P[k].round(1).tolist()))
    res.sort(key=lambda v: min(v['평균']/1.8, v['한칸']/1.2)); [print('  ', v) for v in res[:2]+[v for v in res if v['하중'].startswith('실제') and '위 돌풍' in v['하중'] and '안 높음' in v['하중']]]; print(n, '칸', len(I), '누르는 칸', int(ring.sum()), f'{time.time()-t0:.0f}s', flush=True); return dict(칸=len(I), 힘=JN, 단단함=dict(zip([k[0] for k in MODE], KN)), sha=str(Z['sha']), made=datetime.datetime.now().isoformat(timespec='seconds'), rows=res[:6], 하중수=len(res))
if __name__ == '__main__':
    if '--힘' in sys.argv: i_ = sys.argv.index('--힘'); JN = sys.argv[i_+1]; del sys.argv[i_:i_+2]
    OLD = '--옛' in sys.argv      # 이미 낸 판 (out/_old_<판>.3mf 로 꺼내 둠) 을 봄. 이름 앞에 '옛' 을 붙임
    if OLD: sys.argv.remove('--옛')
    if '--모두' in sys.argv: sys.argv.remove('--모두'); pre = sys.argv.pop(2); every(); sys.argv += [k for k in W if k.startswith(pre) and k.count('_') == 2 and k[-1].isdigit()]      # python neck_fe.py 풀기 앞덮개 --모두
    if OLD: W.update({'옛'+k: (f'../out/_old_{v[0]}', *v[1:]) for k, v in list(W.items())}); sys.argv[2:] = ['옛'+k for k in sys.argv[2:]]
    if sys.argv[1] == '만들기': make(sys.argv[2:])
    else:
        F_ = OUT/'neck_fe.json'; J = json.load(open(F_, encoding='utf8')) if F_.exists() else {}
        for n in sys.argv[2:] or W: J[n] = solve(n); json.dump(J, open(F_, 'w', encoding='utf8', newline='\n'), ensure_ascii=False, indent=1)
