"""몸통 이음 1-2, 2-3 접착의 판정값 (12-25 밤): 날개 이음과 같은 판정법 (joint_tcd: 임계 거리법, s0 = 5 / 10 / 15 MPa 셋 가운데 가장 낮은 안전율, 합격선 2.0). 저장된 변위만 읽음 (다시 풀지 않음).
fea_surf 의 접착 값은 반지름 1 mm 안 평균의 가장 큰 곳 = 한 점 값이라 판정에 쓰지 않음 (맞댐 모서리는 칸을 줄일수록 커지는 자리).
맞댄 면 = 바깥·안쪽 가장자리에서 안으로 2L (또는 맞댄 깊이 끝) x 둘레 ±0.75 mm 평균. 고리·입술 면 = 앞뒤 방향 2L x 둘레 ±0.75 mm 창을 끝에서 끝까지 옮겨 가장 큰 곳.
껍질 힘 N/mm = 이음 앞뒤 13 mm 벽의 막 힘 (당김 + 전단, 둘레 5 mm 평균) = 띠 하나로 넘겨야 할 때 필요한 힘.   python tools/joint_body.py <변위 npz> <결과 json>"""
import sys, json, datetime, numpy as np, manifold3d as m3; f_, out = sys.argv[1:3]; sys.argv = ['x', '3', *[a for a in sys.argv[3:]]]
import fea_body as B, fea_surf as SF, fea_core as C; from scipy.spatial import cKDTree; from matplotlib.path import Path
S0 = 5.; GC, EP = .055, 3000/(1-.35**2); CRIT = {k*S0: 2/np.pi*GC*EP/(k*S0)**2 for k in (1, 2, 3)}; ws = .75      # joint_tcd.py 와 같은 값
d = np.load(f_, allow_pickle=True); V, F = B.G['geo']['body_pads']; g = SF.Light(d['X'], float(sys.argv[1]), V, F, B.walls, B.LAY, B.solid); M = m3.Manifold(m3.Mesh(np.asarray(V, np.float32)[:, [1, 2, 0]].copy(order='C'), np.asarray(F, np.uint32)))
def trac(u, p, n): S = SF.at(g, u, p); T = np.empty((len(p), 3, 3)); [T.__setitem__((slice(None), i, j), S[:, q]) or T.__setitem__((slice(None), j, i), S[:, q]) for q, (i, j) in enumerate(C.VOI)]; return np.einsum('kij,kj->ki', T, n)
def sf(t, n): sn = np.einsum('ij,ij->i', t, n); tau = np.linalg.norm(t-sn[:, None]*n, axis=1); return np.hypot(np.clip(sn, 0, None), tau)
def butt(J, RG):
    pol = [np.array(q) for q in M.slice(J+.02).to_polygons()]; a = .3; lo = np.min([q.min(0) for q in pol], 0); hi = np.max([q.max(0) for q in pol], 0); G_ = np.stack(np.meshgrid(np.arange(lo[0], hi[0], a), np.arange(lo[1], hi[1], a), indexing='ij'), -1).reshape(-1, 2); inn = np.zeros(len(G_), int)
    for q in pol: inn += Path(np.r_[q, q[:1]]).contains_points(G_)
    p = G_[inn % 2 == 1]; p3 = np.c_[np.full(len(p), J), p]; tr = cKDTree(RG[3]); r, i = tr.query(p3); ok = (((p3-RG[3][i])*RG[4][i]).sum(1) > .1) | (r > 4); p, p3 = p[ok], p3[ok]; e, n = [], []
    for q in pol:      # 자유 가장자리 점과 안쪽 방향 (안팎은 점을 찍어 봄)
        q = np.r_[q, q[:1]]; s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1))]; t = np.arange(.3, s[-1], .8); x = np.stack([np.interp(t, s, q[:, k]) for k in (0, 1)], 1); y = np.stack([np.interp((t+.05) % s[-1], s, q[:, k]) for k in (0, 1)], 1)-x; y /= np.linalg.norm(y, axis=1)[:, None]+1e-12; m = np.stack([-y[:, 1], y[:, 0]], 1); c = sum(Path(w).contains_points(x+.1*m).astype(int) for w in pol) % 2; m[c == 0] *= -1; e.append(x); n.append(m)
    e, n = np.concatenate(e), np.concatenate(n); r, _ = cKDTree(p).query(e); k = r < .5; e, n = e[k], n[k]; t = cKDTree(p); I = {}
    for s0, D in CRIT.items():
        L = []
        for x, m in zip(e, n): i = np.array(t.query_ball_point(x+m*D/2, D/2+ws+.3), int); q = p[i]-x; dd = q@m; w = q@[-m[1], m[0]]; L.append(i[(dd > -.1) & (dd < max(D, .5)) & (np.abs(w) < ws)])
        I[s0] = L
    return p3, e, I
END = lambda N, P: (N[:, 2] > .9) & (P[:, 2] > 45)      # 입술의 위 끝면 (덩이·뚜껑 테두리와 맞닿는 두께 2 mm 자리): 옆 면과 따로 봄. 떨어져도 입술 끝이 자유로워질 뿐이라, 이음은 이 면 없이 버텨야 함
def ring(RG, end=False):
    P, N = RG[3], RG[4]; k = END(N, P) == end; P, N = P[k], N[k]; t = cKDTree(P); a, b = P[:, 0].min(), P[:, 0].max(); c = np.random.default_rng(0).permutation(len(P))[:6000]; I = {}
    for s0, D in CRIT.items():
        D = min(D, b-a); L = []; x = P[c].copy(); x[:, 0] = np.clip(x[:, 0], a+D/2, b-D/2)
        for y, n in zip(x, N[c]): i = np.array(t.query_ball_point(y, np.hypot(D/2, ws)+.4), int); q = P[i]-y; w = q@np.cross([1., 0, 0], n); L.append(i[(np.abs(q[:, 0]) <= D/2+.01) & (np.abs(w) < ws) & (N[i]@n > .9)])
        I[s0] = L
    return P, N, P[c], I, (a, b)
def worst(t, n, I, e):
    o = {}
    for s0, L in I.items(): T = np.array([t[i].mean(0) if len(i) >= 3 else np.zeros(3) for i in L]); nn = np.array([n[i[0]] if len(i) else [1., 0, 0] for i in L]); q = sf(T, nn); j = int(q.argmax()); o[f'{s0:.0f}'] = (round(s0/max(q[j], 1e-6), 2), np.round(e[j], 1).tolist(), round(float(q[j]), 2))
    return o
R = {}; SH = {}
for J, nm, k_ in ((B.J12, '이음 1-2', ('col1', -1e9)), (B.J23, '이음 2-3', ('lip', B.J23+.3))):
    RG = B.ringpts(*k_); p3, e, I = butt(J, RG); P, N, c, I2, ab = ring(RG); E3 = ring(RG, True) if END(RG[4], RG[3]).any() else None; ae = RG[2][END(RG[1], RG[0])].sum()/.3; print(nm, '위 끝면 mm2', round(float(ae)), '맞댄 면 mm2', round(len(p3)*.09), '고리 면 mm2', round(float(np.sum(RG[2])/.3)), '고리 x', np.round(ab, 1)); o = {}
    mm = (np.abs(np.abs(g.P[:, 0]-J)-13) < 1) & (np.abs(g.N[:, 0]) < .3) & (g.tw < 20); tr = cKDTree(g.P[mm]); nb = tr.query_ball_point(g.P[mm], 2.5)
    for k, u in zip(d['names'], d['U']):
        u = u.astype(float); o[str(k)] = dict(맞댄=worst(trac(u, p3, np.tile([1., 0, 0], (len(p3), 1))), np.tile([1., 0, 0], (len(p3), 1)), I, np.c_[np.full(len(e), J), e]), 고리=worst(trac(u, P, N), N, I2, c))
        if E3: t_ = trac(u, E3[0], E3[1]); o[str(k)]['위끝면'] = worst(t_, E3[1], E3[3], E3[2]); o[str(k)]['위끝면 당김 N (좌우 합)'] = round(float(t_[:, 2].mean()*ae))
        T = trac(u, g.P[mm]-g.N[mm]*(g.tw[mm]/2)[:, None], np.tile([1., 0, 0], (int(mm.sum()), 1)))*g.tw[mm][:, None]; A = np.array([T[i].mean(0) for i in nb]); q = np.hypot(np.clip(A[:, 0], 0, None), np.hypot(A[:, 1], A[:, 2])); j = int(q.argmax()); o[str(k)]['껍질 힘'] = (round(float(q[j]), 1), np.round(g.P[mm][j], 1).tolist())
    R[nm] = o
    for fc in ('맞댄', '고리', *(['위끝면'] if E3 else [])): w = min(((v[fc][s][0], k, s, v[fc][s][1]) for k, v in o.items() for s in v[fc]), key=lambda x: x[0]); print(nm, fc, '판정 안전율', w); [print('    s0', s, min(((v[fc][s][0], k) for k, v in o.items()))) for s in ('5', '10', '15')]
    print(nm, '껍질 힘 최대 N/mm', max((v['껍질 힘'], k) for k, v in o.items()))
open(out, 'w', encoding='utf8').write(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 변위=f_.split('/')[-1], 뜻=__doc__, 임계길이mm={str(k): round(v, 2) for k, v in CRIT.items()}, 이음=R), ensure_ascii=False, indent=1))
