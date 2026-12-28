"""B2 어깨의 뿌리 리브 앞 끝 자리만 잘라 내어 잔 칸으로 푼 것 (x0~x1, y 0 보다 큰 쪽 y0 바깥). 자른 끝과 자리는 전체 풀이 (joint_fe.py save) 의 옮김·돌림을 그대로 줌
  python sub_fe.py 칸mm 전체풀이이름 [쪽 1 / -1] [x0 x1 y0]  -> out/sub_이름_칸.json"""
import sys, skin_fe as K; from skin_fe import *; from pypardiso import spsolve; from scipy.spatial import cKDTree
h = float(sys.argv[1]); gn = sys.argv[2]; X0, X1, Y0 = [float(q) for q in (sys.argv[4:7] or (184, 232, 86))]; Z = np.load(OUT/f'_glob_{gn}.npz'); SIDE = float((sys.argv[3:] or ['1'])[0])
# 그물: skin_fe.grid 를 이 x 자리만 돌림
K.part = lambda q: load('B1')+load('B2'); bb = K.part(0).bounding_box(); GV = Z['V']; GT = Z['T'][(Z['pe'] == 0) & Z['skin']]
class Cut:      # grid 가 x 범위를 부품 상자에서 읽으므로 상자만 바꿔 줌
    def __init__(s, m): s.m = m
    def bounding_box(s): b = list(s.m.bounding_box()); b[0], b[3] = X0-.4, X1+.4; return b
    def __getattr__(s, k): return getattr(s.m, k)
m0 = load('B2'); real = K.Slab; K.part = lambda q: Cut(m0); K.Slab = lambda m: real(getattr(m, 'm', m)); K.ALL = True; f = OUT/f'_subf_{h:g}_{X0:g}_{X1:g}_{Y0*SIDE:g}_{m0.volume():.2f}.npz'
win = lambda y, z: (y*SIDE > Y0) & (z > 66)
if not f.exists():
    one_f = K.F; V, T, th, g, Tn, ns = K.grid('B12', h); k = win(V[T][:, :, 1], V[T][:, :, 2]).all(1); sk = (np.arange(len(T)) < ns)[k]; T, th = T[k], th[k]; u, inv = np.unique(T, return_inverse=True); np.savez(f, V=V[u], T=inv.reshape(-1, 3), th=th, g=g[u], Tn=Tn[u], sk=sk)
z = np.load(f); V, T, th, g, Tn, sk = (z[k] for k in ('V', 'T', 'th', 'g', 'Tn', 'sk')); nn = len(V); S = Shell(V, T, np.maximum(th-.10, .25)); c = V[T].mean(1)
# 끝: 판의 바깥 테두리 점 (한 세모에만 든 변) 가운데 자른 선 위의 것
xl, xh = V[:, 0].min(), V[:, 0].max(); e = np.sort(np.r_[T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]], 1); ue, cn = np.unique(e, axis=0, return_counts=True); fr = np.zeros(nn, bool); fr[ue[cn == 1].ravel()] = 1
cut = (V[:, 0] < xl+.01) | (V[:, 0] > xh-.01) | (fr & (Tn > 0) & ((V[:, 1]*SIDE < Y0+1.5*h) | (V[:, 2] < 66+1.5*h)))
gc = GV[GT].mean(1); tr = cKDTree(gc); U = Z['U'].reshape(-1, 6); Ub = np.zeros((nn, 6))
for i in np.flatnonzero(cut):
    best = None
    for t in tr.query(V[i], 12)[1]:
        a, b, d = GV[GT[t]]; n = np.cross(b-a, d-a); A2 = n@n; w = np.array([np.cross(d-b, V[i]-b)@n, np.cross(a-d, V[i]-d)@n, np.cross(b-a, V[i]-a)@n])/A2; w = np.clip(w, 0, None); w /= w.sum(); p = w@GV[GT[t]]; q = np.linalg.norm(V[i]-p)
        if best is None or q < best[0]: best = (q, w, t, p)
    q, w, t, p = best; u = w@U[GT[t]]; Ub[i] = u; Ub[i, :3] += np.cross(u[3:], V[i]-p)
# 전체 풀이에서 이 자리에 걸린 힘 (압력과 덮개 닿는 힘) 을 가장 가까운 점에 옮김. 리브 점은 같은 식으로 잡음
fg = (Z['f']+Z['fc']).reshape(-1, 6); k = np.flatnonzero((Z['pn'] == 0) & (Z['Tn'] > 0) & (GV[:, 0] > xl) & (GV[:, 0] < xh) & win(GV[:, 1], GV[:, 2]) & (np.abs(fg).max(1) > 0)); F_ = np.zeros((nn, 6)); s_ = np.flatnonzero(Tn > 0); d, j = cKDTree(V[s_]).query(GV[k], 6)
for a, dd, jj in zip(k, d, j): w = 1/(dd+.3); w /= w.sum(); F_[s_[jj]] += w[:, None]*fg[a]
rib = (V[:, 0] > 196) & (V[:, 0] < 274.5) & (Tn == 0) & (np.abs(V[:, 1]*SIDE-103.4) < 2) & (V[:, 2] < 90)
low = np.zeros(nn, bool); r_ = np.flatnonzero((V[:, 0] > 196) & (Tn == 0) & (np.abs(V[:, 1]*SIDE-103.4) < 2))
for x in np.unique(V[r_, 0].round(3)): q = r_[np.abs(V[r_, 0]-x) < .01]; low[q[V[q, 2] < V[q, 2].max()-1.]] = 1      # 턱의 가운데와 밑 점 (전체 풀이와 같이)
low = np.zeros(nn, bool); low[r_] = 1; rib = low
kd = np.full(6*nn, 1e-6); rhs = F_.ravel().copy(); b = (6*np.flatnonzero(cut)[:, None]+np.arange(6)).ravel(); kd[b] = 1e7; rhs[b] += 1e7*Ub.ravel()[b]
th_ = 0.
if Z['piv'][0]: k = Z['rib'] & (GV[:, 1]*SIDE > 0); r = GV[k, 0]-207; th_ = float((r@U[k, 2])/(r@r))      # 리브가 돈 각
k = np.flatnonzero(rib & ~cut); kd[6*k+2] = 1e5; rhs[6*k+2] += 1e5*th_*(V[k, 0]-207)
A = (S.K+sp.diags(kd)).tocsr(); A = (A+A.T)*.5; u = spsolve(A, rhs)
ed = np.array([d[0] for d in S.d]); M = np.zeros((len(T), 2, 3, 18))
for i, (_, Q, B, Bb) in enumerate(S.d): M[i, 0] = S.D@B@Q[S.im]; M[i, 1] = S.D@Bb@Q[S.ib]*S.th[i]/2
p = cKDTree(c).query_ball_point(c, 1.13); a, b = np.repeat(np.arange(len(p)), [len(q) for q in p]), np.concatenate(p).astype(int); m = ((S.n[a]*S.n[b]).sum(1) > .8) & (sk[a] == sk[b]); w = sp.csr_matrix((S.A[b][m], (a[m], b[m])), (len(p),)*2); w = sp.diags(1/np.asarray(w.sum(1)).ravel())@w
q = np.einsum('ekij,ej->eki', M, u[ed]); sf = np.stack([q[:, 0]+q[:, 1], q[:, 0]-q[:, 1]], 1); pr = lambda z: np.stack([((z[..., 0]+z[..., 1])/2+np.hypot((z[..., 0]-z[..., 1])/2, z[..., 2])).max(1), z[..., 0].max(1)], 1)/[20., 11.4]
ce = pr(sf); av = pr((w@sf.reshape(len(sf), 6)).reshape(-1, 2, 3)); SCR = [q for q in BO.bodyscrews()]; ok = (np.hypot(c[:, None, 0]-np.array([q.x for q in SCR]), c[:, None, 1]-np.array([q.y for q in SCR])) > 6.5).all(1) & (c[:, 0] > xl+5) & (c[:, 0] < xh-5) & (c[:, 1]*SIDE > Y0+4) & (c[:, 2] > 71); R = u.reshape(-1, 6)[:, 2]; fz = 1e5*(th_*(V[k, 0]-207)-R[k])
print('점', nn, '칸', h, '리브 돌림', round(th_*1e3, 3), 'mrad, 리브가 당기는 힘 (x, N):', [(round(float(x)), round(float(fz[np.abs(V[k, 0]-x) < .01].sum()), 1)) for x in np.unique(V[k, 0].round(3))])
o = np.argsort(-(av.max(1)*ok)); pick = []
for i in o:
    if all(np.linalg.norm(c[i]-c[j]) > 6 for j in pick): pick.append(i)
    if len(pick) == 6: break
res = [dict(SF=round(float(1/av[i].max()), 2), how=('당김', '층 사이')[int(av[i].argmax())], at=c[i].round(1).tolist(), t=round(float(th[i]), 2), 살대=bool(~sk[i]), 칸하나=round(float(1/ce[i].max()), 2), 막=(q[i, 0, 0]).round(1).item(), 휨=(q[i, 1, 0]).round(1).item()) for i in pick]; [print(r) for r in res]
json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), h=h, glob=gn, b2_g=round(m0.volume()*RHO, 2), res=res, 칸하나_최저=round(float(1/(ce.max(1)*ok).max()), 2)), open(OUT/f'sub_{gn}_{h:g}_{SIDE:g}_{X0:g}.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
if '--map' in sys.argv or 1:      # 위쪽 띠의 x 마다 가장 큰 층 사이 응력
    for a in np.arange(xl, xh, 4): i = ok & (c[:, 0] >= a) & (c[:, 0] < a+4); i.any() and print(round(float(a)), 'σx/11.4', {f'y{y}': round(float((av[:, 1]*i*(np.abs(c[:, 1]*SIDE-y) < 1.5)*sk).max()), 2) for y in (90, 93, 96, 99, 102, 105, 108)}, '턱', round(float((av[:, 1]*i*~sk).max()), 2))
