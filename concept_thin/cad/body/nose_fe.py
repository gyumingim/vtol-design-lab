"""코 덮개 B0 를 얇은 판으로 풂 (요소는 skin_fe.py) -> out/nose_fe_H.json.  python nose_fe.py 칸mm
코에는 날개꼴 단면이 없어 (모터 통) 2차원 압력 대신 넉넉한 값을 씀 (가정): 바깥 위 -2.0, 아래 +1.0, 안쪽 +1.0 (앞 고리로 들어온 바람이 그대로 섬). 눌림은 바깥 +1.0, 안쪽 -1.0. 100 km/h (q 473 Pa).
잡음: 나사 4개만 (이음 혀가 받쳐 주는 것은 안 셈: 안전한 쪽). 두께 CAD -0.10. 응력은 겉면 4 mm2 평균, 나사 둘레 6.5 뺌. 세기는 가정: 당김 20, 층 사이 11.4 MPa"""
import sys, skin_fe as K, nose as N_; from skin_fe import *; from pypardiso import spsolve; from scipy.spatial import cKDTree
h = float(sys.argv[1]); V, T, th, g, Tn, ns = grid('B0', h); V, T, th, Tn, g = map(np.asarray, (V, T, th, Tn, g)); nn = len(V); c = V[T].mean(1); S = Shell(V, T, np.maximum(th-.10, .25)); sc = np.array([(x, s*y, z) for x, y, z in N_.screws() for s in (1, -1)]); q0 = .5*1.225*(100/3.6)**2*1e-6
fix = (np.linalg.norm(V[:, None]-sc[None], axis=2) < max(5., 1.3*h)).any(1) & np.isin(np.arange(nn), T); print('점', nn, '세모', len(T), '잡은 점', int(fix.sum()), '두께', np.percentile(th, [1, 50, 99]).round(2)); kd = np.full(6*nn, 1e-6); kd[(6*np.flatnonzero(fix)[:, None]+np.arange(3)).ravel()] = 1e6; A = (S.K+sp.diags(kd)).tocsr(); A = (A+A.T)*.5
S.M = np.zeros((len(T), 2, 3, 18)); ed = np.array([d[0] for d in S.d])
for e, (_, Q, B, Bb) in enumerate(S.d): S.M[e, 0] = S.D@B@Q[S.im]; S.M[e, 1] = S.D@Bb@Q[S.ib]*S.th[e]/2
p = cKDTree(c).query_ball_point(c, 1.13); a, b = np.repeat(np.arange(len(p)), [len(q) for q in p]), np.concatenate(p).astype(int); m = (S.n[a]*S.n[b]).sum(1) > .8; w = sp.csr_matrix((S.A[b][m], (a[m], b[m])), (len(p),)*2); w = sp.diags(1/np.asarray(w.sum(1)).ravel())@w; far = (np.linalg.norm(c[:, None]-sc[None], axis=2) > 6.5).all(1); pr = lambda z: np.stack([((z[..., 0]+z[..., 1])/2+np.hypot((z[..., 0]-z[..., 1])/2, z[..., 2])).max(1), z[..., 0].max(1)], 1); R = {}
out = np.sign((S.n*g[T].mean(1)).sum(1))[:, None]*S.n
def put(nm, f):
    U = spsolve(A, f.ravel()); q = np.einsum('ekij,ej->eki', S.M, U[ed]); sf = np.stack([q[:, 0]+q[:, 1], q[:, 0]-q[:, 1]], 1); r = pr((w@sf.reshape(len(sf), 6)).reshape(-1, 2, 3))/[20., 11.4]*far[:, None]; ce = pr(sf)/[20., 11.4]*far[:, None]; i, j = np.unravel_index(r.argmax(), r.shape); R[nm] = dict(SF=round(float(1/r[i, j]), 2), how=('당김', '층 사이')[j], at=c[i].round(0).tolist(), 칸하나=round(float(1/ce.max()), 2), move=round(float(np.linalg.norm(U.reshape(-1, 6)[:, :3], axis=1).max()), 2), 나사힘=[[*q_.round(1).tolist(), *(-1e6*U.reshape(-1, 6)[fix & (np.linalg.norm(V-q_, axis=1) < max(5., 1.3*h)), :3].sum(0)).round(1).tolist()] for q_ in sc]); print(nm, R[nm], flush=True)
def pl(p): f = np.zeros((nn, 6)); [np.add.at(f[:, :3], T[:, a], out*(S.A*p)[:, None]*q0/3) for a in range(3)]; return f
e = np.clip((c[:, 2]-56)/20, 0, 1); put('위로 빨림, 안 +1', pl(1-(-2*e+1*(1-e)))); put('둘레 모두 -2, 안 +1', pl(np.full(len(T), 3.))); put('눌림: 밖 +1, 안 -1', pl(np.full(len(T), -2.)))
for x, a in ((-94, 0), (-94, 90), (-70, 0), (-70, 90), (-70, 180), (-42, 0), (-42, 180)):
    t = np.radians(a); i = np.argmin(np.where(np.isin(np.arange(nn), T), np.linalg.norm(V-[x, 45*np.sin(t), 71+45*np.cos(t)], axis=1), 1e9)); k = np.flatnonzero((np.linalg.norm(V-V[i], axis=1) < 7) & np.isin(np.arange(nn), T)); f = np.zeros((nn, 6)); f[k, :3] = -10*g[i]/len(k); put(f'손가락 1 kg {V[i].round(0).tolist()}', f)
json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), h=h, res=R), open(OUT/f'nose_fe_{h:g}.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
