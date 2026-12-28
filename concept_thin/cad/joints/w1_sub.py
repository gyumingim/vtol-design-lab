"""W1 (바깥 날개 뿌리) 의 얇은 겉벽 0.5 를 국소 상세 모델로 다시 풂 -> out/w1_sub.json.  python w1_sub.py global 412 .5 | python w1_sub.py sub .5 6 (겉벽을 몇 칸으로 나눌지: 3 이상)
global: ospar_edge3d.py 와 같은 칸 풀이 + 안쪽 스파가 고리 (y 429~450) 를 누르는 힘. 마디 변위를 저장. sub: x 204~224, y 421~437, z 74~90 을 잘라 경계 마디에 그 변위를 주고 0.5/칸수 격자로 풂.
층 사이 당김 = y 방향 응력, 지름 2.0 mm 공 안 살의 평균."""
import sys, faulthandler; faulthandler.enable(); MODE, *REST = sys.argv[1:]; sys.argv = [sys.argv[0], *[a for a in REST if '=' in a]]
from ospar_edge3d import *; import ospar_edge3d as O3, itertools, pickle
import scipy.linalg as sla; _ns = np.linalg.solve; np.linalg.solve = lambda a, b: sla.solve(a, b) if a.ndim == 2 else _ns(a, b)      # 노트북 numpy 가 큰 행렬에서 죽음
BI = [(429, 431.5), (431.5, 436), (436, 443), (443, 450)]; BOX = (204., 224., 421., 437., 74., 90.)
def W1geo(ax, X, Z, t):
    v_, f_ = pickle.load(open(HERE.parent/'wingtail/out/air.pkl', 'rb'))['air']['W1_R']; m1 = trimesh.Trimesh(np.asarray(v_, float)[:, [1, 0, 2]], f_, process=False); V = np.zeros([len(a) for a in ax], bool)
    for j, y in enumerate(ax[1]):
        S = cut(m1, float(y)+.0013); K = shapely.contains_xy(S, X, Z); c = osp(y); r = np.hypot(X-c[0], Z-c[2]); r2 = np.hypot(X-207., Z-73.5); assert y > 414
        V[:, j] = ((K & ~shapely.contains_xy(S.buffer(-t), X, Z)) | (K & (r2 < 12.7) & (y > 429))) & (r > RO)
    return V
def asm(n, id_, Kq, nf):
    m = id_[n]; bl = Kq.reshape(8, 3, 8, 3).transpose(0, 2, 1, 3)[None]; out = None
    for k0 in range(0, len(n), 30000):
        q = m[k0:k0+30000]; i_, j_ = np.repeat(q[:, :, None], 8, 2), np.repeat(q[:, None, :], 8, 1); ok = (i_ >= 0) & (j_ >= 0); d_ = np.broadcast_to(bl, (len(q), 8, 8, 3, 3))[ok]; A_ = sp.coo_matrix((d_.ravel(), ((i_[ok][:, None, None]*3+np.arange(3)[None, :, None]).repeat(3, 2).ravel(), (j_[ok][:, None, None]*3+np.arange(3)[None, None, :]).repeat(3, 1).ravel())), (3*nf, 3*nf)).tocsr(); out = A_ if out is None else out+A_
    return out
def rbm(xyz):
    x0, y0, z0 = (xyz-xyz.mean(0)).T; B = np.zeros((3*len(xyz), 6)); B[0::3, 0] = B[1::3, 1] = B[2::3, 2] = 1; B[0::3, 3], B[1::3, 3] = -y0, x0; B[1::3, 4], B[2::3, 4] = -z0, y0; B[0::3, 5], B[2::3, 5] = z0, -x0; return B
amg = lambda K, B: pyamg.smoothed_aggregation_solver(K.tobsr((3, 3)), B, strength=('symmetric', dict(theta=.08)), max_coarse=400, coarse_solver='splu')
def nodes(V, E_):
    I, J, K_ = np.nonzero(V); S = [len(a) for a in E_]; n = np.stack([((I+a)*S[1]+J+b)*S[2]+K_+c for a in (0, 1) for b in (0, 1) for c in (0, 1)], 1); us, n = np.unique(n, return_inverse=True); ix, iy, iz = us//(S[1]*S[2]), us//S[2] % S[1], us % S[2]
    return I, J, K_, n.reshape(-1, 8), np.c_[E_[0][ix], E_[1][iy], E_[2][iz]]
def glob(h):
    V, E_, ax, cn = mask2(412, h); I, J, K_, n, xyz = nodes(V, E_); gone = (xyz[:, 0] == E_[0][0]) | (xyz[:, 0] == E_[0][-1]) | (xyz[:, 2] == E_[2][0]) | (xyz[:, 1] == E_[1][-1]); N = len(xyz); id_ = np.where(gone, -1, np.cumsum(~gone)-1); nf = int((~gone).sum()); Kq, DB = ke(h, HY, h); K = asm(n, id_, Kq*2700, nf); ml = amg(K, rbm(xyz[~gone])); act = np.repeat(~gone, 3); print('global', h, len(I), flush=True)
    cx, cy, cz = ax[0][I]-cn[J, 0], ax[1][J], ax[2][K_]-cn[J, 1]; rr = np.hypot(cx, cz); dx, dz = ax[0][I]-207., ax[2][K_]-73.5; r2 = np.hypot(dx, dz); r2m = r2[(cy > 432) & (r2 < 12)].min(); print('고리 속 반지름', r2m); bx = np.all((xyz >= np.array(BOX)[::2]-1.6) & (xyz <= np.array(BOX)[1::2]+1.6), 1); U = []
    for set_, x_, z_, r_, R0, Bd in (('O', cx, cz, rr, RO, bands(412)), ('I', dx, dz, r2, r2m, BI)):
        for sg in (1, -1):
            u = np.zeros(3*nf)
            for a, b in Bd:
                k = (r_ < R0+1.2*h) & (z_*sg > 0) & (cy > a) & (cy < b); c = z_[k]*sg/r_[k]; q = c/(c*abs(z_[k])/r_[k]).sum(); f = np.zeros(3*N)
                for i in range(8): np.add.at(f, 3*n[k, i], q*x_[k]/r_[k]/8); np.add.at(f, 3*n[k, i]+2, q*z_[k]/r_[k]/8)
                res = []; u = ml.solve(f[act], x0=u, tol=1e-6, maxiter=300, accel='cg', residuals=res); w = np.zeros(3*N); w[act] = u; U.append(w.reshape(-1, 3)[bx]); print(' ', set_, sg, a, b, len(res), flush=True)
    np.savez_compressed(HERE/f'out/w1_glob_{h:g}.npz', xyz=xyz[bx], U=np.stack(U), n=np.array([len(bands(412)), len(BI)]))
def loads(h):      # 보 풀이의 모든 경우: 바깥 띠 힘 + 안쪽 고리 띠 힘
    Zz = {e: dict(np.load(next(q for q in (HERE/f'out/oe_{e}_{h_:g}_{t}_1.npz' for h_ in (h, .55)) if q.exists()))) for e, t in ((411, '13x6'), (412, '17x3'))}; o = []
    for (M, V), dr, (go, wdry), gi, comp in itertools.product(((17.6, 62.), (19.1, 67.3)), (1, -1), (('풀', False), (0., False), (.1, True), (.2, True)), (.15, .25), (.8, 1/.75)):
        P, Q, lam, key, mo = solve(Zz[411], M, V, dr, 0. if go == '풀' else go, gi, comp, 25., True, wdry, 150., go == '풀', Zz[412]); a, b = mo['pw']; v = np.zeros(len(BI))
        for l, k in zip(lam, key):
            if k[0] == 'v' and k[1] >= 429: v[min(np.searchsorted([q[1] for q in BI], k[1], 'left'), len(BI)-1)] += l
        # lam > 0: 날개가 스파 위 -> 스파가 날개 고리 위쪽을 못 누르고 아래쪽을 아래로 누름
        o.append((dict(M=M, dir=dr, go=go, gi=gi, comp=round(comp, 2), ring_N=v.round(0).tolist()), np.r_[a, b, np.maximum(-v, 0), np.maximum(v, 0)]))
    return o
def sub(hg, m, t=.5):
    g = np.load(HERE/f'out/w1_glob_{hg:g}.npz'); L = loads(hg) if not (fl := HERE/f'out/w1_loads_{hg:g}.pkl').exists() else pickle.load(open(fl, 'rb')); print('하중 경우', len(L), flush=True); h = t/m; hy = .2 if h > .13 else .15; ext = lambda a, b, s: np.arange(round((b-a)/s)+1)*s+a; E_ = ext(*BOX[:2], h), ext(*BOX[2:4], hy), ext(*BOX[4:], h); ax = [q[:-1]+np.diff(q)/2 for q in E_]; X, Z = np.meshgrid(ax[0], ax[2], indexing='ij'); V = W1geo(ax, X, Z, t)
    from scipy.ndimage import label; lb = label(V)[0]; V = lb == np.bincount(lb[V]).argmax(); I, J, K_, n, xyz = nodes(V, E_); N = len(xyz); fix = np.zeros(N, bool)
    for d in range(3): fix |= (xyz[:, d] == E_[d][0]) | (xyz[:, d] == E_[d][-1])
    T = cKDTree(g['xyz']); dd, ii = T.query(xyz[fix], 16); print('sub', hg, 'h', round(h, 3), hy, '칸', len(I), '경계', fix.sum(), '가장 먼 바깥 마디', dd[:, 0].max().round(2), flush=True); w = np.exp(-(dd/.8)**2)+1e-9; Ab = np.concatenate([np.ones((*dd.shape, 1)), g['xyz'][ii]-xyz[fix][:, None]], 2); AW = np.einsum('nki,nk,nkj->nij', Ab, w, Ab)+np.diag([1e-9, 1e-3, 1e-3, 1e-3]); G = np.linalg.solve(AW, np.einsum('nki,nk->nik', Ab, w))[:, 0]
    id_ = np.where(fix, -1, np.cumsum(~fix)-1); nf = int((~fix).sum()); Kq, DB = ke(h, hy, h); Kq = Kq*2700; K = asm(n, id_, Kq, nf); ml = amg(K, rbm(xyz[~fix])); d = (n[:, :, None]*3+np.arange(3)).reshape(-1, 24); act = np.repeat(~fix, 3); c = np.c_[ax[0][I], ax[1][J], ax[2][K_]]; b_ = np.array(BOX); far = np.all((c > b_[::2]+3) & (c < b_[1::2]-3), 1); Tc = cKDTree(c); q_ = np.nonzero(far)[0][::max(1, int(far.sum()//20000))]; NN = Tc.query_ball_point(c[q_], 1.); r2 = np.hypot(c[:, 0]-207, c[:, 2]-73.5); rh = r2.min(); hol = (r2 < rh+1.2*h) & (c[:, 1] > 429); print('고리 속 반지름', rh.round(2)); S = []; nO, nI = g['n']
    for k in range(len(g['U'])):
        u = np.zeros(3*N); u.reshape(-1, 3)[fix] = np.einsum('nk,nki->ni', G, g['U'][k][ii]); f = np.zeros(3*N)
        if k >= 2*nO:      # 고리를 누르는 힘 가운데 이 상자 안 몫
            kk = k-2*nO; sg = 1 if kk < nI else -1; a, b = BI[kk % nI]; zz = (c[:, 2]-73.5)*sg; s = hol & (zz > 0) & (c[:, 1] > a) & (c[:, 1] < b)
            if s.any():
                full = 2*sum(np.sin(th)**2 for th in (np.arange(200)+.5)*np.pi/2/200)/200*np.pi/2      # 반원 전체의 세로 합
                dA = h*h/(1.2*h*rh)      # 칸마다 각도 몫 (고리 두께 1.2 h 층)
                q = zz[s]/r2[s]*dA*hy/(b-a)/full
                for i in range(8): np.add.at(f, 3*n[s, i], q*(c[s, 0]-207)/r2[s]/8); np.add.at(f, 3*n[s, i]+2, q*(c[s, 2]-73.5)/r2[s]/8)
        fu = np.zeros(3*N); np.add.at(fu, d, u[d]@Kq); res = []; x = ml.solve((f-fu)[act], tol=1e-6, maxiter=400, accel='cg', residuals=res); u[act] = x; S.append((u[d]@DB.T*2700).astype(np.float32)); print('  띠', k, len(res), flush=True)
    S = np.stack(S); out = []
    for meta, p in L:
        s = np.tensordot(p, S, 1); M = np.zeros((len(s), 3, 3)); M[:, 0, 0], M[:, 1, 1], M[:, 2, 2] = s[:, :3].T; M[:, 0, 1] = M[:, 1, 0] = s[:, 3]; M[:, 1, 2] = M[:, 2, 1] = s[:, 4]; M[:, 0, 2] = M[:, 2, 0] = s[:, 5]; pr = np.abs(np.linalg.eigvalsh(M)).max(1); sy = s[:, 1]
        ay = np.array([sy[i].mean() for i in NN]); ap = np.array([pr[i].mean() for i in NN]); j, k = int(ay.argmax()), int(ap.argmax()); cy_ = np.where(far, sy, 0); out.append({**meta, 'hg': hg, 'm': m, 'h': round(h, 4), 'sf_layer2': round(11.4/max(ay[j], 1e-6), 2), 'at': c[q_[j]].round(1).tolist(), 'sf_layer_cell': round(11.4/cy_.max(), 2), 'at_cell': c[cy_.argmax()].round(1).tolist(), 'sf_pla2': round(20/ap[k], 2), 'sf_pla_cell': round(20/(pr*far).max(), 2)})
    for M in (17.6, 19.1):
        for k in ('sf_layer2', 'sf_layer_cell', 'sf_pla2', 'sf_pla_cell'): q = min((q for q in out if q['M'] == M), key=lambda q: q[k]); print('::', hg, m, M, k, q[k], q['at'] if k == 'sf_layer2' else q['at_cell'] if 'layer' in k else '', q['dir'], q['go'], q['gi'], q['comp'], q['ring_N'], flush=True)
    F = HERE/'out/w1_sub.json'; o = json.load(open(F, encoding='utf8'))['rows'] if F.exists() else []; F.write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), rows=[q for q in o if (q['hg'], q['m']) != (hg, m)]+out), ensure_ascii=False, indent=1, default=float), encoding='utf8', newline='\n')
if __name__ == '__main__':
    r = [a for a in REST if '=' not in a]
    if MODE == 'global': glob(float(r[-1]))
    elif MODE == 'loads': pickle.dump(loads(float(r[0])), open(HERE/f'out/w1_loads_{float(r[0]):g}.pkl', 'wb'))
    else: [sub(float(r[0]), int(k)) for k in r[1:]]
