"""C6 V 판 봉 소켓을 입체로 풀고, 봉 (Ø10/8) 을 탄성 받침 위 보로 이어 손 50 N 을 봄 -> out/c6_3d.json. python c6_3d.py h 이름=지름,시작w ...
좌표 = 판 좌표 (x 앞뒤, v 두께, w 판 길이). 구역 x 882~938, w 1~48. 살 = STEP 안쪽 가운데 겉벽 한 줄 0.45 (격자 한 칸) + 꽉 채운 보강 (rodA, rodB, 나사 기둥) + 50 % 채운 봉 둘레 (굳기·세기 0.35배로 봄, 가정). 자이로이드는 안 셈.
잡는 곳: 꼬리관에 붙은 면, 가운데 갈린 면 (다른 쪽과 붙음). 앞뒤로 자른 면은 풀어 둠. 봉은 풀 없이 틈 0.2, 밀기만. 손 50 N 은 w 167 에서 판 면에 수직."""
from spar_hub3d import *; from hub_ring_fe import C6; XR = 910.
def beam(n, dy, EI):
    K = np.zeros((2*n, 2*n))
    for i in range(n-1): a = 12*EI[i]/dy**3; q = [2*i, 2*i+1, 2*i+2, 2*i+3]; K[np.ix_(q, q)] += a*np.array([[1, dy/2, -1, dy/2], [dy/2, dy*dy/3, -dy/2, dy*dy/6], [-1, -dy/2, 1, -dy/2], [dy/2, dy*dy/6, -dy/2, dy*dy/3]])
    return K
PDz = C['pod']; EIr = 53700*np.pi/64*(10**4-8**4)
def geom(h):
    m = load('C6_R'); q = (m.vertices-C6[:, 3])@C6[:, :3]; m = trimesh.Trimesh(q[:, [2, 0, 1]], m.faces, process=False); e = (np.arange(882, 938+h/2, h), np.arange(1, 48.5, 1.), np.arange(-16, 32+h/2, h)); ax = [q[:-1]+np.diff(q)/2 for q in e]; X, Z = np.meshgrid(ax[0], ax[2], indexing='ij'); I0 = np.zeros([len(a) for a in ax], bool); SK = I0.copy()
    for j, w in enumerate(ax[1]): S = cut(m, float(w)+.013); I0[:, j] = shapely.contains_xy(S, X, Z); SK[:, j] = I0[:, j] & ~shapely.contains_xy(S.buffer(-max(.45, h)), X, Z)
    return e, ax, I0, SK
def solve(h, G_, D, w0):
    e, ax, I0, SK = G_; X, Y, Z = np.meshgrid(*ax, indexing='ij'); r = np.hypot(X-XR, Z); so = ((r < 8.7) & (Y > 3.5) & (Y < 13)) | ((r < D/2) & (Y > w0)) | ((np.hypot(X-XR, Y-16) < 4.4) & (abs(Z) < 18)); ha = (r < 7.7) & (Y > 3.5); E_ = np.where(so | SK, 1., np.where(ha, .35, 0))*(I0 & (r > 5.2)); V = E_ > 0; from scipy.ndimage import label; lb = label(V)[0]; V = lb == np.bincount(lb[(r < 7) & V]).argmax(); I, J_, K_ = np.nonzero(V); em = E_[I, J_, K_]; S = [len(a) for a in e]; n = np.stack([((I+a)*S[1]+J_+b)*S[2]+K_+c for a in (0, 1) for b in (0, 1) for c in (0, 1)], 1); us, n = np.unique(n, return_inverse=True); n = n.reshape(-1, 8); N = len(us)
    xyz = np.c_[e[0][us//(S[1]*S[2])], e[1][us//S[2] % S[1]], e[2][us % S[2]]]; W = xyz[:, [0, 2, 1]]@C6[:, :3].T+C6[:, 3]; tz = np.array([G.tube_z(x) for x in W[:, 0]]); gone = (W[:, 1] < .7) | ((np.hypot(W[:, 1], W[:, 2]-tz) < 14.15+1.) & (W[:, 0] < C['pod']['x_tube_end'])); id_ = np.where(gone, -1, np.cumsum(~gone)-1); nf = int((~gone).sum()); Kq, DB = ke(h, 1., h); Kq = Kq*2700; K_s = None; m = id_[n]; b0 = Kq.reshape(8, 3, 8, 3).transpose(0, 2, 1, 3); print('  칸', len(I), '잡은 점', int(gone.sum()), flush=True)
    for k0 in range(0, len(n), 30000):
        q = m[k0:k0+30000]; i_, j_ = np.repeat(q[:, :, None], 8, 2), np.repeat(q[:, None, :], 8, 1); ok = (i_ >= 0) & (j_ >= 0); d_ = (b0[None]*em[k0:k0+30000][:, None, None, None, None])[ok]; A_ = sp.coo_matrix((d_.ravel(), ((i_[ok][:, None, None]*3+np.arange(3)[None, :, None]).repeat(3, 2).ravel(), (j_[ok][:, None, None]*3+np.arange(3)[None, None, :]).repeat(3, 1).ravel())), (3*nf, 3*nf)).tocsr(); K_s = A_ if K_s is None else K_s+A_
    t0 = time.time(); act = np.repeat(~gone, 3); d = (n[:, :, None]*3+np.arange(3)).reshape(-1, 24); cx, cy, cz = ax[0][I], ax[1][J_], ax[2][K_]; rr = np.hypot(cx-XR, cz); Yc = np.arange(7.5, 48, 3.); o = {}
    Fv = {}
    for sg in (1, -1):
        for b, y in enumerate(Yc):
            k = (rr < 5.2+1.2*h) & (cz*sg > 0) & (abs(cy-y) < 1.5); c = cz[k]*sg/rr[k]*em[k]; q = c/(c*abs(cz[k])/rr[k]).sum(); f = np.zeros(3*N)
            for a in range(8): np.add.at(f, 3*n[k, a], q*(cx[k]-XR)/rr[k]/8); np.add.at(f, 3*n[k, a]+2, q*cz[k]/rr[k]/8)
            Fv[sg, b] = f
    import hashlib; tag = hashlib.sha256((HERE/'step/C6_R.step').read_bytes()).hexdigest()[:8]; last = {}
    def unit(sg, b):      # 띠 하나를 1 N 으로 누른 해. 닿는 띠만 필요할 때 풀고 파일에 남김 (중간에 끊겨도 이어짐)
        if (sg, b) in o: return o[sg, b]
        fn = HERE/f'out/c6_unit_{tag}_{h:g}_{D:g}_{w0:g}_{sg}_{b}.npz'
        if fn.exists(): z = np.load(fn); o[sg, b] = (z['c'], z['s']); return o[sg, b]
        f = Fv[sg, b]; res = []; x_ = jac(K_s, f[act], last.get(sg), res); last[sg] = x_; u = np.zeros(3*N); u[act] = x_; o[sg, b] = (np.array([Fv[sg, a]@u for a in range(len(Yc))]), ((u[d]@DB.T)*2700*em[:, None]).astype(np.float32)); np.savez_compressed(fn, c=o[sg, b][0], s=o[sg, b][1]); print('   ', sg, Yc[b], len(res), round(time.time()-t0), flush=True); return o[sg, b]
    R = []; yw = np.arange(6, 168.); nn = len(yw); 
    for sg in (1, -1):      # 손이 + 로 밂: 입구에서 봉이 + 면을, 속 끝에서 - 면을 누름
        for g, cp in ((.15, 1.), (.25, 1.), (.15, 1/.75), (.15, .8)):
            K0 = beam(nn, 1., np.full(nn, EIr)); f = np.zeros(2*nn); f[2*(nn-1)] = 50.; WW = np.zeros((len(Yc), 2*nn)); [WW.__setitem__((j, 2*np.nonzero(abs(yw-c) < 1.6)[0]), 1/3) for j, c in enumerate(Yc)]; cb = np.zeros(len(Yc), int); cb[-1] = 1; cb[0] = -1; nb = len(Yc); Cm = np.zeros((nb, nb))
            for it in range(200):
                for a in range(nb):
                    for b in range(nb): Cm[a, b] = unit(sg*cb[b], b)[0][a]*cp if cb[a]*cb[b] > 0 else 0.
                J = np.nonzero(cb)[0]; S_ = np.linalg.inv(Cm[np.ix_(J, J)]); K = K0+1e-6*np.eye(2*nn)+WW[J].T@S_@WW[J]; b_ = f+WW[J].T@S_@(cb[J]*g); uu = np.linalg.solve(K, b_); rf = np.zeros(nb); rf[J] = S_@(WW[J]@uu-cb[J]*g); w_ = WW@uu; new = np.where(cb != 0, np.where(rf*cb > -1e-6, cb, 0), np.where(w_ > g+1e-6, 1, np.where(w_ < -g-1e-6, -1, 0)))
                if (new == cb).all(): break
                if it > 40: t = np.zeros(nb, bool); t[it % 3::3] = 1; new = np.where(t, new, cb)
                cb = new
            s = sum(abs(rf[b])*unit(int(sg*np.sign(rf[b])), b)[1] for b in range(nb) if abs(rf[b]) > 1e-9); M = np.zeros((len(s), 3, 3)); M[:, 0, 0], M[:, 1, 1], M[:, 2, 2] = s[:, :3].T; M[:, 0, 1] = M[:, 1, 0] = s[:, 3]; M[:, 1, 2] = M[:, 2, 1] = s[:, 4]; M[:, 0, 2] = M[:, 2, 0] = s[:, 5]; v = np.abs(np.linalg.eigvalsh(M)).max(1)/np.where(em < 1, .35, 1.); i = int(np.argmax(v*(em == 1))); i2 = int(np.argmax(v*(em < 1))); R.append(dict(h=h, D=D, w0=w0, dir=sg, gap=g, comp=round(cp, 2), it=it, bands=rf.round(1).tolist(), MPa=round(float(v[i]), 1), at=[round(float(q), 1) for q in (cx[i], cz[i], cy[i])], sf=round(20/float(v[i]), 2), half_sf=round(20/float(max(v[i2], 1e-6)), 2), half_at=[round(float(q), 1) for q in (cx[i2], cz[i2], cy[i2])], p999=round(float(np.percentile(v[em == 1], 99.9)), 1)))
    return R
if __name__ == '__main__':
    h = float(sys.argv[1]); g = geom(h); F_ = HERE/'out/c6_3d.json'; O = json.load(open(F_, encoding='utf8'))['rows'] if F_.exists() else []
    for a in sys.argv[2:]:
        D, w0 = map(float, a.split(',')); R = solve(h, g, D, w0); O = [q for q in O if (q['h'], q['D'], q['w0']) != (h, D, w0)]+R; w = min(R, key=lambda q: q['sf']); print(h, D, w0, '가장 나쁜', w, '| 반 채운 곳', min((q['half_sf'], q['half_at']) for q in R), flush=True); F_.write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), bump=C['pod']['mouth_up'], rows=O), ensure_ascii=False, indent=1), encoding='utf8')
