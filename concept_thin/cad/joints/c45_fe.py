"""C45 와 꼬리관을 한 덩어리 격자로 풀어 접착 자리와 살을 봄 -> out/c45_fe.json. python c45_fe.py [h ...]
살 = 저장된 STL. 겉에서 0.9 (벽 두 줄) 안이거나 꽉 채운 보강이면 온 굳기, 나머지 (15 % 채움) 는 굳기 0.03 배 (가정, 세기는 안 봄). 관 = Ø28/24 (덧관 붙음), 핀 구멍 Ø15 뚫림, 굳기는 관 단면 EI (E 70 GPa, 가정) 에 맞춤.
접착은 두께 0 으로 붙은 것으로 봄 (실제보다 뻣뻣해 끝에 더 몰림). 잡는 곳 = 인서트 6쌍 둘레. 옆판에 닿아 받는 도움은 안 셈. 힘 = 꼬리관 끝 (x 895) 에 걸어 x 334 에서 M. 위아래, 옆."""
from spar_hub3d import *; import gc; Q = C['c45']; M0 = 1.03*JLT if (JLT := json.load(open(HERE.parents[1]/'layout.json', encoding='utf8'))['loads']['joint_loads']['3.6']['tail']) else 0; PLA, SH, T0 = 20., 11.4, 69.
def rows(h):
    D = pickle.load(open(HERE/'out/C45.pkl', 'rb')); v, f = D['air']; m = trimesh.Trimesh(v[:, [2, 0, 1]]*[1, 1, 1], f, process=False)      # 단면은 cut() 이 둘째 축에서 자름 -> (z, x, y)
    xs = np.arange(222, 346+h/2, h); ys = np.arange(-31, 31+h/2, h); zs = np.arange(54, 94+h/2, h); e = (xs, ys, zs); ax = [q[:-1]+h/2 for q in e]; Yg, Zg = np.meshgrid(ax[1], ax[2], indexing='ij'); E_ = np.zeros([len(a) for a in ax], np.float32); tub = np.zeros(E_.shape, bool); at = lambda x: np.array([G.tube_z(q) for q in np.atleast_1d(x)])
    for i, x in enumerate(ax[0]):
        r = np.hypot(Yg, Zg-G.tube_z(x)); tub[i] = (r < 14.15) & (r > 12) & (np.hypot(x-286, Zg-72.) > 7.5)
        if x < 334:
            S = m.section(plane_origin=(0, x+.011, 0), plane_normal=(0, 1, 0)); P = [np.asarray(c)[:, [2, 0]] for c in S.discrete]; K = np.zeros(Yg.shape, bool)
            for c in P: K ^= shapely.contains_xy(shapely.Polygon(c), Yg, Zg)
            U = shapely.Polygon(); 
            for c in P: U = U.symmetric_difference(shapely.Polygon(c).buffer(0))
            sk = K & ~shapely.contains_xy(U.buffer(-max(.9, h)), Yg, Zg); so = r < 14.15+Q['ring_wall']
            for sx, sz in Q['screws']: so |= (np.hypot(x-sx, Zg-sz) < 4.75) & (abs(Yg) > 16.6)
            E_[i] = np.where(K & (sk | so), 1., np.where(K, .03, 0))
    I_ = ((Yg[None]*0+(np.repeat((Zg[None]), len(ax[0]), 0)-at(ax[0])[:, None, None])**2)*tub)[len(ax[0])//3].sum()*h*h; Et = 70000*np.pi/64*(28**4-24**4)/I_; E_[tub] = Et/2700; print('h', h, '칸', int((E_ > 0).sum()), '관 E', round(Et), flush=True); return e, ax, E_, tub, at
def go(h, glued=False):      # glued: 볼을 옆판에 접착 (옆판은 안 휜다고 봄 → 가장자리에 더 몰림)
    e, ax, E_, tub, at = rows(h); from scipy.ndimage import label; lb = label(E_ > 0)[0]; E_[lb != np.bincount(lb[tub]).argmax()] = 0; I, J_, K_ = np.nonzero(E_ > 0); em = E_[I, J_, K_].astype(float); S = [len(a) for a in e]; n = np.stack([((I+a)*S[1]+J_+b)*S[2]+K_+c for a in (0, 1) for b in (0, 1) for c in (0, 1)], 1); us, n = np.unique(n, return_inverse=True); n = n.reshape(-1, 8); N = len(us); xyz = np.c_[e[0][us//(S[1]*S[2])], e[1][us//S[2] % S[1]], e[2][us % S[2]]]
    gone = np.zeros(N, bool); fx = []
    for x, z in Q['screws']:
        for q in (1, -1): k = (np.hypot(xyz[:, 0]-x, xyz[:, 2]-z) < 2.+.75*h) & (xyz[:, 1]*q > 21.5) & (xyz[:, 1]*q < 29); gone |= k; fx.append((x, z, q, k))
    ck = [np.zeros(N, bool)]*2
    if glued:
        ck = []
        for q in (1, -1):
            k = np.zeros(N, bool)
            for x0, x1, Yc, z0_, z1_ in ((222, 232.4, Q['y_plate'], *Q['front_z']), (235, 260, Q['y_free'], *Q['front_z']), (284, 334, Q['y_plate'], Q['rear_z'][0], 80.)): k |= (abs(xyz[:, 1]*q-Yc) < .8*h) & (xyz[:, 1]*q > Yc-.8*h) & (xyz[:, 0] > x0-.1) & (xyz[:, 0] < x1+.1) & (xyz[:, 2] > z0_) & (xyz[:, 2] < z1_)
            ck.append(k); gone |= k
    id_ = np.where(gone, -1, np.cumsum(~gone)-1); nf = int((~gone).sum()); Kq, DB = ke(h, h, h); b0 = (Kq*2700).reshape(8, 3, 8, 3).transpose(0, 2, 1, 3); K_s = None; m = id_[n]
    for k0 in range(0, len(n), 30000):
        q = m[k0:k0+30000]; i_, j_ = np.repeat(q[:, :, None], 8, 2), np.repeat(q[:, None, :], 8, 1); ok = (i_ >= 0) & (j_ >= 0); d_ = (b0[None]*em[k0:k0+30000][:, None, None, None, None])[ok]; A_ = sp.coo_matrix((d_.ravel(), ((i_[ok][:, None, None]*3+np.arange(3)[None, :, None]).repeat(3, 2).ravel(), (j_[ok][:, None, None]*3+np.arange(3)[None, None, :]).repeat(3, 1).ravel())), (3*nf, 3*nf)).tocsr(); K_s = A_ if K_s is None else K_s+A_; del A_, d_; gc.collect()
    act = np.repeat(~gone, 3); ml = None
    if pyamg: xf = xyz[~gone]; x0, y0, z0 = (xf-xf.mean(0)).T; Bn = np.zeros((3*nf, 6)); Bn[0::3, 0] = Bn[1::3, 1] = Bn[2::3, 2] = 1; Bn[0::3, 3], Bn[1::3, 3] = -y0, x0; Bn[1::3, 4], Bn[2::3, 4] = -z0, y0; Bn[0::3, 5], Bn[2::3, 5] = z0, -x0; ml = pyamg.smoothed_aggregation_solver(K_s.tobsr((3, 3)), Bn, strength=('symmetric', dict(theta=.08)), max_coarse=400, coarse_solver='splu')
    d = (n[:, :, None]*3+np.arange(3)).reshape(-1, 24); cx, cy, cz = ax[0][I], ax[1][J_], ax[2][K_]; tz = at(cx); rr = np.hypot(cy, cz-tz); isT = tub[I, J_, K_]; nr = np.c_[0*cx, cy/rr, (cz-tz)/rr]; end = isT & (I == I.max()); O = []; xe = float(e[0][-1])
    def react(u):
        fr = np.zeros(3*N)
        for k0 in range(0, len(n), 50000): np.add.at(fr, d[k0:k0+50000].ravel(), ((u[d[k0:k0+50000]]@(Kq*2700).T)*em[k0:k0+50000, None]).ravel())
        return fr
    for c, a_, j in (('위아래', cz-tz, 2), ('옆판 비틀림', cz-tz, 2), ('옆', cy, 1), ('옆, 옆판이 받침', cy, 1)):
        if glued and '비틀림' not in c: continue      # 끝 단면: 휨 (앞뒤 힘) + 전단. 접착이 다 이어져 있어 위/아래는 부호만 바뀜
        P = M0*1e3/(895-334) if '비틀림' not in c else 0.; Mz = P*(895-xe); f = np.zeros(3*N); q = Mz*a_[end]/(a_[end]**2).sum(); t = P/end.sum()
        for a in range(8): np.add.at(f, 3*n[end, a], q/8); np.add.at(f, 3*n[end, a]+j, -t/8)
        if '받침' in c:      # 미는 쪽 볼이 옆판에 닿아 받음 (옆판은 안 휜다고 봄: 실제는 이 둘 사이)
            pl = ~gone & (((xyz[:, 1] > Q['y_plate']-.8*h) & (xyz[:, 0] > 286) & (xyz[:, 0] < 334.5)) | ((xyz[:, 1] < -Q['y_free']+.8*h) & (xyz[:, 0] > 233) & (xyz[:, 0] < 260.5))); K_s = K_s+sp.diags(np.where((np.repeat(pl, 3) & (np.arange(3*N) % 3 == 1))[act], 1e5, 0.)); K_s = K_s.tocsr(); ml = None
        res = []; sv = lambda f_: ml.solve(f_, tol=1e-6, maxiter=400, accel='cg', residuals=res) if ml else jac(K_s, f_, None, res); u = np.zeros(3*N)
        if '비틀림' not in c: u[act] = sv(f[act])
        else:      # 두 옆판이 y 축 둘레로 거꾸로 돎: 오른쪽 나사들을 통째로 (x, z, 돌림) 움직인 세 해를 더해 알짜힘 0, 짝힘 T0 가 되게. 이 짝힘을 이 토막 혼자 다 받는다고 봄 (안장·B8 이 나누는 몫은 뺀 것이 아님)
            Rk = np.any([k for *_, q_, k in fx if q_ > 0]+[ck[0]], 0); B_ = []; X0, Z0 = 272., 73.
            for m_ in range(3):
                ug = np.zeros((N, 3)); ug[Rk] = np.c_[xyz[Rk, 2]*0+(m_ == 0)+(m_ == 2)*(xyz[Rk, 2]-Z0)/50, 0*xyz[Rk, 0], (m_ == 1)*1.-(m_ == 2)*(xyz[Rk, 0]-X0)/50]*.1; ug = ug.ravel(); f_ = -react(ug); ug[act] = sv(f_[act]); w = react(ug).reshape(-1, 3)[Rk]; B_.append((ug, [w[:, 0].sum(), w[:, 2].sum(), (w[:, 0]*(xyz[Rk, 2]-Z0)-w[:, 2]*(xyz[Rk, 0]-X0)).sum()]))
            k_ = np.linalg.solve(np.array([b[1] for b in B_]).T, [0, 0, T0*1e3]); u = sum(a*b[0] for a, b in zip(k_, B_)); print('  비틀림 굳기 N m/도', round(T0/np.degrees(abs(k_[2])*.1/50), 1), flush=True)
        s = (u[d]@DB.T)*2700*em[:, None]; T = np.zeros((len(s), 3, 3)); T[:, 0, 0], T[:, 1, 1], T[:, 2, 2] = s[:, :3].T; T[:, 0, 1] = T[:, 1, 0] = s[:, 3]; T[:, 1, 2] = T[:, 2, 1] = s[:, 4]; T[:, 0, 2] = T[:, 2, 0] = s[:, 5]
        g = ~isT & (rr < 14.15+1.1*h) & (cx < 334); tr = np.einsum('kij,kj->ki', T, nr); sn = (tr*nr).sum(1); ta = np.linalg.norm(tr-sn[:, None]*nr, axis=1); th = np.degrees(np.arctan2(cz-tz, cy)) % 360; best = []
        for x0 in range(222, 334, 8):
            for a in range(0, 360, 45):
                k = g & (cx >= x0) & (cx < x0+8) & (th >= a) & (th < a+45)
                if k.sum()*h*h < 40: continue
                best.append((float(np.hypot(sn[k].mean(), np.linalg.norm((tr-sn[:, None]*nr)[k].mean(0)))), x0, a, round(float(sn[k].mean()), 2)))
        best.sort(reverse=True); full = ~isT & (em == 1) & (cx < 333); bad = np.zeros(len(cx), bool)
        for sx, sz in Q['screws']: bad |= (np.hypot(cx-sx, cz-sz) < 2.+1.6*h) & (abs(cy) > 20)
        full &= ~bad; pr = np.abs(np.linalg.eigvalsh(T)).max(1); i = np.argmax(pr*full); l_ = np.argmax(np.abs(s[:, 0])*full); R_ = []
        fr = react(u)
        for x, z, q_, k in fx: w = fr.reshape(-1, 3)[k].sum(0); R_.append((x, z, q_, *[round(float(t), 0) for t in w]))
        ch = []
        if glued:
            w = fr.reshape(-1, 3); A_ = np.zeros(N); ns = 1.
            for q, k in zip((1, -1), ck):
                X_, Z_ = xyz[k, 0], xyz[k, 2]; W_ = w[k]
                for x0 in np.arange(222, 334, 8.):
                    for z0_ in np.arange(60, 94, 8.):
                        t_ = (X_ >= x0) & (X_ < x0+8) & (Z_ >= z0_) & (Z_ < z0_+8)
                        if t_.sum()*h*h > 30: ch.append((round(float(np.linalg.norm(W_[t_].sum(0))/(t_.sum()*h*h)), 2), x0, z0_, q))
            ch.sort(reverse=True); print('  볼 접착 (전체 준 짝힘에서)', ch[:5], flush=True)
        mean = float(np.average([b[0] for b in best])); O.append(dict(h=h, case=c+(', 볼 접착' if glued else ''), cheek_patch=ch[:6], T_Nm=T0 if '비틀림' in c else None, M_Nm=round(M0, 1), P_N=round(P, 0), bond_patch_MPa=[(round(b[0], 2), *b[1:]) for b in best[:6]], bond_mean_MPa=round(mean, 2), pla_max=round(float(pr[i]), 1), pla_at=[round(float(q), 1) for q in (cx[i], cy[i], cz[i])], pla_p999=round(float(np.percentile(pr[full], 99.9)), 1), layer_max=round(float(abs(s[l_, 0])), 1), layer_at=[round(float(q), 1) for q in (cx[l_], cy[l_], cz[l_])], screws=R_, tip_mm=round(float(np.abs(u.reshape(-1, 3)[xyz[:, 0] > xe-.1, j]).mean()), 3), it=len(res))); print(json.dumps(O[-1], ensure_ascii=False), flush=True)
    return O
if __name__ == '__main__':
    F_ = HERE/'out/c45_fe.json'; g_ = 'glued' in sys.argv; O = [q for h in [a for a in sys.argv[1:] if a != 'glued'] or ('1',) for q in go(float(h), g_)]; old = [q for q in json.load(open(F_, encoding='utf8'))['rows'] if ('접착' in q['case']) != g_] if F_.exists() else []; json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), rows=old+O), open(F_, 'w', encoding='utf8'), ensure_ascii=False, indent=1)
