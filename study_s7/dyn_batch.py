"""S7 추가 4: 표본 착지를 보 모델에 직접, 여러 착지를 한꺼번에 (모드 240개, 1e-5 초). python study_s7/dyn_batch.py <묶음 n|r|v|w> 네 번, 그다음 합치기 -> study_s7/dyn_all.npz 의 그 묶음 (예전 60 모드 값은 dyn_all_60모드.npz)
식은 fea_global.drop_sus 와 같음 (python study_s7/dyn_batch.py 확인 = 몇 개를 drop_sus 와 견줌)."""
import sys, pathlib, math, time; R = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(R.parent/'tools')); sys.path.insert(0, str(R))
import numpy as np, scipy.linalg as sl, dyn_all as DA, fea_global as F, legs2 as L
NM, SX = DA.NM, DA.SX; DT, NMO, REC = 1e-5, 240, 20
class Sys:
    def __init__(s, f, M):
        N = len(f.X); Mm = np.zeros((6*N, 6*N))
        for k, r, m in M: i = f.key[k]; d = np.array(r)-f.X[i]; H = np.zeros((3, 6)); H[:, :3] = np.eye(3); H[:, 3:] = -np.array([[0, -d[2], d[1]], [d[2], 0, -d[0]], [-d[1], d[0], 0]]); Mm[6*i:6*i+6, 6*i:6*i+6] += m*H.T@H
        Mm *= 1e-3; Mm += np.diag(np.tile([1e-7]*3+[1e-3]*3, N)); K = f.K.copy(); s.mt = sum(q[2] for q in M); hs, ht, s.ft = [], [], []
        for i, k in enumerate(F.XF):
            for sg in (1, -1):
                j = f.key[('f', k)]; p = np.array([F.LEG[i][0], sg*F.LEG[i][1], F.ZG]); s.ft.append(p); d = p-f.X[j]
                for ax, L_ in ((2, hs), (0, ht), (1, ht)): h = np.zeros(6*N); e_ = np.eye(3)[ax]; h[6*j+ax] = 1; h[6*j+3:6*j+6] = np.cross(d, e_); L_.append(h)
        j = f.key[('f', 182.6)]; K[range(6*j, 6*j+6), range(6*j, 6*j+6)] += [1e-3, 1e-3, 1e-3, 1e4, 1e4, 1e4]
        w2, V = sl.eigh(K, Mm, subset_by_index=[0, NMO-1]); s.w = np.sqrt(np.maximum(w2, 1e-6)); s.ft = np.array(s.ft); MV = V.T@Mm
        s.e = []
        for ax in range(3): e = np.zeros(6*N); e[ax::6] = 1; s.e.append(MV@e)
        s.P = np.array(hs)@V; s.T = np.array(ht)@V
        # 기록할 값의 선형 표: u -> 단면 힘
        el = f.el; key = {i: q for q, i in f.key.items()}; fe = [(i, f.X[a][0], f.X[b][0]) for i, (a, b, *_, nm) in enumerate(el) if nm == '몸통 껍질']; SE = [next((i, (x-a)/(b-a)) for i, a, b in fe if a <= x < b) for x in SX]
        HU = [i for i, (a, *_, nm) in enumerate(el) if nm == '붐관 Ø25/23 안쪽' and key[a][2] in (131, 315)]; FO = [i for i, (a, *_, nm) in enumerate(el) if nm == '붐관 Ø25/23 바깥쪽' and key[a][2] in (1.25, 416.75)]; PN = [(a, b, q) for a, b, q in f.sp if key[a] == ('f', 266)]
        G = [(n, i, k) for n, n0 in (('스파', '안쪽 스파'), ('바깥 스파', '바깥 스파'), ('꼬리관', '꼬리관'), ('V 관', 'V 판 관')) for i, e in enumerate(el) if n0 in e[4] for k in (0, 1) if n != '스파' or abs(f.X[e[k]][1]) >= 40]; s.G = {}; s.gs = []
        for j, (n, i, k) in enumerate(G): s.G.setdefault(n, []).append(j); s.gs.append((1/el[i][2]['A'], el[i][2]['D']/2/el[i][2]['I']))
        s.gs = np.array(s.gs)
        def rec(u):
            E = f.forces(u); o = [(E[i][0][q]*(1-t)+E[i][1][q]*t)/1e3 for i, t in SE for q in (4, 5, 3)]; o += [E[i][k][q] for _, i, k in G for q in (0, 4, 5)]; o += [E[i][0][q]/1e3 for i in HU+FO for q in (4, 5)]
            for a, b, q in PN: r = f.X[b]-f.X[a]; ua, ub = u[6*a:6*a+6], u[6*b:6*b+6]; o.append(q[2]*(ub[:3]-ua[:3]-np.cross(ua[3:], r))[2])
            return np.array(o)
        s.R = np.array([rec(V[:, k]) for k in range(NMO)]).T; s.n = (3*len(SE), 3*len(G), 2*len(HU), 2*len(FO))
    def peak(s, q):      # q (S, 모드) -> (S, 항목) 순간값
        o = q@s.R.T; a, b, c, d = np.cumsum(s.n); A = o[:, :a].reshape(len(q), -1, 3); B = o[:, a:b].reshape(len(q), -1, 3); r = {}
        for i, x in enumerate(SX): r[f'M{x:.0f}'] = np.hypot(A[:, i, 0], A[:, i, 1]); r[f'T{x:.0f}'] = np.abs(A[:, i, 2])
        i = SX.index(361.); y, z = A[:, i, 0], A[:, i, 1]; r['c3'] = np.maximum(.24*y, -.29*y)+.21*np.abs(z); sg = np.abs(B[..., 0])*s.gs[:, 0]+np.hypot(B[..., 1], B[..., 2])*s.gs[:, 1]
        for n, J in s.G.items(): r[n] = sg[:, J].max(1)
        for n, u, v in (('허브', b, c), ('관절', c, d)): H = o[:, u:v].reshape(len(q), -1, 2); r[n] = np.hypot(H[..., 0], H[..., 1]).max(1)
        r['핀'] = np.abs(o[:, d:]).max(1); return r
    def run(s, v, vf, vr, mu, roll, pitch, T=.3, kbump=400., zeta=.03):
        n = len(v); s_ = s; CV = [L.suscurve(m, .2, 8.) for m in mu]; X = CV[0][0]; assert all(np.array_equal(c[0], X) for c in CV); hx = X[1]-X[0]; assert np.allclose(np.diff(X), hx); FU, FD = np.array([c[1] for c in CV]), np.array([c[2] for c in CV]); I = np.arange(n)[:, None]
        def itp(F_, x): t = np.clip(x/hx, 0, len(X)-1.000001); k = t.astype(int); a = F_[I, k]; return a+(F_[I, k+1]-a)*(t-k)
        gap = s.ft[:, 1]*np.tan(np.radians(roll))[:, None]-s.ft[:, 0]*np.tan(np.radians(pitch))[:, None]; gap -= gap.min(1)[:, None]; w = s.w; wd = w*np.sqrt(1-zeta**2); ex = np.exp(-zeta*w*DT); cs, sn = np.cos(wd*DT), np.sin(wd*DT); q = np.zeros((n, NMO)); qd = np.outer(-v*1e3, s.e[2])+np.outer(-vf*1e3, s.e[0])+np.outer(vr*1e3, s.e[1]); Fg = s.e[2]*(-F.G0*1e3); pk = {k: np.zeros(n) for k in NM}; live = np.ones(n, bool); mu = mu[:, None]
        for i in range(int(T/DT)):
            x, xd = -(q@s.P.T)-gap, -(qd@s.P.T); xp = np.maximum(x, 0); a, d = itp(FU, xp), itp(FD, xp); fc = np.where(x > 0, (d+(a-d)*.5*(1+np.tanh(xd/30.)))*np.minimum(xp/.3, 1)+np.maximum(xp-X[-1], 0)*kbump, 0); vt = (qd@s.T.T).reshape(n, 4, 2); ff = (mu*fc/np.maximum(np.hypot(vt[..., 0], vt[..., 1]), 30.))[..., None]*vt
            Rr = Fg+fc@s.P-ff.reshape(n, 8)@s.T; live &= ~((i*DT > .02) & (fc.max(1) <= 0) & ((gap.max(1) == 0) | (i*DT > .08)))
            pk['g'] = np.where(live, np.maximum(pk['g'], fc.sum(1)/s.mt/F.G0), pk['g']); pk['발'] = np.where(live, np.maximum(pk['발'], fc.max(1)), pk['발'])
            if not live.any(): break
            qs = Rr/np.maximum(w, 1e-3)**2; a = q-qs; b = (qd+zeta*w*a)/wd; q = qs+ex*(a*cs+b*sn); qd = ex*((b*wd-zeta*w*a)*cs-(a*wd+zeta*w*b)*sn)
            if i % REC == 0:
                for k, val in s.peak(q).items(): pk[k] = np.where(live, np.maximum(pk[k], val), pk[k])
        return np.stack([pk[k] for k in NM], 1)
def systems(): f, _ = F.model(); M0 = F.masses(f); return Sys(f, M0), Sys(f, M0+[(('f', 235), (202.5, 0, -22.), .32)])
def go(d, SY, B=128):
    o = np.zeros((len(d), 2+len(NM))); o[:, 0], o[:, 1] = d.src, d.i; t0 = time.time()
    for p in (0, 1):
        J = np.where((d.payload_kg.values > 0) == bool(p))[0]
        for a in range(0, len(J), B): j = J[a:a+B]; r = d.iloc[j]; o[j, 2:] = SY[p].run(*(r[c].values.astype(float) for c in ('v_down', 'v_fwd_body', 'v_right_body', 'mu', 'roll_rel_deg')), -r.pitch_rel_deg.values.astype(float)); print(p, a+len(j), len(J), round(time.time()-t0), '초', flush=True)
    return o
if __name__ == '__main__' and sys.argv[1] == '합치기': np.savez_compressed(R/'dyn_all.npz', 이름=np.array(['src', 'i']+NM), **{k: np.load(DA.WK/f'dynb_{k}.npy') for k in 'nrvw'})
elif __name__ == '__main__':
    print('부호 확인', DA.check()); SY = systems()
    if sys.argv[1] == '확인':
        d = DA.table('n'); d = d[d.i.isin([652, 1730, 220, 3302])]; o = go(d, SY); f, _ = F.model(); M0 = F.masses(f); c = NM.index
        for r, z in zip(d.itertuples(), o):
            M = M0+[(('f', 235), (202.5, 0, -22.), .32)] if r.payload_kg > 0 else M0; q = F.drop_sus(f, M, r.v_down, L.suscurve(r.mu, .2, 8.), T=.3, slide=(-r.v_fwd_body, r.v_right_body), mu=r.mu, roll=r.roll_rel_deg, pitch=-r.pitch_rel_deg); print(r.i, 'g', q['땅반력_최대_g'], round(z[2+c('g')], 2), '발', q['발하나_최대N'], round(z[2+c('발')]), '스파', q['관']['안쪽 스파 Ø20/18'][0], round(z[2+c('스파')], 1), {k: round(z[2+c(k)], 1) for k in ('M21', 'M80', 'T151', 'M312', 'c3', '허브')})
    else:
        k = sys.argv[1]; o = go(DA.table(k), SY); o = o[np.lexsort((o[:, 1], o[:, 0]))].astype(np.float32); np.save(DA.WK/f'dynb_{k}.npy', o); print(k, o.shape, '끝')
