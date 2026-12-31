"""C45 착지 하중 한 번에: 휘는 날개·옆판·C45 + 다리 되밂 (감사 12-31 의 방식: 거꾸로 움직이는 발 질량 넷을 옆굳기 ku 스프링에 달아 다리가 옆판을 되밀게 함. 발이 자유로움 / 땅에 붙음 두 끝)
에서 비틀림, 뒷발 네 볼트 힘, 꼬리 휨을 같은 순간에 뽑고, 단위 힘 풀 응력 (c45_screen.py) 으로 가장 나쁜 순간을 골라 c45_feet.json 에 k1.. 로 더함 -> out/c45_couple.json
가정 (잰 것 아님): 감쇠 3 %, 다리 옆굳기 ku, 발 질량, 입력 범위 30벌. 땅 힘은 단단한 몸의 착지에서 온 것. 1 m/s 로 내려 통이 뭉개지지 않으므로 뭉갬 힘 (fpk) 은 결과를 안 바꿔 하나만 씀. 땅 마찰 .4"""
import sys, json, time, numpy as np, c45_flex as X; from pathlib import Path; H = Path(__file__).resolve().parent; L, Q, glass, axleg, hoop, q = X.L, X.Q, X.glass, X.axleg, X.hoop, X.q; from scipy.linalg import eigh
src = (H/'c45_screen.py').read_text(encoding='utf8'); a = src.index('U = {}'); a = src.index('\n', a)+1; b = src.index('LJ = '); U = {}; HERE = H; exec(src[a:b])      # 단위 힘 표, score, loads
d = X.LD[0]; P0 = X.P0; f0, b0, ax = axleg.geo(q); mir_ = np.array([1, -1, 1.]); mf = q['foot_g']/1e3; ku = q['ku']*1e3; cs = d['cs']; o = axleg.fall(q, X.pt, cs, T=.16, fpk=.8, mub=.15); GM, EV = [], []
for i in (0, 1):
    a_ = ax[2*i]; e1 = np.array([1., 0, 0]); e1 = e1-e1@a_*a_; e1 /= np.linalg.norm(e1); e2 = np.cross(a_, e1)
    for e in (e1, e2):
        F = np.zeros((4, 3)); F[2*i] = e; F[2*i+1] = -e*mir_; my = [np.cross(f0[k]/1e3-P0, F[k])[1] for k in range(4)]; mx = sum(np.cross(f0[k]/1e3-o['c'], F[k])[0] for k in range(4)); G = (my[0]+my[2]-my[1]-my[3])/2; ff = q['foot'][i][1]/1e3; v = (F[2*i]-F[2*i+1])*(ff-X.S_)/(2*X.S_); V = (q['bar_z'][i]/1e3-P0[2])*v[0]-(q['bar_x'][i]/1e3-P0[0])*v[2]; GM.append((-G-V, mx/2)); EV.append(F)
def solve(par, mode, ze=.03):      # -> C45 비틀림 r, 발마다 되미는 힘 [시간, 경우, 4 모드]
    s = L.wingsys(par, '반대칭'); S, B, E, i = s['S'], s['B'], s['E'], s['ith']; K, M = S.K.copy(), S.M.copy(); kc = par['C45']; K[i, i] += kc; core = (np.abs(L.PT[:, 2]) <= .0321) & (L.PT[:, 1] < .34); M[i, i] += par['짐몫']*(L.PT[core, 0]/2*((L.PT[core, 1]-L.X0)**2+.02**2)).sum()+1e-4
    T = np.eye(S.n); T[3, :] = 0; T[3, 1] = .0315; T = T[:, [k for k in range(S.n) if k not in (B.ex+4, 0, 3)]]; k_, m_ = T.T@K@T, T.T@M@T; n = len(k_); K2, M2 = np.zeros((2, n+4, n+4)); K2[:n, :n] = k_; M2[:n, :n] = m_; gb = np.r_[T.T@E[i], np.zeros(4)]; ga = np.r_[T.T@E[1], np.zeros(4)]; gs = []
    for j, (a, b) in enumerate(GM): g = a*gb+b*ga; g[n+j] = -1; K2 += ku*np.outer(g, g); M2[n+j, n+j] = mf; gs.append(g)
    m = n+4 if mode == 'free' else n; w2, u = eigh((K2+K2.T)[:m, :m]/2, M2[:m, :m]+1e-9*np.eye(m)); w = np.sqrt(np.clip(w2, 0, None)); out = np.r_[[kc*gb[:m]], [-ku*g[:m] for g in gs]]@u; A, B_ = u.T@ga[:m], u.T@gb[:m]; R = np.zeros((5, *d['tau'].shape)); dt = d['dt']
    for k in range(m):
        if w[k] < 3: continue
        a = A[k]*d['roll']+B_[k]*d['tau']; wd = w[k]*np.sqrt(1-ze*ze); lam = -ze*w[k]+1j*wd; e = np.exp(lam*dt); z = np.zeros(a.shape[1], complex); y = np.zeros_like(a); c0 = (e-1)/lam; c1 = (e-1-lam*dt)/(lam*lam*dt)
        for t in range(1, len(a)): z = e*z+c0*a[t-1]+c1*(a[t]-a[t-1]); y[t] = z.imag/wd
        R += out[:, k][:, None, None]*y
    return R
xb, yb = np.array([.246, .328]), .0315; TL = X.L.X.cutset(X.p, L.PT, L.TG, 1)[1]['꼬리관 뿌리']; o0 = axleg.fall(q, L.PT, cs, T=.16, fpk=.8, mub=.15); Mt = glass.cut(o0, TL['sel'], (), TL['at'])[0][:, :, 1]; Mts = glass.sdof(Mt, TL['fr'], o['dt'])
def bolts(dF=0):
    W = 0
    for k, sg in ((2, 1), (3, -1)):
        fk = o['F'][:, :, k].copy()
        if not np.isscalar(dF): fk = fk+np.einsum('jab,jc->abc', dF, np.array(EV)[:, k])
        r = np.array(q['foot'][1])*[1, sg, 1]/1e3+o['d'][:, :, k]-[xb.mean(), 0, .0626]; W = W+np.concatenate([fk, np.cross(r, fk)], 2)
    return {(x, s): W[..., 2]/4+W[..., 3]*s/(4*yb)-W[..., 4]*(x-xb.mean())/(4*((xb[1]-xb[0])/2)**2) for x in xb for s in (1, -1)}
P = bolts(); PK = float(sys.argv[1]) if len(sys.argv) > 1 else 378.; ZE = float(sys.argv[2]) if len(sys.argv) > 2 else .03; PF = 'k' if len(sys.argv) < 2 else 'f' if ZE == .03 else 'g'; kp = PK/max(P[.328, s].max() for s in (1, -1)); kl = 216/max(-P[.328, s].min() for s in (1, -1)); O = {'배수': [round(kp, 2), round(kl, 2)], '부호 (단단한 값과 비틀림의 상관)': None}; Rows = []; TM = {}
sm = list(L.F.lhs(Q.R, 30))
for i, par in enumerate(sm):
    for mode in ('free', 'held'):
        R = solve(par, mode, ZE); r = R[0]; TM.setdefault(mode, []).append(round(float(np.abs(r).max()), 1)); O['부호 (단단한 값과 비틀림의 상관)'] = round(float(np.corrcoef(r.ravel(), d['rigid'].ravel())[0, 1]), 2)
        P = bolts(R[1:]); D = {k: np.where(v > 0, -v*kp, -v*kl) for k, v in P.items()}; pu = np.minimum(D[.328, 1], D[.328, -1]); sel = (np.abs(r) > .6*np.abs(r).max()) | (pu < .8*pu.min()); it, jc = np.nonzero(sel)
        for tl, m_ in (('굳은', Mt), ('떨림', Mts)):
            for mir in (1, -1):
                g = lambda x, s: D[x, s*mir][it, jc]; Lo = loads(-r[it, jc]*mir, m_[it, jc], g(.328, 1), g(.328, -1), g(.246, 1), g(.246, -1)); s = np.concatenate([score({k: v[c] for k, v in Lo.items()}) for c in np.array_split(np.arange(len(it)), max(1, len(it)//4000))])
                for nm, msk in (('볼', CH), ('관', ~CH)):
                    e = s[:, msk].max(1); t = int(e.argmax()); c = cs[jc[t]]; Rows.append(dict(풀=nm, MPa=round(float(e[t]), 2), T=round(float(Lo['T'][t]), 1), M=round(float(m_[it[t], jc[t]]), 1), F=[round(float(g(x, s_)[t]), 1) for x, s_ in ((.328, 1), (.328, -1), (.246, 1), (.246, -1))], t_ms=round(it[t]*o['dt']*1e3), mir=mir, 발=mode, 표본=i, tail=tl, case={k: c[k] for k in ('pitch', 'roll', 'mu', 'vx', 'vy', 'ks')}))
                t = int(np.abs(Lo['T']).argmax()); c = cs[jc[t]]; Rows.append(dict(풀='비틀림', MPa=round(float(s[t][CH].max()), 2), T=round(float(Lo['T'][t]), 1), M=round(float(m_[it[t], jc[t]]), 1), F=[round(float(g(x, s_)[t]), 1) for x, s_ in ((.328, 1), (.328, -1), (.246, 1), (.246, -1))], t_ms=round(it[t]*o['dt']*1e3), mir=mir, 발=mode, 표본=i, tail=tl, case={k: c[k] for k in ('pitch', 'roll', 'mu', 'vx', 'vy', 'ks')}))
    print(i, TM['free'][-1], TM['held'][-1], max(v['MPa'] for v in Rows), flush=True)
O['비틀림 최대 N·m'] = {k: max(v) for k, v in TM.items()}; O['비틀림 표본별'] = TM; feet = json.loads((H/'c45_feet.json').read_text()); n = 0
for nm, cnt in (('볼', 2), ('관', 1), ('비틀림', 1)):
    v = sorted([r for r in Rows if r['풀'] == nm], key=lambda r: -(r['MPa'] if nm != '비틀림' else abs(r['T']))); pick = []; ID = lambda r: (r['표본'], r['발'], r['mir'], r['t_ms'])
    for r in v:
        if len(pick) < cnt and all(ID(r) != ID(p) and (r['mir'], r['case']) != (p['mir'], p['case']) for p in pick): pick.append(r)
    for r in pick: n += 1; feet[f'{PF}{n}'] = [*r['F'], 0, r['M']]+([313, 332] if PF != 'k' else []); r['name'] = f"twist{r['T']:g}+{PF}{n}"; print(r, flush=True)
    O[nm] = pick
O['가정'] = dict(감쇠=ZE, ku_N_mm=q['ku'], foot_g=q['foot_g'], 마찰=.4, 내려옴=1., fpk='1 m/s 에서는 통이 안 뭉개져 .8 과 1.2 가 같음: 하나만'); O['만든 시각'] = time.strftime('%F %T'); (H/f"out/c45_couple{'' if PF == 'k' else '_'+PF}.json").write_text(json.dumps(O, ensure_ascii=False, indent=1, default=float), encoding='utf8'); (H/'c45_feet.json').write_text(json.dumps(feet, indent=0)); print('done')
