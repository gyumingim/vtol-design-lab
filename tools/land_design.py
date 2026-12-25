"""착지 판정 하중: LANDING_LOADS.md 의 정의대로 휘는 기체를 시간에 따라 풀어 구간마다 가장 나쁜 순간을 뽑음. fea_global.drop_sus 와 같은 식을 여러 경우 한꺼번에 ('확인' = drop_sus 와 견줌).
python tools/land_design.py 확인 | python tools/land_design.py  -> $FEA_WORK/land_design.pkl (구간마다 u, 가속도, 발 힘), $FEA_WORK/snap_s56.pkl (snap_land 형식), results_2m/land_design.json. 이름 = 발 마찰 힘이 향하는 쪽. 계산값, 실물 시험 전."""
import sys, json, math, pickle, datetime, numpy as np, scipy.linalg as sl, fea_core as C, fea_global as F, legs2 as L
G0 = C.G0; F.ZG = L.ZG; f, _ = F.model(); M0 = F.masses(f); MP = M0+[(('f', 235), (202.5, 0, -22.), C.PAY)]; NM_ = int(__import__('os').environ.get('LD_NM', 600)); KL = 40.
DIR = {'곧게': (0, 0), '발 마찰 앞쪽': (1, 0), '발 마찰 뒤쪽': (-1, 0), '발 마찰 오른쪽': (0, -1), '발 마찰 왼쪽': (0, 1)}      # 값 = 미끄러지는 쪽 (마찰의 반대). 앞 = -x, 오른쪽 = +y
SEC = (-29., 80., 151., 311.6, 361., 380.); assert L.SUS['st'] == 56. and abs(L.ZG+156.75) < 1e-9
def modal(M):
    N = len(f.X); Mm = np.zeros((6*N, 6*N)); hs, ht = [], []
    for k, r, m in M: i = f.key[k]; d = np.array(r)-f.X[i]; H = np.zeros((3, 6)); H[:, :3] = np.eye(3); H[:, 3:] = -np.array([[0, -d[2], d[1]], [d[2], 0, -d[0]], [-d[1], d[0], 0]]); Mm[6*i:6*i+6, 6*i:6*i+6] += m*H.T@H
    Mm *= 1e-3; Mm += np.diag(np.tile([1e-7]*3+[1e-3]*3, N)); K = f.K.copy()
    for i, k in enumerate(F.XF):
        for s in (1, -1):
            j = f.key[('f', k)]; d = np.array([F.LEG[i][0], s*F.LEG[i][1], L.ZG])-f.X[j]
            for ax, L_ in ((2, hs), (0, ht), (1, ht)): h = np.zeros(6*N); h[6*j+ax] = 1; h[6*j+3:6*j+6] = np.cross(d, np.eye(3)[ax]); L_.append(h)
    j = f.key[('f', 182.6)]; K[range(6*j, 6*j+6), range(6*j, 6*j+6)] += [1e-3]*3+[1e4]*3
    w2, V = sl.eigh(K, Mm, subset_by_index=[0, NM_-1]); E = [V.T@Mm@np.tile(np.r_[np.eye(3)[a], 0, 0, 0], N) for a in range(3)]
    return dict(w=np.sqrt(np.maximum(w2, 1e-6)), w2=w2, V=V, E=E, P=np.array([V.T@h for h in hs]), T=np.array([V.T@h for h in ht]).reshape(4, 2, -1), m=sum(q[2] for q in M))
def groups():      # 구간 -> [(요소, 끝, 무게)...] : 읽는 점마다 요소 끝 힘의 섞음
    G = {}
    for j, (a, b, q, m, nm) in enumerate(f.el):
        xa, xb = f.X[a][0], f.X[b][0]; xm = (xa+xb)/2
        for e, n in enumerate((a, b)):
            x, y, _ = f.X[n]; k = None
            if nm == '몸통 껍질': k = '앞코' if xm < 80 else '스파 앞' if xm < 182.6 else '스파~클램프' if xm < 266 else '뒤다리' if xm < 311.6 else '뒤 뚜껑' if xm < 379 else '뒤 뚜껑 뒤'
            elif nm.startswith('꼬리관'): k = '꼬리관'
            elif nm == '붐관 Ø25/23 바깥쪽' and min(abs(x-1.25), abs(x-416.75)) < .01: k = '접이 관절 '+('앞' if x < 207 else '뒤')
            elif nm == '붐관 Ø25/23 안쪽' and min(abs(x-131), abs(x-315)) < .1: k = '허브 옆 '+('앞' if x < 207 else '뒤')
            elif nm.startswith('안쪽 스파') and abs(y) >= 40: k = '가운데 스파'
            if k: G.setdefault(k, []).append(([(j, e, 1.)], [round(float(v), 1) for v in f.X[n]]))
        if nm == '몸통 껍질':
            for s in SEC:
                if xa <= s < xb: t = (s-xa)/(xb-xa); G[f'@{s}'] = [([(j, 0, 1-t), (j, 1, t)], [s, 0, 43])]
    return G
GR = groups(); assert all(f'@{s}' in GR for s in SEC)
def recov(V):      # 모드 -> 끝 힘 (N Vy Vz T My Mz)
    R = {}
    for k, J in GR.items():
        o = []
        for mix, _x in J:
            s = 0
            for j, e, w_ in mix: a, b = f.el[j][:2]; k_, T, _ = f.Ke[j]; q = k_@T@np.vstack([V[6*a:6*a+6], V[6*b:6*b+6]]); s = s+w_*(q[6:] if e else -q[:6])
            o.append(s)
        R[k] = np.array(o)
    return R
def run(Mo, cs, zeta=.03, dt=1e-5, T=.16, kl=KL, every=20):
    """cs = [dict(dir, mu, spr, v, slide, roll, pitch, kb)]. 돌려줌: [때, q(때, 경우, 모드), 가속도, 누름, 몸이 받는 끌림, 살아 있는 때], 가장 큰 눌림"""
    n = len(cs); w, P, Tt = Mo['w'], Mo['P'], Mo['T']; X = np.linspace(0, L.SUS['st'], 51); Fu, Fd = [], []; k0 = L.SPR['k']; mu = np.array([c['mu'] if any(c['dir']) else 0. for c in cs])
    for c, m_ in zip(cs, mu): L.SPR['k'] = k0*c.get('spr', 1.); _, a, b, _ = L.suscurve(m_, .2, 8.); Fu.append(a); Fd.append(b)
    L.SPR['k'] = k0; Fu, Fd = np.array(Fu), np.array(Fd); v = np.array([c['v'] for c in cs]); D = np.array([c['dir'] for c in cs], float)*np.array([c.get('slide', 3.) for c in cs])[:, None]; kb = np.array([c.get('kb', 400.) for c in cs])[:, None]
    gap = np.array([[s*F.LEG[i][1]*math.tan(math.radians(c.get('roll', 0)))-F.LEG[i][0]*math.tan(math.radians(c.get('pitch', 0))) for i in (0, 1) for s in (1, -1)] for c in cs]); gap -= gap.min(1)[:, None]; tilt = gap.max(1) > 0
    qd = -np.outer(v, Mo['E'][2])*1e3+(D[:, :1]*Mo['E'][0]+D[:, 1:]*Mo['E'][1])*1e3; q = np.zeros((n, NM_)); Fg = -Mo['E'][2]*G0*1e3; z = np.broadcast_to(np.asarray(zeta, float).reshape(-1, 1), (n, 1)); wd = w*np.sqrt(1-z**2); ex = np.exp(-z*w*dt); cs_, sn = np.cos(wd*dt), np.sin(wd*dt); wi = 1/np.maximum(w, 1e-3)**2; TT = Tt.reshape(8, -1); dl = np.zeros((n, 4, 2)); H = [[], [], [], [], [], []]; live = np.ones(n, bool); h = X[1]; r_ = np.arange(n)[:, None]; mx = np.zeros(n)
    for i in range(int(T/dt)):
        x = -(q@P.T)-gap; xd = -(qd@P.T); xx = np.clip(x, 0, X[-1]); j = np.minimum((xx/h).astype(int), 49); t = xx/h-j; a = Fu[r_, j]*(1-t)+Fu[r_, j+1]*t; b = Fd[r_, j]*(1-t)+Fd[r_, j+1]*t
        fc = np.where(x > 0, (b+(a-b)*.5*(1+np.tanh(xd/30.)))*np.clip(x/.3, 0, 1)+np.maximum(x-X[-1], 0)*kb, 0); mx = np.where(live, np.maximum(mx, x.max(1)), mx)
        lim = mu[:, None]*fc; dl = dl+dt*(qd@TT.T).reshape(n, 4, 2); dl = dl/(1+dt*kl/np.maximum(lim/30., 1e-9))[..., None]; rr = np.hypot(dl[..., 0], dl[..., 1])*kl; dl = dl*np.minimum(1, lim/np.maximum(rr, 1e-9))[..., None]; fr = kl*dl
        R = Fg+fc@P-fr.reshape(n, 8)@TT; qs = R*wi; A = q-qs; B = (qd+z*w*A)/wd; q = qs+ex*(A*cs_+B*sn); qd = ex*((B*wd-z*w*A)*cs_-(A*wd+z*w*B)*sn)
        if i % every == 0: [o.append(u_) for o, u_ in zip(H, (i*dt, q.copy(), R-Mo['w2']*q-2*z*w*qd, fc.copy(), -fr, live.copy()))]
        live = live & ~((i*dt > .02) & (fc.max(1) <= 0) & (~tilt | (i*dt > .08)))
        if not live.any(): break
    return [np.array(o) for o in H], mx
def main():
    MO = {0: modal(M0), 1: modal(MP)}; RC = {k: recov(m['V']) for k, m in MO.items()}; print('모드', len(MO[0]['w']), '가장 높은 Hz', round(MO[1]['w'][-1]/2/math.pi))
    if '확인' in sys.argv:
        for dn in ('발 마찰 앞쪽', '발 마찰 왼쪽'):
            d_ = DIR[dn]; H, mx = run(MO[1], [dict(dir=d_, mu=.4, v=2.)]*2); g = H[3][:, 0].sum(1).max()/MO[1]['m']/G0; h = []; r = F.drop_sus(f, MP, 2., L.suscurve(.4, .2, 8.), T=.16, slide=(3.*d_[0], 3.*d_[1]), mu=.4, hist=h, KL=KL); V = h[0]; m = min(len(h)-1, len(H[0])); ua = np.array([V@h[1+i][1] for i in range(0, m, 10)]); ub = H[1][:m:10, 0]@V.T; print(dn, '땅 g', round(g, 2), r['땅반력_최대_g'], '눌림', mx[0].round(1), r['눌림mm'], '변위 차 최대 비', np.abs(ua-ub).max()/np.abs(ua).max())
        return
    if 'V판' in sys.argv:      # V 블록용: 판이 뿌리 (가운데에서 23 mm) 에 주는 힘·모멘트가 가장 큰 순간 (판정 30 경우, 감쇠 3 %). 왼쪽 판 기준 (오른쪽은 거울)
        VT = F.P['VT']; gm = math.radians(VT['G']); O_ = {}
        for p in (0, 1):
            cs = [(dn, q) for dn in DIR for q in (.9, 1., 1.1)]; H, _ = run(MO[p], [dict(dir=DIR[dn], mu=.4, v=2., spr=q) for dn, q in cs]); t, q, za, *_x, live = H
            for s in (1, -1):
                xr = F.P['rodx'][0 if s > 0 else 1]; cm = np.array([xr, 0, VT['ZT']])+23*np.array([0, s*math.cos(gm), math.sin(gm)]); FF = np.zeros(za.shape[:2]+(3,)); MM = FF.copy()
                for k, r, m in (M0, MP)[p]:
                    if k[0] != 'v' or k[1] != s: continue
                    i = f.key[k]; Vn = MO[p]['V'][6*i:6*i+6]; a = np.einsum('dm,tcm->tcd', Vn, za)/1e3; r = np.array(r); fo = -m*(a[..., :3]+np.cross(a[..., 3:], r-f.X[i])+[0, 0, G0]); FF += fo; MM += np.cross(r-cm, fo)
                if s > 0: FF, MM = FF*[1, -1, 1], MM*[-1, 1, -1]
                nv = np.array([0, math.sin(gm), math.cos(gm)]); mn = MM@nv*live      # 앞뒤 휨 (+ = 판이 뒤로 밀림): 부호마다 가장 큰 순간도 따로
                for lab, y in (('뒤로', mn), ('앞으로', -mn)):
                    i, c = np.unravel_index(y.argmax(), y.shape); n = f'순간 7.2 판 {lab} 최대'
                    if y[i, c] > O_.get(n, (0,))[0]: O_[n] = (float(y[i, c]), FF[i, c], MM[i, c], f"{cs[c]}, 짐 {p}, {t[i]*1e3:.1f} ms")
                z = np.linalg.norm(MM, axis=2)*live
                for c, (dn, sp) in enumerate(cs):
                    i = z[:, c].argmax(); d2 = {'발 마찰 오른쪽': '발 마찰 왼쪽', '발 마찰 왼쪽': '발 마찰 오른쪽'}.get(dn, dn) if s > 0 else dn; n = f'순간 7.2 {d2}'
                    if z[i, c] > O_.get(n, (0,))[0]: O_[n] = (float(z[i, c]), FF[i, c], MM[i, c], f"짐 {'있음' if p else '없음'}, 스프링 {round(sp*100)} %, {t[i]*1e3:.1f} ms")
        for n, v in O_.items(): print(n, 'M N·m', round(v[0]/1e3, 2), 'F', v[1].round(1), 'M', (v[2]/1e3).round(2), v[3])
        pickle.dump(O_, open(C.WORK/'land_v.pkl', 'wb')); return
    legs, ALL = {}, {}
    def scan(p, cs, nm, zs):
        H, mx = run(MO[p], cs, zs); t, q, za, fc, fr, live = H; V = MO[p]['V']
        for k, Rk in RC[p].items():
            E = np.einsum('nem,tcm->tcne', Rk, q, optimize=True); mm = np.hypot(E[..., 4], E[..., 5])*live[..., None]; tw = np.abs(E[..., 3])*live[..., None]; sg = np.sign(E[..., 4])
            for A, key in ((mm, k), (mm*(sg > 0), k+' My+'), (mm*(sg < 0), k+' My-'), (tw, k+' 비틀림')):
                if key.endswith('비틀림') and k not in ('스파 앞', '@151.0'): continue
                for c in range(len(cs)): i, n = np.unravel_index(A[:, c].argmax(), A[:, c].shape); ALL.setdefault(key, {})[nm[c]] = dict(M=float(A[i, c, n])/1e3, t=float(t[i]), x=GR[k][n][1], 성분=E[i, c, n].copy(), u=V@q[i, c], acc=(V@za[i, c]).reshape(-1, 6)/1e3, F=fc[i, c].copy(), fr=fr[i, c].copy(), 짐=bool(p))
        ln = np.hypot(fr[..., 0], fr[..., 1]); dep = -np.einsum('tcm,pm->tcp', q, MO[p]['P']); lm = (ln*(L.BAR['z']-L.ZG-np.clip(dep, 0, None))).max((0, 2))/1e3
        for c in range(len(cs)): legs[nm[c]] = dict(땅g=round(float(fc[:, c].sum(1).max()/MO[p]['m']/G0), 2), 눌림=round(float(mx[c]), 1), 바닥=bool(mx[c] > L.SUS['st']+.05), 발N=round(float(fc[:, c].max())), 끌림N=round(float(ln[:, c].max())), 가로대Nm=round(float(lm[c]), 2), 네발N=round(float(fc[:, c].sum(1).max())))
    for p in (0, 1):
        sel = [(dn, s, z) for z in (.03, .01, .05) for dn in DIR for s in (.9, 1., 1.1)]; scan(p, [dict(dir=DIR[dn], mu=.4, v=2., spr=s) for dn, s, z in sel], [f"7.2 {dn}, 짐 {'있음' if p else '없음'}, 스프링 {round(s*100)} %, 감쇠 {round(z*100)} %" for dn, s, z in sel], [z for *_, z in sel]); print('판정 풀이 끝', p, flush=True)
    ref = [(f'참고 7.2 3도+3도 앞뒤{pt:+.0f} 바닥 {kb:.0f}', dict(dir=(0, 0), mu=0., v=2., roll=3., pitch=pt, kb=kb)) for pt in (3., -3.) for kb in (150., 400., 1000.)]+[(f'참고 5 km/h 마찰 0.7 {dn}', dict(dir=d, mu=.7, v=1.39)) for dn, d in DIR.items() if any(d)]+[(f'참고 5 km/h 5도+5도 앞뒤{pt:+.0f} 바닥 {kb:.0f}', dict(dir=(0, 0), mu=0., v=1.39, roll=5., pitch=pt, kb=kb)) for pt in (5., -5.) for kb in (150., 400., 1000.)]
    scan(1, [c for _, c in ref], [n for n, _ in ref], .03)
    O, J = {}, {}; ST = {}; cs_ = F.cases(f, M0)[0]
    for n, c in cs_.items():
        for k, Jk in GR.items(): ST.setdefault(k, {})[n] = round(max(float(np.hypot(*sum(w_*np.asarray(c.E[j][e]) for j, e, w_ in mix)[4:6])) for mix, _x in Jk)/1e3, 2)
    for k, v in ALL.items():
        if k[-4:] in (' My+', ' My-'): continue
        z = {q: {n: r for n, r in v.items() if n.startswith('7.2') and n.endswith(f'감쇠 {q} %')} for q in (3, 1, 5)}; n = max(z[3], key=lambda a: z[3][a]['M']); O[k] = dict(z[3][n], 경우=n); J[k] = dict(Nm=round(z[3][n]['M'], 2), 경우=n, 때ms=round(z[3][n]['t']*1e3, 1), 자리=z[3][n]['x'], 성분=[round(float(a), 1) for a in z[3][n]['성분']], 감쇠1=round(max(r['M'] for r in z[1].values()), 2), 감쇠5=round(max(r['M'] for r in z[5].values()), 2), 방향별={dn: round(max(r['M'] for a, r in z[3].items() if f'7.2 {dn},' in a), 2) for dn in DIR}, 참고={a: round(r['M'], 2) for a, r in v.items() if a.startswith('참고')})
        if '비틀림' not in k:
            w = {a: r for a, r in ALL[k+(' My-' if O[k]['성분'][4] > 0 else ' My+')].items() if a.startswith('7.2') and a.endswith('감쇠 3 %')}; a = max(w, key=lambda a: w[a]['M'])
            if w[a]['M'] > .6*O[k]['M']: O[k+' 반대 휨'] = dict(w[a], 경우=a); J[k]['반대 휨'] = dict(Nm=round(w[a]['M'], 2), 경우=a, 자리=w[a]['x'], 때ms=round(w[a]['t']*1e3, 1))
            J[k]['정적'] = {n: q for n, q in ST[k].items() if '15.6' in n and '짐' in n or '당김' in n or '호버' in n or 'V 꼬리' in n}
    V3 = {n: r for n, r in legs.items() if n.startswith('7.2') and '감쇠 3' in n}; JL = {q: dict(값=max(r[q] for r in V3.values()), 경우=max(V3, key=lambda a: V3[a][q])) for q in ('땅g', '눌림', '발N', '끌림N', '가로대Nm', '네발N')}; JL['바닥침'] = [n for n, r in V3.items() if r['바닥']]
    pickle.dump(dict(O=O, M=M0, Mp=MP, 다리=legs, ZG=L.ZG, 행정=L.SUS['st']), open(C.WORK/'land_design.pkl', 'wb'))
    SL = {'곧게': '곧게', '발 마찰 앞쪽': '뒤로 미끄러짐', '발 마찰 뒤쪽': '앞으로 미끄러짐', '발 마찰 오른쪽': '옆으로 미끄러짐'}; S, HB = {}, {(s, x): next(i for i, (a, b, *_, nm) in enumerate(f.el) if nm == '붐관 Ø25/23 안쪽' and abs(f.X[a][0]-x) < .1 and f.X[a][1]*s > 0) for s in (1, -1) for x in (131, 315)}
    for dn, w_ in SL.items():      # snap_land 형식 (fr = 미끄러지는 쪽 +, 몸이 받는 힘의 반대)
        pk = lambda k: max((dict(r, 경우=a) for a, r in ALL[k].items() if f'7.2 {dn},' in a and a.endswith('감쇠 3 %')), key=lambda r: r['M']); nm = f'순간 7.2 km/h {w_}'+('' if dn == '곧게' else f' ({dn})'); mk = lambda r: dict(t=r['t'], u=r['u'], acc=r['acc'], F=r['F'], fr=-r['fr'], M=r['성분'][4:6]/1e3, 경우=r['경우'], 짐=r['짐']); c = {x: mk(pk(f'@{x}')) for x in SEC}; c['비틀림'] = mk(pk('@151.0 비틀림')); hb = max((pk('허브 옆 앞'), pk('허브 옆 뒤')), key=lambda r: r['M']); s = 1 if hb['x'][1] > 0 else -1; h = {}; sg = np.array([1, s, 1.])
        for x in (131, 315): i = HB[s, x]; a, b = f.el[i][:2]; k, T, _ = f.Ke[i]; g = T.T@k@T@np.r_[hb['u'][6*a:6*a+6], hb['u'][6*b:6*b+6]]; h[x] = (-g[:3]*sg, -g[3:6]*np.array([s, 1, s]))
        S[nm] = dict(몸통=c, 허브=h, 허브M=hb['M'])
        for r in c.values():      # 평형 나머지 (모드 자르기 몫): 발 힘 + 질량 x -(가속도 + 중력)
            Mx = MP if r['짐'] else M0; o_ = np.array([202.5, 0, 0]); Fr, Mr = np.zeros(3), np.zeros(3)
            for k, q, m in Mx: i = f.key[k]; q = np.array(q); fo = -m*(r['acc'][i, :3]+np.cross(r['acc'][i, 3:], q-f.X[i])+[0, 0, G0]); Fr += fo; Mr += np.cross(q-o_, fo)
            for j, (i, s_) in enumerate(((0, 1), (0, -1), (1, 1), (1, -1))): fo = np.array([-r['fr'][j, 0], -r['fr'][j, 1], r['F'][j]]); Fr += fo; Mr += np.cross(np.array([F.LEG[i][0], s_*F.LEG[i][1], L.ZG])-o_, fo)
            r['나머지'] = (Fr, Mr)
        J.setdefault('snap 나머지', {})[nm] = {str(x): dict(N=round(float(np.linalg.norm(r['나머지'][0])), 1), Nm=round(float(np.linalg.norm(r['나머지'][1]))/1e3, 2)) for x, r in c.items()}
    pickle.dump(dict(O=S, M=MP, M0=M0, ZG=L.ZG, 주의='몸통[x][짐] 이 False 면 질량표 M0'), open(C.WORK/'snap_s56.pkl', 'wb'))
    (C.ROOT/'results_2m/land_design.json').write_text(json.dumps(C.clean(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 정의='LANDING_LOADS.md', 구간=J, 다리=JL, 다리_경우별=legs)), ensure_ascii=False, indent=1), encoding='utf8')
    print('나머지', J.pop('snap 나머지'))
    for k, v in J.items(): print(k, v['Nm'], v['경우'], v['자리'], '| 1 %', v['감쇠1'], '5 %', v['감쇠5'], '|', v['방향별'], '| 반대', v.get('반대 휨', {}).get('Nm'), '| 정적 15.6', max([q for n, q in v.get('정적', {}).items() if '15.6' in n] or [0]))
    print(JL); [print(n, r) for n, r in legs.items() if n.startswith('참고')]
if __name__ == '__main__': main()
