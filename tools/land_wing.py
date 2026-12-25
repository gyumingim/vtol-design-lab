"""12-26 날개 살용 착지 순간 (LANDING_LOADS.md 의 판정 30 경우, 감쇠 3 %). 스파는 구멍에서 미끄러지므로 스파 둘레 비틀림은 모두 날개 껍질이 받는다. 허브 (y 붐 자리) 가 날개에 주는 스파 둘레 비틀림 My 가 + / - 로 가장 큰 순간과 스파 휨이 가장 큰 순간을 뽑음.
python tools/land_wing.py -> $FEA_WORK/land_w.pkl {이름: dict(H, Ty, u, Fa, Ma, key)} (왼쪽은 오른쪽 꼴로 뒤집음). fea_pocket 이 읽는 모양. 계산값, 실물 시험 전."""
import land_design as LD, fea_core as C, numpy as np, pickle, fea_local as L
f, G0 = LD.f, C.G0; X, Z, Y, BZ = L.p['sparX'], L.p['sparZ'], L.p['boomY'], L.p['boomZ']; B = L.P['hub']; mF, mM = np.array([1, -1, 1.]), np.array([-1, 1, -1.]); O = {}
def force(V, za, Ms, pred, o):      # 질량들이 구조에 주는 힘 -(a+g)m 의 합 (때, 경우)
    F = np.zeros(za.shape[:2]+(3,)); M = F.copy()
    for k, r, m in Ms:
        if not pred(k, r): continue
        i = f.key[k]; r = np.array(r, float); a = np.einsum('dm,tcm->tcd', V[6*i:6*i+6], za)/1e3; fo = -m*(a[..., :3]+np.cross(a[..., 3:], r-f.X[i])+[0, 0, G0]); F += fo; M += np.cross(r-o, fo)
    return F, M
for p, Ms in enumerate((LD.M0, LD.MP)):
    MO = LD.modal(Ms); cs = [(dn, q) for dn in LD.DIR for q in (.9, 1., 1.1)]; H, _ = LD.run(MO, [dict(dir=LD.DIR[dn], mu=.4, v=2., spr=q) for dn, q in cs]); t, q, za, *_x, live = H; V = MO['V']
    for s in (1, -1):
        hub = lambda k, r: k[0] in ('b', 'hub') and k[1] == s; F_, M_ = force(V, za, Ms, hub, np.array([X, s*Y, Z])); u40 = f.key[min((k for k in f.key if k[0] == 'w' and k[1]*s > 0), key=lambda k: abs(abs(k[1])-Y))]; by = np.abs(M_[..., 0]); rt = np.linalg.norm(force(V, za, Ms, lambda k, r: k[0] in ('b', 'hub', 'w') and r[1]*s > 40, np.array([X, s*40., Z]))[1][..., [0, 2]], axis=-1)      # 스파 휨 = 날개 뿌리 (y 40) 바깥 모두
        wy = sorted((k for k in f.key if k[0] == 'w' and k[1]*s > 0), key=lambda k: abs(k[1])); ys = np.array([abs(k[1]) for k in wy]); rot = np.stack([np.einsum('dm,tcm->tcd', V[6*f.key[k]+3:6*f.key[k]+6], q) for k in wy], 2); mx = {}
        for y0 in (160., 225., 300.):      # 당김 + 전단: 껍질은 스파와 같이 휨 (E x 휨 정도 x 거리), 비틀림은 브레트. fea_surf.lay2 와 같은 합
            j = int(np.searchsorted(ys, y0)); kp = (rot[:, :, j]-rot[:, :, j-1])/(ys[j]-ys[j-1])*s; sg = C.E_PLA*(np.abs(kp[..., 0])*15+np.abs(kp[..., 2])*np.where(True, 110., 0)); Ty_ = force(V, za, Ms, lambda k, r: k[0] in ('b', 'hub', 'w') and r[1]*s > y0, np.array([X, s*y0, Z]))[1][..., 1]; mx[y0] = np.hypot(sg, np.abs(Ty_)/2/3881/.45*C.S_LAY/11.4)
        for lab, A in (('비틀림 +', M_[..., 1]), ('비틀림 -', -M_[..., 1]), ('허브 옆휨', by), ('뿌리 휨', rt), *((f'당김+전단 y{y0:.0f}', a) for y0, a in mx.items())):
            for c, (dn, sp) in enumerate(cs):
                y = A[:, c]*live[:, c]; i = int(y.argmax()); n = f'순간 7.2 {dn} {lab} {"오른쪽" if s > 0 else "왼쪽"}'
                if y[i] <= O.get(n, dict(v=0))['v']: continue
                z1, W = za[i:i+1, c:c+1], lambda pr, o: tuple(a[0, 0]*(1 if s > 0 else m) for a, m in zip(force(V, z1, Ms, pr, np.array(o)*[1, s, 1]), (mF, mM)))
                Hh = [W(lambda k, r: k[0] == 'b' and k[1] == s and (r[0]-xm)*sg > 0, (cx, Y, BZ)) for cx, xm, sg in (((B['x0']+B['xa'])/2, B['x0'], -1), ((B['xb']+B['x1'])/2, B['x1'], 1))]; Fa, Ma = W(hub, (X, Y, Z))
                O[n] = dict(v=float(y[i]), H=Hh, Fa=Fa, Ma=Ma, out={yb: W(lambda k, r: k[0] == 'w' and r[1]*s > yb, (X, yb, Z))[1][1] for yb in range(150, 561, 5)}, u=(V@q[i, c]).reshape(-1, 6), s=s, 경우=f'{dn}, 짐 {p}, 스프링 {sp}, {t[i]*1e3:.1f} ms')
for n, r in sorted(O.items(), key=lambda a: -a[1]['v']): print(n, round(r['v']/(1 if '당김+' in n else 1e3), 2), 'Fa', np.round(r['Fa']), 'Ma Nm', np.round(r['Ma']/1e3, 1), r['경우'])
pickle.dump(dict(O=O, key=f.key), open(C.WORK/'land_w.pkl', 'wb'))
