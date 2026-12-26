"""ㄷ자 카본 다리 착지 계산. layout.py 가 부름 (hoop.run). 앞뒤 두 개의 ⊓: 배 밑 가로관 + 꺾쇠 2 + 다리관 2 + 다리관 속 스프링과 미끄럼 봉 + 고무 발. 더 세게 닿으면 미끄럼 봉 속의 PLA 토막 (2 g) 이 먼저 찌그러짐.
착지 기준 3.6 km/h 는 제안이다 (사용자에게 알렸고 확인은 안 받음). 손 계산급: 단단한 몸 + 발 질량 + 발마다 스프링·토막 힘식, 마찰은 발 속도 반대쪽 (glass.fall 을 그대로 씀)."""
import json, numpy as np, geom as G, glass
RHO_C, RHO = 1.55e-3, 1.24e-3; tube = lambda D, d, L: np.pi/4*(D*D-d*d)*L*RHO_C; Zt = lambda D, d=0: np.pi/32*(D**4-d**4)/D
T3 = [(a, b) for a in (0., 3., -3.) for b in (0., 3., -3.)]; T5 = [(a, b) for a in (5., -5.) for b in (5., -5.)]
class Sprung:      # glass.Leg 대신 쓰는 힘식. z 눌림 mm -> N. c = 토막이 찌그러진 길이 (되돌아오지 않음)
    mass = 0.
    def __init__(s, q, fpk=1., lossless=False): s.q, s.fpk, s.free = q, fpk, lossless; s.c = None; s.ks = 1.      # ks: 스프링 상수 배 (경우마다). 토막 힘에는 안 곱해지게 나눠 둠
    def look(s, du, dz):
        q = s.q
        if s.c is None: s.c = np.zeros_like(dz); s.p = dz.copy(); s.mx = dz.copy()*0
        f = lambda x: np.where(x > 0, q['pre']*np.clip(x/.5, 0, 1)+q['k']*x+300.*np.maximum(x-q['stroke'], 0), 0.)
        F = f(dz-s.c); lim = q['fp']*s.fpk/s.ks
        if not s.free:
            over = (F > lim) & (s.c < q['crush']); xl = q['stroke']+(lim-q['pre']-q['k']*q['stroke'])/(300.+q['k']); s.c = np.where(over, np.minimum(np.maximum(dz-xl, s.c), q['crush']), s.c); F = f(dz-s.c)
        v = (dz-s.p)/5e-5/1e3; s.p = dz.copy(); s.mx = np.maximum(s.mx, dz); fr = 0*F if s.free else np.where(dz > 0, (q['fric']+q['fr_rel']*F)*np.tanh(v/.03), 0); x = np.maximum(dz-s.c, 0); e = q['pre']*np.where(x < .5, x*x, x-.25)+.5*q['k']*x*x+150*np.maximum(x-q['stroke'], 0)**2+np.where(dz < 0, 100*dz*dz, 0)
        A = np.zeros(dz.shape+(12,)); A[...,0] = q['ku']*du; A[...,1] = F+fr+np.where(dz < 0, 200*dz, 0); A[...,2] = q['ku']; A[...,3] = e+.5*q['ku']*du*du; return A
def LGs(q, **k): return [(Sprung(q, **k), np.array(f)/1e3*0, np.array(f)/1e3, np.array([0., 1.])) for f in q['foot']]
def leg_len(q, i): return float(np.linalg.norm([q['foot'][i][0]-q['bar_x'][i], q['foot'][i][1]-q['bar_y'], q['foot'][i][2]-q['bar_z'][i]]))
def leg_items(q):
    I = []; a = lambda n, m, x, z, src, k='est': I.append(dict(n=n, m=round(float(m), 1), x=round(float(x), 1), z=round(float(z), 1), src=src, kind=k, grp='다리')); (B, b), (D, d), (R, r_), E, g, bd = q['bar'], q['leg'], q['rod'], q['elbow'], q['grip'], q['bend']
    for i, s in enumerate('앞뒤'):
        bx, bz, (fx, fy, fz) = q['bar_x'][i], q['bar_z'][i], q['foot'][i]; L = leg_len(q, i); mx, mz = (bx+fx)/2, (bz+fz)/2; Lo = L-bd-q['rod_out']; Lb = 2*(q['bar_y']-bd); Ve = 2*(g-bd)*np.pi/4*(E*E-B*B)*.93+1.7*bd*np.pi/4*E*E
        a(f'ㄷ자 가로관 Ø{B:.0f}/{b:.0f} × {Lb:.0f} ({s})', tube(B, b, Lb), bx, bz, '계산', 'calc'); a(f'ㄷ자 꺾쇠 ×2 ({s})', 2*Ve*RHO, bx, bz-5, f'계산: 속 찬 PLA Ø{E:.0f}, 관 물림 {g-bd:.0f}~{g:.0f}'); a(f'ㄷ자 다리관 Ø{D:.0f}/{d:.0f} × {Lo:.0f} ×2 ({s})', 2*tube(D, d, Lo), mx, mz+20, '계산', 'calc')
        a(f'ㄷ자 미끄럼 봉 Ø{R:.0f}/{r_:.0f} × 110 ×2 ({s})', 2*tube(R, r_, 110), fx, fz+55, '계산', 'calc'); a(f'ㄷ자 스프링·부싱·PLA 토막·빠짐막이 핀 ×2 ({s})', 2*(10+4+3+2), mx, mz, '계산 10 + 추정 9'); a(f'ㄷ자 고무 발 ×2 ({s})', 2*7, fx, fz+8, '추정')
        a(f'ㄷ자 안장 (받침 2, 옆판 블록 2, 나일론 볼트 4) ({s})', 2*22+2*13+10, bx, bz+12, '추정: PLA')
    return I
def solve(p, q, pt, tg, name, cs, T=.2, fpk=1., snag=None):
    import layout as X, legs
    LG = LGs(q, fpk=fpk); ka = np.array([[c.get('ks', 1.)] for c in cs]); LG[0][0].ks = LG[1][0].ks = ka; o = glass.fall(dict(shoe_g=0), LG, pt, cs, T=T, mf=np.full(4, q['foot_g']/1e3), fb=snag); best = {}; J = {}
    tk = 2*(p['keel']['t']+p['keel']['dbl']); hp = X.plate_h(207, p['plate']['y']); h2 = hp[1]-hp[0]; I2 = tk*(h2**3-20.4**3)/12; h3 = np.diff(X.plate_h(219, p['plate']['y']))[0]; secs = [('카본 옆판 창·홈 x 172', 172., lambda M: 1.8*M/(tk*26**2/6)), ('카본 옆판 스파 구멍 x 207', 206., lambda M: max(M*h2/2/I2, 2*M*10.2/I2)), ('카본 옆판 스파 뒤 x 219', 219., lambda M: M/(tk*h3**2/6))]
    hy = lambda M, ax: float(np.sqrt((M[:,:,ax]**2).sum(2)).max())
    for side in (1, -1):
        C = X.cutset(p, pt, tg, side)[1]; Ms = {n: glass.cut(o, c['sel'], (), c['at'])[0] for n, c in C.items()}; Md = {n: glass.sdof(M, C[n]['fr'], o['dt']) if C[n].get('fr') else M for n, M in Ms.items()}
        for MM in (Ms, Md):
            for k, v in dict(T=float(np.abs(MM['날개 뿌리 y 110'][:,:,1]).max()), tail=hy(MM['꼬리관 뿌리'], [1, 2]), outer=hy(MM['바깥 스파 y 451'], [0, 2]), boom=max(hy(MM['붐 앞 허브 끝'], [1, 2]), hy(MM['붐 뒤 허브 끝'], [1, 2]))).items(): J[k] = max(J.get(k, 0), v)
            for j in range(len(cs)):
                for n, v in X.parts_load({n: m[:,j] for n, m in MM.items()}, p).items():
                    a = v.get('sf', v.get('sf_시험하중_27Nm'))
                    if a is not None and (n not in best or a < best[n][0]): best[n] = (a, v['Nm'], j)
    for n, x, f in secs:
        M = legs.plate(p, o, tg, x, pt); M = np.maximum(np.abs(M).max(0), np.abs(glass.sdof(M, C['앞 스파 y 25']['fr'], o['dt'])).max(0)); j = int(M.argmax()); best[n] = (round(float(200/f(M[j]*1e3)), 1), round(float(M[j]), 1), j)
    F = o['F']; Fh = np.hypot(F[...,0], F[...,1]); c = np.concatenate([LG[0][0].c, LG[1][0].c], 1); mx = np.concatenate([LG[0][0].mx, LG[1][0].mx], 1)
    # 다리 자체: 발 힘 x 팔 (순간마다). 안장 볼트 = 가로관 둘레 앞뒤 모멘트 + 좌우 모멘트 - 누르는 힘
    Mt = Mb = Mf = Sc = 0; L = p['screw']['pitch']+p['screw']['toe']; Hh = 0
    for i in (0, 1):
        My = Mx = Nz = 0; bc = np.array([q['bar_x'][i], 0, q['bar_z'][i]])
        for k in (2*i, 2*i+1):
            s = 1 if k%2 == 0 else -1; ft = np.array(q['foot'][i])*[1, s, 1]; d = o['d'][:,:,k]; f = F[:,:,k]; top = np.array([q['bar_x'][i], s*q['bar_y'], q['bar_z'][i]]); Mt = max(Mt, float(np.linalg.norm(np.cross((ft-top)/1e3+d, f), axis=2).max())); inn = np.array([q['bar_x'][i], s*50., q['bar_z'][i]]); Mb = max(Mb, float(np.linalg.norm(np.cross((ft-inn)/1e3+d, f)[:,:,[0, 2]], axis=2).max())); Mf = max(Mf, float((Fh[:,:,k]*(q['rod_out']+8-np.clip(d[:,:,2]*1e3, 0, 60))/1e3).max()))
            m = np.cross((ft-bc)/1e3+d, f); My = My+m[:,:,1]; Mx = Mx+m[:,:,0]; Nz = Nz+f[:,:,2]
        Sc = max(Sc, float((np.abs(My)*1e3/(2*L)+np.abs(Mx)*1e3/(2*82)-Nz/4).max())); Hh = max(Hh, float(np.abs(F[:,:,2*i,0]+F[:,:,2*i+1,0]).max()))
    fr = {n: dict(sf=v[0], Nm=v[1]) for n, v in best.items()}; w = min(fr, key=lambda n: fr[n]['sf'])
    return o, dict(case=name, n=len(cs), g=round(float((np.linalg.norm(o['A'], axis=2).max(0)/9.81).max()), 1), foot_N=round(float(F[...,2].max())), foot_h_N=round(float(Fh.max())), hoop_x_N=round(Hh), screw_N=round(Sc), stroke=round(float(mx.max()), 1), crushed=round(float(c.max()), 1), n_crushed=int((c.max(1) > .05).sum()), frame_sf=fr[w]['sf'], frame_part=w, frame=fr, prop_mm=round(float(o['clr'][:,0].min())), tail_mm=round(float(o['clr'][:,1].min())), belly_mm=round(float(o['clr'][:,8:].min())), leg_Nm=round(Mt, 1), bar_Nm=round(Mb, 1), rod_Nm=round(Mf, 1), touch=int(np.isfinite(o['hit']).sum()), J=J)
mus = (0., .2, .4)
def grid(v, tilts=T3, mus=mus, ks=(.9, 1., 1.1), V=1.): return [dict(c, v=v) for c in [dict(pitch=a, roll=b, mu=m, vx=x*V, vy=y*V, ks=k) for a, b in tilts for m in mus for x, y in ([(0, 0)] if m == 0 else [(-1, 0), (1, 0), (0, -1), (0, 1)]) for k in ks]]
def slide(p, q, pt, v=1., T=1.2):
    TI = [(0., 0.), (3., 0.), (-3., 0.), (0., 3.), (3., 3.), (-3., 3.)]; VX = [s*u for s in (-1, 1) for u in (.5, 1., 1.5, 2., 2.5, 3.)]; lim = {}
    for ax in ('vx', 'vy'):
        cs = [{'pitch': a, 'roll': b, 'mu': m, ax: u, 'v': v} for m in (.2, .4) for a, b in TI for u in VX]; o = glass.fall(dict(shoe_g=0), LGs(q), pt, cs, T=T, dt=6e-5, every=20, mf=np.full(4, q['foot_g']/1e3)); hit = np.isfinite(o['hit'])
        for sg, nm in ((-1, 'neg'), (1, 'pos')):
            L = 0.
            for u in (.5, 1., 1.5, 2., 2.5, 3.):
                b = [j for j, c in enumerate(cs) if c[ax] == sg*u and hit[j]]
                if b: lim[ax+nm+'_next'] = dict(ms=u, n=len(b), of=12, where=sorted({glass.CN[o['hw'][j]] for j in b})); break
                L = u
            lim[ax+nm] = L
    return lim
def worst(p, q, pt, tg, name, cs, basis):      # 부싱이 뻑뻑한 경우 (0.3) 와 매끄러운 경우 (0.05), 토막 힘 ±20 % 를 모두 풀고 나쁜 값만
    S = p['screw']; snag = 1.2*2*S['N']*(S['pitch']+S['toe'])/(q['bar_z'][0]-q['foot'][0][2]) if basis == 'snag' else None; rs = []
    for rel in (.05, .3):
        for fpk in ((.8, 1.2) if basis != 'snag' else (1.2,)): rs.append(solve(p, dict(q, fr_rel=rel), pt, tg, name, cs, fpk=fpk, snag=snag)[1])
    r = dict(rs[0]); [r.update({k: max(a[k] for a in rs)}) for k in ('g', 'foot_N', 'foot_h_N', 'hoop_x_N', 'screw_N', 'stroke', 'crushed', 'n_crushed', 'leg_Nm', 'bar_Nm', 'rod_Nm', 'touch')]; [r.update({k: min(a[k] for a in rs)}) for k in ('prop_mm', 'tail_mm', 'belly_mm')]; r['J'] = {k: round(max(a['J'][k] for a in rs), 1) for k in rs[0]['J']}
    r['frame'] = {n: min((a['frame'][n] for a in rs), key=lambda v: v['sf']) for n in rs[0]['frame']}; w = min(r['frame'], key=lambda n: r['frame'][n]['sf']); r.update(frame_sf=r['frame'][w]['sf'], frame_part=w, basis=basis, n=len(cs)*len(rs)); print({k: v for k, v in r.items() if k != 'frame'}, flush=True); return r
def leg_sf(p, q, C):
    J, B = C[0], C[1]; S = p['screw']; L_ = []; (b, bi), (d, di), (r, ri) = q['bar'], q['leg'], q['rod']; E = q['elbow']; g = q['grip']-q['bend']/2
    for n, k, Z, s, need in ((f'가로관 Ø{b:.0f}/{bi:.0f} (안장 끝)', 'bar_Nm', Zt(b, bi), 200, 2.), (f'다리관 Ø{d:.0f}/{di:.0f} (꺾쇠 끝)', 'leg_Nm', Zt(d, di), 200, 2.), (f'미끄럼 봉 Ø{r:.0f}/{ri:.0f}', 'rod_Nm', Zt(r, ri), 200, 2.), (f'꺾쇠 PLA Ø{E:.0f} (관 끝나는 자리)', 'leg_Nm', Zt(E, b), 20, 1.7), ('꺾쇠 속에서 관이 눌리는 압력', 'leg_Nm', b*g*g/6, 45, 1.8)): L_.append(dict(part=n, load36=J[k], load72=B[k], sf=round(s*Z/J[k]/1e3, 1), sf72=round(s*Z/B[k]/1e3, 1), need=need))
    L_.append(dict(part=f"안장 볼트 {S['name']} (하나 {S['N']:.0f} N 가정, -20 % 로 셈)", load36=J['screw_N'], load72=B['screw_N'], unit='N', sf=round(.8*S['N']/J['screw_N'], 1), sf72=round(.8*S['N']/B['screw_N'], 1), need=1.5)); W = 24*20**2/6
    L_.append(dict(part='안장 받침 PLA (볼트에서 관까지 휨, 24×20)', load36=J['screw_N'], load72=B['screw_N'], unit='N', sf=round(20*W/(J['screw_N']*22), 1), sf72=round(20*W/(B['screw_N']*22), 1), need=1.7)); F = lambda k: k['screw_N']*S['pitch']/56
    L_.append(dict(part='안장 블록 → 옆판 M3×20 (옆판 구멍 눌림)', load36=round(F(J)), load72=round(F(B)), unit='N', sf=round(200*3.4*p['keel']['t']/F(J), 1), sf72=round(200*3.4*p['keel']['t']/F(B), 1), need=2.)); L_.append(dict(part='안장 블록 → 옆판 M3×20 (PLA 눌림, 3×17)', load36=round(F(J)), load72=round(F(B)), unit='N', sf=round(45*51/F(J), 1), sf72=round(45*51/F(B), 1), need=1.8))
    L_.append(dict(part='PLA 토막이 안 찌그러짐 (토막 힘 -20 %)', load36=round(q['pre']+q['k']*min(J['stroke'], q['stroke'])), unit='N', sf=round(q['fp']*.8/(q['pre']+q['k']*min(J['stroke'], q['stroke'])), 1), sf72=None, need=1.)); return L_
def run(p, pt, tg, quick=False):
    q = p['hoop']; C = [worst(p, q, pt, tg, '3.6 km/h, 3도까지', grid(1.), 'proposal'), worst(p, q, pt, tg, '7.2 km/h, 3도까지 (토막 희생)', grid(2.), 'break')]; out = dict(cases=C, legs=leg_sf(p, q, C), joint_loads={'3.6': C[0]['J'], '7.2': C[1]['J']}); [print(a) for a in out['legs']]
    if quick: return out
    C.append(worst(p, q, pt, tg, '3.6 km/h, 5도 앞뒤+옆 (참고)', grid(1., T5), 'ref')); C.append(worst(p, q, pt, tg, '5.4 km/h, 3도까지 (참고)', grid(1.5), 'ref')); sn = lambda k: [10. if i == k else .4 for i in range(4)]; C.append(worst(p, q, pt, tg, '발 하나가 걸림 1~2 m/s (안장 볼트가 끊김, 참고)', [dict(mu=sn(k), vx=a*v, vy=b*v, v=1.) for k in range(4) for a, b in ((1, 0), (-1, 0), (0, 1), (0, -1)) for v in (1., 2.)], 'snag')); sw = []
    for v in (1., 1.1, 1.2, 1.3, 1.4, 1.6, 1.8, 2., 2.2):
        r0 = [solve(p, dict(q, fr_rel=.05), pt, tg, '', grid(v, ks=(1.,), mus=(0., .4)), fpk=f)[1] for f in (.8, 1., 1.2)]; sw.append(dict(ms=v, kmh=round(v*3.6, 1), crushed=[a['crushed'] for a in r0], frame_sf=[a['frame_sf'] for a in r0], prop=[a['prop_mm'] for a in r0], g=[a['g'] for a in r0]))
    lv = [dict(ms=float(v), crushed=solve(p, q, pt, tg, '', [dict(v=v)], fpk=1.)[1]['crushed']) for v in np.arange(1., 2.01, .1).round(1)]; lim = slide(p, q, pt); print(lim, flush=True)
    o = glass.fall(dict(shoe_g=0), LGs(q, lossless=True), pt, [dict(v=1.), dict(v=1., pitch=3., roll=3.)], T=.15, mf=np.full(4, q['foot_g']/1e3), zeta=0.); e = o['E']; o2 = glass.fall(dict(shoe_g=0), LGs(q), pt, [dict(v=1., mu=.2, vx=-2.), dict(v=1., mu=.4, vy=2.)], T=.15, mf=np.full(4, q['foot_g']/1e3)); imp = []
    for j, m in enumerate((.2, .4)): sl = o2['vh'][:,j] > .05; imp.append(round(float(o2['fr'][:,j][sl].sum()/(m*o2['N'][:,j][sl].sum())), 3))
    chk = dict(energy_err_pct=round(float(np.abs(e/e[0]-1).max()*100), 2), friction_ratio=imp)
    out.update(sweep=sw, first_ms=next((a['ms'] for a in sw if max(a['crushed']) > 0), None), level=lv, level_first_kmh=round(3.6*next((a['ms'] for a in lv if a['crushed'] > 0), 9), 1), slide=lim, check=chk, spring=dict(d=1.6, D=13.4, n=round(79000*1.6**4/(8*13.4**3*q['k']), 1), MPa=round(8*(q['pre']+q['k']*q['stroke'])*13.4*1.17/(np.pi*1.6**3))), note='착지 기준 3.6 km/h 는 제안 (사용자에게 알림, 확인은 안 받음)'); return out
