"""ㄷ자 카본 다리 초안 (비교용, 본 배치에는 안 넣음). python hoop.py -> legs_compare.json + legs_data.js (legs.html 이 읽음)
앞뒤 두 개의 ⊓: 배 밑 가로관 + 꺾쇠 2 + 다리관 2 + 다리관 속 스프링과 미끄럼 봉 + 고무 발. 더 세게 닿으면 미끄럼 봉 속의 PLA 토막 (2 g) 이 먼저 찌그러짐.
착지 기준 3.6 km/h 는 제안이다 (사용자 확인 전). 손 계산급: 단단한 몸 + 발 질량 + 발마다 스프링·토막 힘식, 마찰은 발 속도 반대쪽 (glass.fall 을 그대로 씀)."""
import json, datetime, sys, copy, numpy as np, geom as G, glass, aero, legs, layout as X, perf
H = dict(bar_x=(70., 318.), bar_z=(33., 51.), bar_y=105., foot=[(21., 150., -174.), (394., 150., -174.)], bar=(20., 18.), leg=(18., 16.), rod=(14., 12.), pre=17., k=2.0, stroke=42., fp=138., crush=28., ku=20., fric=14., fr_rel=.05, foot_g=26., snag_N=230., rod_out=74., overlap=30.)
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
Zt = X.Zt; tube = X.tube
def loads_800(M, p):      # 스파 속 보강관을 Ø18/12 × 800 으로 늘린 경우 (y 400 까지 두 겹). 나머지는 본 계산과 같음
    R = X.parts_load(M, p); fix = {'앞 스파 y 160 (심관 끝)': (Zt(20, 14), Zt(20, 12)), '앞 스파 y 300 (속 보강관 끝)': (Zt(20, 18), Zt(20, 12)), '앞 스파 y 371 (바깥 스파 몫 뺌)': (Zt(20, 18), Zt(20, 12))}
    for n, (a, b) in fix.items(): r = R.pop(n); s = r['MPa']*a/b; R[n.replace('속 보강관 끝', '두 겹')] = dict(Nm=r['Nm'], MPa=round(s), sf=round(X.SIG/max(s, 1e-6), 1))
    return R
def spar_items(I):
    out = []
    for r in I:
        if '속 보강관' in r['n'] and '스파' in r['n']: r = dict(r, n='날개 안쪽 스파 속 보강관 Ø18/12 × 800 mm', m=round(tube(18, 12, 800), 1))
        if '속 심관' in r['n']: r = dict(r, n='날개 안쪽 스파 속 심관 Ø12/8 × 320 mm', m=round(tube(12, 8, 320), 1))
        if '옆판 덧판' in r['n']: r = dict(r, n=r['n'].replace('2 mm', '3 mm'), m=round(r['m']*1.5, 1))
        out.append(r)
    return out
def leg_items(q):
    I = []; a = lambda n, m, x, z, src, k='est': I.append(dict(n=n, m=round(float(m), 1), x=float(x), z=float(z), src=src, kind=k, grp='다리'))
    for i, s in enumerate('앞뒤'):
        bx, bz, (fx, fy, fz) = q['bar_x'][i], q['bar_z'][i], q['foot'][i]; L = np.linalg.norm([fx-bx, fy-q['bar_y'], fz-bz]); mx, mz = (bx+fx)/2, (bz+fz)/2; Lo = L-22-q['rod_out']-8
        a(f'ㄷ자 가로관 Ø20/18 × {2*q["bar_y"]-20:.0f} ({s})', tube(20, 18, 2*q['bar_y']-20), bx, bz, '계산', 'calc'); a(f'ㄷ자 꺾쇠 ×2 ({s})', 2*26, bx, bz-5, '계산: PLA 속 찬 Ø30, 물림 32+32'); a(f'ㄷ자 다리관 Ø18/16 × {Lo:.0f} ×2 ({s})', 2*tube(18, 16, Lo), mx, mz+20, '계산', 'calc')
        a(f'ㄷ자 미끄럼 봉 Ø14/12 × 110 ×2 ({s})', 2*tube(14, 12, 110), fx, fz+55, '계산', 'calc'); a(f'ㄷ자 스프링·부싱·PLA 토막·빠짐막이 핀 ×2 ({s})', 2*(10+4+3+2), mx, mz, '계산 10 + 추정 9'); a(f'ㄷ자 고무 발 ×2 ({s})', 2*6, fx, fz+8, '추정'); a(f'ㄷ자 안장 ×2·나일론 M4 ×4 ({s})', 2*17+6, bx, bz+10, '추정: PLA'); a(f'ㄷ자 가로관 매끈한 덮개 ({s})', 14, bx, bz, '추정: PLA 0.8 mm')
    return I
def airplane(p, q):
    PK, pk = X.packing(p); pos = {r['k']: r['c'] for r in PK if 'c' in r}; I = spar_items([r for r in X.items(p, pos) if r['grp'] != '다리' and '아래 귀' not in r['n']])+leg_items(q); M, x, z = X.cg(I); S, mac, _ = G.ref(); nt = aero.neutral(p, (x, z)); T, tb = p['tail'], p['tube']; fl = 1/(1+.5*1.225*(100/3.6)**2*T['b']*(T['cr']+T['ct'])/1e6*4.4*np.cos(np.radians(T['G']))**2*.9*.62**2/(2*X.E_C*X.It(tb['D'], tb['d'])*1e-12)); sm = lambda e: round((float(aero.eta(nt, (x, z), e, mac))+p['np_prop']-x)/mac*100, 1)
    return I, dict(mass=round(M), reserve=round(p['wmax']-M), cg=[round(x, 1), round(z, 1)], sm08=sm(.8), sm09=sm(.9), sm08_flex=sm(.8*fl), hover_front_pct=round((p['xr']-x)/(p['xr']-p['xf'])*100, 1), legs_g=round(sum(r['m'] for r in I if r['grp'] == '다리')))
def solve(p, q, pt, tg, name, cs, T=.2, fpk=1., snag=None):
    LG = LGs(q, fpk=fpk); ka = np.array([[c.get('ks', 1.)] for c in cs]); LG[0][0].ks = LG[1][0].ks = ka; o = glass.fall(dict(shoe_g=0), LG, pt, cs, T=T, mf=np.full(4, q['foot_g']/1e3), fb=snag); from_ = loads_800; best = {}
    hp = X.plate_h(207, p['plate']['y']); h2 = hp[1]-hp[0]; I2 = 2*5*(h2**3-20.4**3)/12; h3 = np.diff(X.plate_h(219, p['plate']['y']))[0]; secs = [('카본 옆판 창·홈 x 172', 172., lambda M: 1.8*M/(2*5*26**2/6)), ('카본 옆판 스파 구멍 x 207', 206., lambda M: max(M*h2/2/I2, 2*M*10.2/I2)), ('카본 옆판 스파 뒤 x 219', 219., lambda M: M/(2*5*h3**2/6))]
    for side in (1, -1):
        C = X.cutset(p, pt, tg, side)[1]; Ms = {n: glass.cut(o, c['sel'], (), c['at'])[0] for n, c in C.items()}; Md = {n: glass.sdof(M, C[n]['fr'], o['dt']) if C[n].get('fr') else M for n, M in Ms.items()}
        for MM in (Ms, Md):
            for j in range(len(cs)):
                for n, v in from_({n: m[:,j] for n, m in MM.items()}, p).items():
                    a = v.get('sf', v.get('sf_시험하중_27Nm'))
                    if a is not None and (n not in best or a < best[n][0]): best[n] = (a, v['Nm'], j)
    for n, x, f in secs:
        M = legs.plate(p, o, tg, x, pt); M = np.maximum(np.abs(M).max(0), np.abs(glass.sdof(M, C['앞 스파 y 25']['fr'], o['dt'])).max(0)); j = int(M.argmax()); best[n] = (round(float(200/f(M[j]*1e3)), 1), round(float(M[j]), 1), j)
    Fh = np.hypot(o['F'][...,0], o['F'][...,1]); F = o['F']; c = np.concatenate([LG[0][0].c, LG[1][0].c], 1); mx = np.concatenate([LG[0][0].mx, LG[1][0].mx], 1); D = {}
    # 다리 자체: 관·꺾쇠에 걸리는 모멘트 = 발 힘 x 팔 (순간마다)
    Mt = Mb = Mf = 0
    for k in range(4):
        i = k//2; s = 1 if k%2 == 0 else -1; ft = np.array(q['foot'][i])*[1, s, 1]; top = np.array([q['bar_x'][i], s*q['bar_y'], q['bar_z'][i]]); r = (ft-top)/1e3+o['d'][:,:,k]; m = np.cross(r, F[:,:,k]); Mt = max(Mt, float(np.linalg.norm(m, axis=2).max())); inn = np.array([q['bar_x'][i], s*31.5, q['bar_z'][i]]); m2 = np.cross((ft-inn)/1e3+o['d'][:,:,k], F[:,:,k]); Mb = max(Mb, float(np.linalg.norm(m2, axis=2).max())); Mf = max(Mf, float((Fh[:,:,k]*(q['rod_out']+8-np.clip(o['d'][:,:,k,2]*1e3, 0, 60))/1e3).max()))
    Hh = max(float(np.abs(F[:,:,a,0]+F[:,:,a+1,0]).max()) for a in (0, 2)); fr = {n: dict(sf=v[0], Nm=v[1]) for n, v in best.items()}; w = min(fr, key=lambda n: fr[n]['sf'])
    return o, dict(case=name, n=len(cs), g=round(float((np.linalg.norm(o['A'], axis=2).max(0)/9.81).max()), 1), foot_N=round(float(F[...,2].max())), foot_h_N=round(float(Fh.max())), hoop_x_N=round(Hh), stroke=round(float(mx.max()), 1), crushed=round(float(c.max()), 1), n_crushed=int((c.max(1) > .05).sum()), frame_sf=fr[w]['sf'], frame_part=w, frame=fr, prop_mm=round(float(o['clr'][:,0].min())), tail_mm=round(float(o['clr'][:,1].min())), belly_mm=round(float(o['clr'][:,8:].min())), leg_Nm=round(Mt, 1), bar_Nm=round(Mb, 1), rod_Nm=round(Mf, 1), touch=int(np.isfinite(o['hit']).sum()))
T3 = legs.T3; mus = (0., .2, .4)
def grid(v, tilts=T3, mus=mus, ks=(.9, 1., 1.1), V=1.): return [dict(c, v=v) for c in [dict(pitch=a, roll=b, mu=m, vx=x*V, vy=y*V, ks=k) for a, b in tilts for m in mus for x, y in ([(0, 0)] if m == 0 else [(-1, 0), (1, 0), (0, -1), (0, 1)]) for k in ks]]
def area(cover):      # 다리 항력 넓이 m2 (항력계수 x 넓이, 추정). cover = 다리관에 물방울 모양 덮개
    L = 117.; return 4*(1.1*.018*L/1e3 if not cover else .2*.021*L/1e3)+4*1.1*.014*.068+4*.9*.02*.012+4*.6*.03*.03+2*.12*.2*.024
def fly(p, M, S, cda):
    base = {k: v for k, v in perf.drag_area(p, S, True)[0].items() if k != 'legs'}; f = 1.1*(sum(base.values())+cda); W = M/1e3*9.81; dr = lambda v: .5*1.225*v*v*f+W*W/(.5*1.225*v*v*np.pi*4*.8); v = 70/3.6; T = perf.full('13x8E', v)[1]; ok = [u for u in np.arange(50, 140, .5)/3.6 if perf.full('13x8E', u)[1] > dr(u)]
    return dict(legs_N=round(.5*1.225*v*v*1.1*cda, 1), drag_N=round(dr(v), 1), climb=round((T-dr(v))/W*v, 1), vmax=round(ok[-1]*3.6), amp70=round(float(perf.need('13x8E', v, dr(v))), 1))
def main():
    p = json.loads(json.dumps(X.P)); q = H; I, R = airplane(p, q); pt, tg = X.points(p, I); C = []; t5 = legs.T5
    def go(name, cs, basis, **k):      # 부싱이 뻑뻑한 경우 (0.3) 와 매끄러운 경우 (0.05), 토막 힘 ±20 % 를 모두 풀고 나쁜 값만
        rs = []
        for rel in (.05, .3):
            for fpk in ((.8, 1.2) if basis != 'snag' else (1.2,)): rs.append(solve(p, dict(q, fr_rel=rel), pt, tg, name, cs, fpk=fpk, snag=q['snag_N']*1.2 if basis == 'snag' else None, T=.2)[1])
        r = dict(rs[0]); [r.update({k_: max(a[k_] for a in rs)}) for k_ in ('g', 'foot_N', 'foot_h_N', 'hoop_x_N', 'stroke', 'crushed', 'n_crushed', 'leg_Nm', 'bar_Nm', 'rod_Nm', 'touch')]; [r.update({k_: min(a[k_] for a in rs)}) for k_ in ('prop_mm', 'tail_mm', 'belly_mm')]; r['frame'] = {n: min((a['frame'][n] for a in rs), key=lambda v: v['sf']) for n in rs[0]['frame']}; w = min(r['frame'], key=lambda n: r['frame'][n]['sf']); r.update(frame_sf=r['frame'][w]['sf'], frame_part=w, basis=basis, n=len(cs)*len(rs)); C.append(r); print({k_: v for k_, v in r.items() if k_ != 'frame'}, flush=True)
    go('3.6 km/h, 3도까지', grid(1.), 'proposal'); go('3.6 km/h, 5도 앞뒤+옆 (참고)', grid(1., t5), 'ref'); go('3.6 km/h, 마찰 0.6~0.8 (참고)', grid(1., mus=(.6, .8)), 'ref'); go('5.4 km/h, 3도까지 (참고)', grid(1.5), 'ref'); go('7.2 km/h, 3도까지 (토막이 찌그러짐)', grid(2.), 'break')
    sn = lambda k: [10. if i == k else .4 for i in range(4)]; go('발 하나가 걸림 1~2 m/s (안장 나사가 끊김, 참고)', [dict(mu=sn(k), vx=a*v, vy=b*v, v=1.) for k in range(4) for a, b in ((1, 0), (-1, 0), (0, 1), (0, -1)) for v in (1., 2.)], 'snag')
    # 처음 부서지는 속도, 뼈대 한계 속도
    sw = []
    for v in (1., 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.8, 2., 2.2, 2.4):
        r0 = [solve(p, dict(q, fr_rel=.05), pt, tg, '', grid(v, ks=(1.,), mus=(0., .4)), fpk=f)[1] for f in (.8, 1., 1.2)]; sw.append(dict(ms=v, kmh=round(v*3.6, 1), crushed=[a['crushed'] for a in r0], frame_sf=[a['frame_sf'] for a in r0], prop=[a['prop_mm'] for a in r0], g=[a['g'] for a in r0])); print(sw[-1], flush=True)
    lv = [dict(ms=v, crushed=solve(p, q, pt, tg, '', [dict(v=v)], fpk=1.)[1]['crushed']) for v in np.arange(1., 2.01, .1).round(1)]
    # 미끄럼·넘어짐
    TI = [(0., 0.), (3., 0.), (-3., 0.), (0., 3.), (3., 3.), (-3., 3.)]; VX = [s*v for s in (-1, 1) for v in (.5, 1., 1.5, 2., 2.5, 3.)]; lim = {}
    for ax in ('vx', 'vy'):
        for v in (1.,):
            cs = [{'pitch': a, 'roll': b, 'mu': m, ax: u, 'v': v} for m in (.2, .4) for a, b in TI for u in VX]; o = glass.fall(dict(shoe_g=0), LGs(q), pt, cs, T=1.2, dt=6e-5, every=20, mf=np.full(4, q['foot_g']/1e3)); hit = np.isfinite(o['hit'])
            for sg, nm in ((-1, 'neg'), (1, 'pos')):
                L = 0.
                for u in (.5, 1., 1.5, 2., 2.5, 3.):
                    b = [j for j, c in enumerate(cs) if c[ax] == sg*u and hit[j]]
                    if b: lim[ax+nm+'_next'] = dict(ms=u, n=len(b), of=12, where=sorted({glass.CN[o['hw'][j]] for j in b})); break
                    L = u
                lim[ax+nm] = L
    print(lim)
    # 검산
    o = glass.fall(dict(shoe_g=0), LGs(q, lossless=True), pt, [dict(v=1.), dict(v=1., pitch=3., roll=3.)], T=.15, mf=np.full(4, q['foot_g']/1e3), zeta=0.); e = o['E']; o2 = glass.fall(dict(shoe_g=0), LGs(q), pt, [dict(v=1., mu=.2, vx=-2.), dict(v=1., mu=.4, vy=2.)], T=.15, mf=np.full(4, q['foot_g']/1e3)); chk = dict(energy_err_pct=round(float(np.abs(e/e[0]-1).max()*100), 2)); mt = o2['M']+4*q['foot_g']/1e3; imp = []
    for j, m in enumerate((.2, .4)): sl = o2['vh'][:,j] > .05; imp.append(round(float(o2['fr'][:,j][sl].sum()/(m*o2['N'][:,j][sl].sum())), 3))
    n_ = o2['X'].shape[0]; vz = np.gradient(o2['X'][:,0,2], o2['dt'])[-2]; chk.update(friction_ratio=imp, impulse=dict(Ns=round(float(o2['N'][:,0].sum()*o2['dt']), 2), expected=round(float(o2['M']*(vz+1.)+mt*9.81*n_*o2['dt']), 2))); print(chk)
    # 다리 검산
    J, B = C[0], C[4]; L_ = []; Zb, Zl, Zr = Zt(20, 18), Zt(18, 16), Zt(14, 12); Ze = Zt(30, 20)
    for n, k, Z, S, need in (('가로관 Ø20/18 (안장 옆)', 'bar_Nm', Zb, 200, 2.), ('다리관 Ø18/16 (꺾쇠 끝)', 'leg_Nm', Zl, 200, 2.), ('미끄럼 봉 Ø14/12', 'rod_Nm', Zr, 200, 2.), ('꺾쇠 PLA 속 찬 Ø30', 'leg_Nm', Ze, 20, 1.7)): L_.append(dict(part=n, sf=round(S*Z/J[k]/1e3, 1), sf72=round(S*Z/B[k]/1e3, 1), need=need))
    pry = lambda r: r['hoop_x_N']*(33+174)/45.; L_.append(dict(part='안장 나일론 M4 (둘이 당겨짐, 하나 510 N 가정)', sf=round(2*510/pry(J), 1), sf72=round(2*510/pry(B), 1), need=1.5)); L_.append(dict(part='PLA 토막이 안 찌그러짐 (스프링 끝까지 힘 ÷ 토막 힘 -20 %)', sf=round(q['fp']*.8/(q['pre']+q['k']*min(J['stroke'], q['stroke'])), 1), sf72=0, need=1.)); [print(a) for a in L_]
    S = G.ref()[0]/1e6; M = R['mass']; d6 = json.load(open(G.HERE/'layout.json', encoding='utf8')); A5 = json.load(open(G.HERE/'legs_round5.json', encoding='utf8')); fly_ = dict(bare=fly(p, M, S, area(False)), cover=fly(p, M+28, S, area(True)), prop12=[r for r in d6['perf']['rows'] if r['prop'] == '12x6E' and r['kmh'] == 70], prop13=[r for r in d6['perf']['rows'] if r['prop'] == '13x8E' and r['kmh'] == 70])
    # 옛 다리의 3.6 km/h 는 안 풂 -> 같은 7.2 km/h 줄만 비교에 씀
    out = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), script='concept_thin/hoop.py', note='착지 기준 3.6 km/h 는 제안, 사용자 확인 전', inputs=q, items=[r for r in I if r['grp'] == '다리'], result=R, cases=C, sweep=sw, first_ms=next(a['ms'] for a in sw if max(a['crushed']) > 0), level_first_kmh=round(3.6*next((a['ms'] for a in lv if a['crushed'] > 0), 9), 1), level=lv, slide=lim, legs=L_, fly=fly_, check=chk, spring=dict(d=1.6, D=13.4, n=round(79000*1.6**4/(8*13.4**3*q['k']), 1), MPa=round(8*(q['pre']+q['k']*q['stroke'])*13.4*1.17/(np.pi*1.6**3))), glass=dict(result=d6['result'], by=d6['loads']['by_tilt'], slide=d6['loads']['slide_limit'], legs_g=round(sum(r['m'] for r in d6['items'] if r['grp'] == '다리' or '아래 귀' in r['n']))), spring_legs=A5)
    s = json.dumps(out, ensure_ascii=False, indent=1, default=lambda v: v.item()); (G.HERE/'legs_compare.json').write_text(s, encoding='utf8'); (G.HERE/'legs_data.js').write_text('// hoop.py 가 만듦\nwindow.LEGS='+s+';\n', encoding='utf8'); print(R, fly_['bare'], fly_['cover'], fly_['prop12'], out['spring'])
if __name__ == '__main__': main()
