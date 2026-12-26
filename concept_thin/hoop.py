"""ㄷ자 카본 다리 착지 계산. layout.py 가 부름 (hoop.run). 앞뒤 두 개의 ⊓: 배 밑 가로관 + 꺾쇠 2 + 다리관 2 + 다리관 속 미끄럼 봉 (봉 속에 스프링) + 발. 더 세게 닿으면 발 속의 PLA 통이 먼저 찌그러짐. 힘은 다리 축을 따라, 부싱 마찰은 옆힘 반력에 비례 (axleg.py).
착지 기준 3.6 km/h 는 제안이다 (사용자에게 알렸고 확인은 안 받음). 손 계산급: 단단한 몸 + 발 질량 + 발마다 스프링·토막 힘식, 마찰은 발 속도 반대쪽 (glass.fall 을 그대로 씀)."""
import json, numpy as np, geom as G, glass, axleg
RHO_C, RHO = 1.55e-3, 1.24e-3; tube = lambda D, d, L: np.pi/4*(D*D-d*d)*L*RHO_C; Zt = lambda D, d=0: np.pi/32*(D**4-d**4)/D
T3 = [(a, b) for a in (0., 3., -3.) for b in (0., 3.)]; T5 = [(a, b) for a in (5., -5.) for b in (5., -5.)]      # 옆으로 기움은 대칭이라 한쪽만, 옆 미끄럼은 양쪽
def leg_len(q, i): return float(np.linalg.norm([q['foot'][i][0]-q['bar_x'][i], q['foot'][i][1]-q['bar_y'], q['foot'][i][2]-q['bar_z'][i]]))
def spring(q):      # 봉 (속 Ø12) 안에 들어가는 압축 스프링. 응력은 바닥 (stroke) 까지 눌렸을 때, 굽은 선 보정 넣음. 강선 (피아노선) 이 영구히 줄기 시작하는 값은 당김 세기 약 2150 의 45~50 % = 970~1070 으로 봄 (일반 설계값)
    d, D = q['wire'], 11.3-q['wire']; C = D/d; K = (4*C-1)/(4*C-4)+.615/C; n = 79000*d**4/(8*D**3*q['k']); F = q['pre']+q['k']*q['stroke']; sol = (n+2)*d; return dict(d=d, D=round(D, 1), n=round(n, 1), solid=round(sol), free=round(sol+3+q['stroke']+q['pre']/q['k']), fitted=round(sol+3+q['stroke']), N=round(F), MPa=round(8*F*D*K/(np.pi*d**3)), limit_MPa=970, g=round((n+2)*np.pi*D*np.pi/4*d*d*7.85e-3, 1))
def leg_items(q):
    I = []; a = lambda n, m, x, z, src, k='est': I.append(dict(n=n, m=round(float(m), 1), x=round(float(x), 1), z=round(float(z), 1), src=src, kind=k, grp='다리')); (B, b), (D, d), (R, r_), E, g, bd = q['bar'], q['leg'], q['rod'], q['elbow'], q['grip'], q['bend']
    for i, s in enumerate('앞뒤'):
        bx, bz, (fx, fy, fz) = q['bar_x'][i], q['bar_z'][i], q['foot'][i]; L = leg_len(q, i); mx, mz = (bx+fx)/2, (bz+fz)/2; Lo = L-bd-q['ext']; Lb = 2*(q['bar_y']-bd); sp = spring(q)
        a(f'ㄷ자 가로관 Ø{B:.0f}/{b:.0f} × {Lb:.0f} ({s})', tube(B, b, Lb), bx, bz, '계산', 'calc'); a(f'ㄷ자 꺾쇠 ×2 ({s})', 2*37.7, bx, bz-5, 'cad/body 슬라이서 (브림 뺌)', 'slice'); a(f'ㄷ자 다리관 Ø{D:.0f}/{d:.0f} × {Lo:.0f} ×2 ({s})', 2*tube(D, d, Lo), mx, mz+20, '계산', 'calc')
        a(f"ㄷ자 미끄럼 봉 Ø{R:.0f}/{r_:.0f} × {q['rod_L']:.0f} ×2 ({s})", 2*tube(R, r_, q['rod_L']), fx, fz+36+q['rod_L']/2, '계산', 'calc'); a(f'ㄷ자 스프링·버팀 봉·부싱 ×2 ({s})', 2*(sp['g']+tube(8, 6, 80 if i == 0 else 97)+tube(8, 6, 38)+3.6), mx, mz, f"계산: 스프링 {sp['g']} g + 버팀 봉과 발 속 봉 Ø8/6, 부싱과 멈춤 고리 3.6 (추정)"); a(f'ㄷ자 발 (찌그러지는 PLA 통 + 고무) ×2 ({s})', 2*(6.2+3.5), fx, fz+14, 'cad/body 슬라이서 6.2 + 고무 3.5 (추정)')
        a(f'ㄷ자 안장 (받침 2, 옆판 블록 2, 나일론 볼트 4) ({s})', (71.3 if i == 0 else 78.3)+2*11.2+10, bx, bz+8, 'cad/body 슬라이서 (안장, 블록) + 볼트 10', 'slice')
    return I
def solve(p, q, pt, tg, name, cs, T=.16, fpk=1., snag=None, mub=.15):
    import layout as X, legs
    o = axleg.fall(q, pt, cs, T=T, fpk=fpk, mub=mub, fb=snag); best = {}; J = {}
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
    F = o['F']; Fh = np.hypot(F[...,0], F[...,1]); c = o['crush']; mx = o['stroke']
    # 다리 자체: 발 힘 x 팔 (순간마다). 안장 볼트 = 가로관 둘레 앞뒤 모멘트 + 좌우 모멘트 - 누르는 힘
    Mt = Me = Mb = Mf = Sc = 0; L = p['screw']['pitch']+p['screw']['toe']; Hh = 0
    for i in (0, 1):
        My = Mx = Nz = 0; bc = np.array([q['bar_x'][i], 0, q['bar_z'][i]])
        for k in (2*i, 2*i+1):
            s = 1 if k%2 == 0 else -1; ft = np.array(q['foot'][i])*[1, s, 1]; d = o['d'][:,:,k]; f = F[:,:,k]; top = np.array([q['bar_x'][i], s*q['bar_y'], q['bar_z'][i]]); dn = o['ax'][k]; Mt, Me = [max(m0, float(np.linalg.norm(np.cross((ft-top+dn*l0)/1e3+d, f), axis=2).max())) for m0, l0 in ((Mt, q['grip']), (Me, q['bend']))]; inn = np.array([q['bar_x'][i], s*50., q['bar_z'][i]]); Mb = max(Mb, float(np.linalg.norm(np.cross((ft-inn)/1e3+d, f)[:,:,[0, 2]], axis=2).max())); fp = f-(f@o['ax'][k])[:,:,None]*o['ax'][k]; Mf = max(Mf, float((np.linalg.norm(fp, axis=2)*(q['ext']-np.clip(o['s'][:,:,k], 0, 60))/1e3).max()))
            m = np.cross((ft-bc)/1e3+d, f); My = My+m[:,:,1]; Mx = Mx+m[:,:,0]; Nz = Nz+f[:,:,2]
        Sc = max(Sc, float((np.abs(My)*1e3/(2*L)+np.abs(Mx)*1e3/(2*82)-Nz/4).max())); Hh = max(Hh, float(np.abs(F[:,:,2*i,0]+F[:,:,2*i+1,0]).max()))
    fr = {n: dict(sf=v[0], Nm=v[1]) for n, v in best.items()}; w = min(fr, key=lambda n: fr[n]['sf'])
    return o, dict(case=name, n=len(cs), g=round(float((np.linalg.norm(o['A'], axis=2).max(0)/9.81).max()), 1), foot_N=round(float(F[...,2].max())), foot_h_N=round(float(Fh.max())), hoop_x_N=round(Hh), screw_N=round(Sc), stroke=round(float(mx.max()), 1), crushed=round(float(c.max()), 1), n_crushed=int((c.max(1) > .05).sum()), frame_sf=fr[w]['sf'], frame_part=w, frame=fr, prop_mm=round(float(o['clr'][:,0].min())), tail_mm=round(float(o['clr'][:,1].min())), belly_mm=round(float(o['clr'][:,8:].min())), leg_Nm=round(Mt, 1), elbow_Nm=round(Me, 1), bar_Nm=round(Mb, 1), rod_Nm=round(Mf, 1), touch=int(np.isfinite(o['hit']).sum()), J=J)
mus = (0., .4, .6)
def grid(v, tilts=T3, mus=mus, ks=(.9, 1., 1.1), V=1.): return [dict(c, v=v) for c in [dict(pitch=a, roll=b, mu=m, vx=x*V, vy=y*V, ks=k) for a, b in tilts for m in mus for x, y in ([(0, 0)] if m == 0 else [(-1, 0), (1, 0), (0, -1), (0, 1)]) for k in ks]]
def slide(p, q, pt, v=1., T=1.2):
    TI = [(0., 0.), (3., 0.), (-3., 0.), (0., 3.), (3., 3.), (-3., 3.)]; VX = [s*u for s in (-1, 1) for u in (.5, 1., 1.5, 2., 2.5, 3.)]; lim = {}
    for ax in ('vx', 'vy'):
        cs = [{'pitch': a, 'roll': b, 'mu': m, ax: u, 'v': v} for m in (.4, .6) for a, b in TI for u in VX]; o = axleg.fall(q, pt, cs, T=T, dt=6e-5, every=40, mub=.1); hit = np.isfinite(o['hit'])
        for sg, nm in ((-1, 'neg'), (1, 'pos')):
            L = 0.
            for u in (.5, 1., 1.5, 2., 2.5, 3.):
                b = [j for j, c in enumerate(cs) if c[ax] == sg*u and hit[j]]
                if b: lim[ax+nm+'_next'] = dict(ms=u, n=len(b), of=12, where=sorted({glass.CN[o['hw'][j]] for j in b})); break
                L = u
            lim[ax+nm] = L
        if ax == 'vx':      # 뒤로 미끄러질 때 꼬리 스키드가 땅에 닿는 빠르기와 힘: 닿는 자리의 몫 질량, 봉 (Ø6 둘) 과 꼬리관 휨을 이은 스프링
            I_, M_, c_ = o['I'][1,1], o['M'], o['c']; me = 1/(1/M_+(.985-c_[0])**2/I_); k_ = 1/(1/(2*3*70e3*63.6/56**3)+1/(3*70e3*7740/640**3))*1e3; T_ = {}
            for u in (.5, 1.):
                vt = [float((o['zt'][j0-2,j]-o['zt'][j0,j])/2/o['dt']) for j, c in enumerate(cs) if abs(c['vx']) == u and hit[j] and o['hw'][j] == 1 for j0 in [int(o['hit'][j]/o['dt'])]]; T_[str(u)] = dict(n=len(vt), of=24, ms=round(max(vt), 2) if vt else 0., N=round(max(vt)*np.sqrt(k_*me)) if vt else 0)
            lim['skid'] = dict(T_, m_eff=round(me, 2), k_N_mm=round(k_/1e3, 1))
    return lim
def worst(p, q, pt, tg, name, cs, basis):      # 부싱 마찰 0.05 와 0.15, 토막 힘 ±20 % 를 모두 풀고 나쁜 값만
    S = p['screw']; snag = 1.2*2*S['N']*(S['pitch']+S['toe'])/(q['bar_z'][0]-q['foot'][0][2]) if basis == 'snag' else None; rs = []
    for mub, fpk in (((.05, .8), (.15, .8), (.15, 1.2)) if basis != 'snag' else ((.15, 1.2),)): rs.append(solve(p, q, pt, tg, name, cs, fpk=fpk, snag=snag, mub=mub)[1])
    r = dict(rs[0]); [r.update({k: max(a[k] for a in rs)}) for k in ('g', 'foot_N', 'foot_h_N', 'hoop_x_N', 'screw_N', 'stroke', 'crushed', 'n_crushed', 'leg_Nm', 'elbow_Nm', 'bar_Nm', 'rod_Nm', 'touch')]; [r.update({k: min(a[k] for a in rs)}) for k in ('prop_mm', 'tail_mm', 'belly_mm')]; r['J'] = {k: round(max(a['J'][k] for a in rs), 1) for k in rs[0]['J']}
    r['frame'] = {n: min((a['frame'][n] for a in rs), key=lambda v: v['sf']) for n in rs[0]['frame']}; w = min(r['frame'], key=lambda n: r['frame'][n]['sf']); r.update(frame_sf=r['frame'][w]['sf'], frame_part=w, basis=basis, n=len(cs)*len(rs)); print({k: v for k, v in r.items() if k != 'frame'}, flush=True); return r
def leg_sf(p, q, C):
    J, B = C[0], C[1]; S = p['screw']; L_ = []; (b, bi), (d, di), (r, ri) = q['bar'], q['leg'], q['rod']; E = q['elbow']; g = q['grip']-q['bend']/2
    for n, k, Z, s, need in ((f'가로관 Ø{b:.0f}/{bi:.0f} (안장 끝)', 'bar_Nm', Zt(b, bi), 200, 2.), (f'다리관 Ø{d:.0f}/{di:.0f} (꺾쇠 끝)', 'leg_Nm', Zt(d, di), 200, 2.), (f'미끄럼 봉 Ø{r:.0f}/{ri:.0f}', 'rod_Nm', Zt(r, ri), 200, 2.), (f'꺾쇠 PLA Ø{E:.0f} (관 끝나는 자리)', 'elbow_Nm', Zt(E, b), 20, 1.7), ('꺾쇠 속에서 관이 눌리는 압력', 'elbow_Nm', b*g*g/6, 45, 1.8)): L_.append(dict(part=n, load36=J[k], load72=B[k], sf=round(s*Z/J[k]/1e3, 1), sf72=round(s*Z/B[k]/1e3, 1), need=need))
    L_.append(dict(part=f"안장 볼트 {S['name']} (하나 {S['N']:.0f} N 가정, -20 % 로 셈)", load36=J['screw_N'], load72=B['screw_N'], unit='N', sf=round(.8*S['N']/J['screw_N'], 1), sf72=round(.8*S['N']/B['screw_N'], 1), need=1.5)); W = 24*20**2/6
    L_.append(dict(part='안장 받침 PLA (볼트에서 관까지 휨, 24×20)', load36=J['screw_N'], load72=B['screw_N'], unit='N', sf=round(20*W/(J['screw_N']*22), 1), sf72=round(20*W/(B['screw_N']*22), 1), need=1.7)); F = lambda k: k['screw_N']*S['pitch']/56
    L_.append(dict(part='안장 블록 → 옆판 M3×20 (옆판 구멍 눌림)', load36=round(F(J)), load72=round(F(B)), unit='N', sf=round(200*3.4*p['keel']['t']/F(J), 1), sf72=round(200*3.4*p['keel']['t']/F(B), 1), need=2.)); L_.append(dict(part='안장 블록 → 옆판 M3×20 (PLA 눌림, 3×17)', load36=round(F(J)), load72=round(F(B)), unit='N', sf=round(45*51/F(J), 1), sf72=round(45*51/F(B), 1), need=1.8))
    L_.append(dict(part='발 속 PLA 통이 안 찌그러짐 (통 힘 -20 %)', load36=round(q['pre']+q['k']*min(J['stroke'], q['stroke'])), unit='N', sf=round(q['fp']*.8/(q['pre']+q['k']*min(J['stroke'], q['stroke'])), 1), sf72=None, need=1.)); return L_
def run(p, pt, tg, quick=False):
    q = p['hoop']; C = [worst(p, q, pt, tg, '3.6 km/h, 3도까지', grid(1.), 'proposal'), worst(p, q, pt, tg, '7.2 km/h, 3도까지 (부서짐)', grid(2.), 'break')]; out = dict(cases=C, legs=leg_sf(p, q, C), joint_loads={'3.6': C[0]['J'], '7.2': C[1]['J']}); [print(a) for a in out['legs']]
    if quick: return out
    C.append(worst(p, q, pt, tg, '3.6 km/h, 5도 앞뒤+옆 (참고)', grid(1., T5), 'ref')); C.append(worst(p, q, pt, tg, '5.4 km/h, 3도까지 (참고)', grid(1.5), 'ref')); sn = lambda k: [10. if i == k else .4 for i in range(4)]; C.append(worst(p, q, pt, tg, '발 하나가 걸림 1~2 m/s (안장 볼트가 끊김, 참고)', [dict(mu=sn(k), vx=a*v, vy=b*v, v=1.) for k in range(4) for a, b in ((1, 0), (-1, 0), (0, 1), (0, -1)) for v in (1., 2.)], 'snag')); sw = []
    for v in (1., 1.1, 1.2, 1.3, 1.4, 1.6, 1.8, 2., 2.2):
        r0 = [solve(p, q, pt, tg, '', grid(v, ks=(1.,), mus=(0., .4)), fpk=f, mub=.1)[1] for f in (.8, 1., 1.2)]; sw.append(dict(ms=v, kmh=round(v*3.6, 1), crushed=[a['crushed'] for a in r0], frame_sf=[a['frame_sf'] for a in r0], prop=[a['prop_mm'] for a in r0], g=[a['g'] for a in r0]))
    lv = [dict(ms=float(v), crushed=solve(p, q, pt, tg, '', [dict(v=v)], fpk=1.)[1]['crushed']) for v in np.arange(1., 2.01, .1).round(1)]; lim = slide(p, q, pt); print(lim, flush=True)
    o = axleg.fall(q, pt, [dict(v=1.), dict(v=1., pitch=3., roll=3.)], T=.15, lossless=True, zeta=0.); e = o['E']; o2 = axleg.fall(q, pt, [dict(v=1., mu=.2, vx=-2.), dict(v=1., mu=.4, vy=2.)], T=.15); imp = []
    for j, m in enumerate((.2, .4)): sl = o2['vh'][:,j] > .05; imp.append(round(float(o2['fr'][:,j][sl].sum()/(m*o2['N'][:,j][sl].sum())), 3))
    fric = [dict(mub=m, **{k: v for k, v in solve(p, q, pt, tg, '', grid(1., ks=(1.,)), mub=m)[1].items() if k in ('g', 'frame_sf', 'frame_part', 'screw_N', 'stroke', 'crushed')}) for m in (0., .05, .1, .15, .2, .25)]; print(fric, flush=True)
    chk = dict(energy_err_pct=round(float(np.abs(e/e[0]-1).max()*100), 2), friction_ratio=imp)
    out.update(friction=fric, sweep=sw, first_ms=next((a['ms'] for a in sw if max(a['crushed']) > 0), None), level=lv, level_first_kmh=round(3.6*next((a['ms'] for a in lv if a['crushed'] > 0), 9), 1), slide=lim, check=chk, spring=spring(q), note='착지 기준 3.6 km/h 는 제안 (사용자에게 알림, 확인은 안 받음)'); return out
