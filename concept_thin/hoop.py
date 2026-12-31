"""ㄷ자 카본 다리 착지 계산. layout.py 가 부름 (hoop.run). 앞뒤 두 개의 ⊓: 배 밑 가로관 (카본 + 속 알루미늄관) + 꺾쇠 2 + 다리관 2 + 미끄럼 봉 + 발. 스프링은 다리관 속, 꺾쇠와 봉 위 끝 사이 (10판). 더 세게 닿으면 발 속의 PLA 통이 먼저 찌그러짐. 힘은 다리 축을 따라, 부싱 마찰은 옆힘 반력에 비례 (axleg.py).
착지 기준 3.6 km/h 는 제안이다 (사용자에게 알렸고 확인은 안 받음). 손 계산급: 단단한 몸 + 발 질량 + 발마다 스프링·토막 힘식, 마찰은 발 속도 반대쪽 (glass.fall 을 그대로 씀)."""
import json, numpy as np, geom as G, glass, axleg
RHO_C, RHO = 1.55e-3, 1.24e-3; tube = lambda D, d, L: np.pi/4*(D*D-d*d)*L*RHO_C; Zt = lambda D, d=0: np.pi/32*(D**4-d**4)/D
TAU, SB, AL_Y, RHO_AL = 40., 200., 170., 2.7e-3      # 가로관: 층 구성을 모르는 카본관의 비틀림 전단·휨 허용 (MPa, 가정). 속 알루미늄관 항복 6063-T6 170 (EN 755-2, 표를 직접 못 봄. 6061-T6 은 240)
CAR = [(Eo, Go) for Eo in (54., 70., 110.) for Go in (3.5, 5., 8.)]      # 겉 카본관의 강성을 모르므로 이 범위에서 가장 나쁜 몫
def bar_use(q, b2, t2):      # 겉 카본관 + 속 알루미늄관이 강성대로 나눠 받음 -> (카본, 알루미늄) 쓰임
    I_ = lambda D, d: np.pi/64*(D**4-d**4); (B, b), (V, v) = q['bar'], q['bar_in'][:2]; I0, I1 = I_(B, b), I_(V, v); c = a = 0
    for Eo, Go in CAR: EI = Eo*I0+70*I1; GJ = 2*(Go*I0+26*I1); c = np.maximum(c, np.hypot(b2*1e3*Eo*B/2/EI/SB, t2*1e3*Go*B/2/GJ/TAU)); a = np.maximum(a, np.sqrt((b2*1e3*70*V/2/EI)**2+3*(t2*1e3*26*V/2/GJ)**2)/AL_Y)
    return c, a
T3 = [(a, b) for a in (0., 3., -3.) for b in (0., 3.)]; T5 = [(a, b) for a in (5., -5.) for b in (5., -5.)]      # 옆으로 기움은 대칭이라 한쪽만, 옆 미끄럼은 양쪽
def leg_len(q, i): return float(np.linalg.norm([q['foot'][i][0]-q['bar_x'][i], q['foot'][i][1]-q['bar_y'], q['foot'][i][2]-q['bar_z'][i]]))
def spring(q):      # 다리관 (속 Ø18) 안, 꺾쇠 바닥과 봉 위 끝 사이의 압축 스프링. 양 끝 붙여 갈아 냄 (감은 수 = 일하는 수 + 2). 응력은 끝 (stroke) 까지 눌렸을 때, 굽은 선 보정 넣음. 한계 = 0.6 x 당김 세기 2211/d^0.145 (피아노선, 만들 때 다 붙게 미리 눌러 길이를 잡은 것 = 프리세팅. 안 하면 0.45)
    d, OD = q['wire'], q['spring_OD']; D = OD-d; C = D/d; K = (4*C-1)/(4*C-4)+.615/C; n = 79000*d**4/(8*D**3*q['k']); F = q['pre']+q['k']*q['stroke']; sol = (n+1.5)*d; fit = sol+q['spring_gap']+q['stroke']
    return dict(d=d, OD=OD, D=round(D, 1), n=round(n, 1), n_total=round(n+2, 1), solid=round(sol, 1), free=round(fit+q['pre']/q['k'], 1), fitted=round(fit, 1), pitch=round((fit+q['pre']/q['k']-1.5*d)/n, 2), pre_N=q['pre'], N=round(F), MPa=round(8*F*D*K/(np.pi*d**3)), solid_MPa=round(8*(F+q['k']*q['spring_gap'])*D*K/(np.pi*d**3)), limit_MPa=round(.6*2211/d**.145), limit_noset_MPa=round(.45*2211/d**.145), g=round((n+2)*np.pi*D*np.pi/4*d*d*7.85e-3, 1))
def dims(q, i):      # 다리 축을 따라 (s = 꺾인 점에서, h = 땅에서) 자리
    L = leg_len(q, i); sp = spring(q); e = L-q['tube_h']; rt = q['leg0']+sp['fitted']; rb = L-q['foot_h']
    return dict(L=round(L, 1), leg_tube=[q['leg0'], round(e, 1)], leg_L=round(e-q['leg0'], 1), ring=[round(rt, 1), round(rt+11.5, 1)], rod=[round(rt+1.5, 1), round(rb, 1)], rod_L=round(rb-rt-1.5, 1), stop=[round(e-12-27.6, 1), round(e-12-1.6, 1)], overlap=round(e-rt, 1), lap_eff=round(e-rt-5, 1), tube_end_h=q['tube_h'], lip_h=q['tube_h']-2)
def leg_items(q):
    I = []; a = lambda n, m, x, z, src, k='est': I.append(dict(n=n, m=round(float(m), 1), x=round(float(x), 1), z=round(float(z), 1), src=src, kind=k, grp='다리')); (B, b), (D, d), (R, r_), (V, v, v0, v1) = q['bar'], q['leg'], q['rod'], q['bar_in']
    for i, s in enumerate('앞뒤'):
        bx, bz, (fx, fy, fz) = q['bar_x'][i], q['bar_z'][i], q['foot'][i]; A = dims(q, i); u = (np.array([fx, fz])-[bx, bz])/A['L']; P = lambda s_: (bx+u[0]*s_, bz+u[1]*s_); sp = spring(q); Lb = 2*q['bar_end']
        a(f'ㄷ자 가로관 Ø{B:.0f}/{b:.0f} × {Lb:.0f} ({s})', tube(B, b, Lb), bx, bz, '계산', 'calc'); a(f'ㄷ자 가로관 속 알루미늄관 Ø18×2 (겉을 {V:g} 로) × {2*v1:.0f} ({s})', np.pi/4*(V*V-v*v)*2*v1*RHO_AL+3, bx, bz, '계산 + 접착 3', 'calc'); a(f'ㄷ자 꺾쇠 ×2 ({s})', 2*q['elbow_g'], bx, bz-5, 'cad/body 슬라이서', 'slice')
        m = sum(A['leg_tube'])/2; a(f"ㄷ자 다리관 Ø{D:.0f}/{d:.0f} × {A['leg_L']:.0f} ×2 ({s})", 2*tube(D, d, A['leg_L']), *P(m), '계산', 'calc'); a(f"ㄷ자 미끄럼 봉 Ø{R:.0f}/{r_:.0f} × {A['rod_L']:.0f} ×2 ({s})", 2*tube(R, r_, A['rod_L']), *P(sum(A['rod'])/2), '계산', 'calc')
        a(f'ㄷ자 스프링 ×2 ({s})', 2*sp['g'], *P(q['leg0']+sp['fitted']/2), '계산 (피아노선)', 'calc'); a(f'ㄷ자 부싱 JSM-1618-12, POM 고리, 멈춤 고리, 끝 덮개 ×2 ({s})', 2*10.1, *P(A['leg_tube'][1]-20), '계산 (작은 부품을 더함)', 'calc'); a(f'ㄷ자 발 (찌그러지는 PLA 통 + 단단한 둥근 끝) ×2 ({s})', 2*(5.35+1.3+4.), fx, fz+14, 'PLA 5.35 (cad/body 슬라이서), 속 봉 1.3, PTFE 나사 글라이드 4 (추정)')
        a(f'ㄷ자 안장 (배 밑 덮개와 한 덩어리) ({s})', (71.1, 96.5)[i], bx, bz+8, 'cad/body 슬라이서 (12-31, dee80f1)', 'slice'); a(f'안장 볼트 나일론 M4×16 4, L 발 M3 나사와 너트 ({s})', (8.1, 5.6)[i], (70., 287.)[i], bz+16, '수 (cad/body) x 낱개 무게 어림: 앞 M3×8 4·×6 2·너트 6, 뒤 접시 ×10 2·×16 2·너트 4', 'est')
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
                for n, v in X.parts_load({n: m[:,j] for n, m in MM.items()}, p, side=side).items():
                    a = v.get('sf', v.get('sf_시험하중_27Nm'))
                    if a is not None and (n not in best or a < best[n][0]): best[n] = (a, v['Nm'], j)
    for n, x, f in secs:
        M = legs.plate(p, o, tg, x, pt); M = np.maximum(np.abs(M).max(0), np.abs(glass.sdof(M, C['앞 스파 y 25']['fr'], o['dt'])).max(0)); j = int(M.argmax()); best[n] = (round(float(200/f(M[j]*1e3)), 2), round(float(M[j]), 1), j)
    F = o['F']; Fh = np.hypot(F[...,0], F[...,1]); c = o['crush']; mx = o['stroke']
    # 다리 자체: 발 힘 x 팔 (순간마다). 안장 볼트 = 볼트 네 개의 가운데 (배 겉면 높이) 둘레의 앞뒤 모멘트 (부호 그대로) 와 좌우 모멘트 - 누르는 힘. 안장이 단단하다고 봄. 입체 풀이와 견주면 34 +8, 106 +6, 246 +17 % (땅 0.4). 328 은 안장이 뒤 볼트 앞에서 지레처럼 눌려 1.72 를 곱함 (땅 0.4 와 0.6 가운데 큰 비)
    Mt = Me = Mb = Mf = Tb = Cb = Ab = 0; Bn = {}; Hh = 0; BO = q['bolts']
    for i in (0, 1):
        My = Mx = Nz = 0; xb = BO['x'][i]; bc = np.array([sum(xb)/2, 0, BO['belly_z'][i]])      # 볼트 네 개의 가운데, 배 겉면 높이
        for k in (2*i, 2*i+1):
            s = 1 if k%2 == 0 else -1; ft = np.array(q['foot'][i])*[1, s, 1]; d = o['d'][:,:,k]; f = F[:,:,k]; top = np.array([q['bar_x'][i], s*q['bar_y'], q['bar_z'][i]]); dn = o['ax'][k]; Mt, Me = [max(m0, float(np.linalg.norm(np.cross((ft-top+dn*l0)/1e3+d, f), axis=2).max())) for m0, l0 in ((Mt, q['grip']), (Me, q['leg0']))]; inn = np.array([q['bar_x'][i], s*50., q['bar_z'][i]]); cb = np.cross((ft-inn)/1e3+d, f); b2 = np.linalg.norm(cb[:,:,[0, 2]], axis=2); t2 = np.abs(cb[:,:,1]); Mb = max(Mb, float(b2.max())); Tb = max(Tb, float(t2.max())); uc, ua = bar_use(q, b2, t2); Cb = max(Cb, float(uc.max())); Ab = max(Ab, float(ua.max())); fp = f-(f@o['ax'][k])[:,:,None]*o['ax'][k]; Mf = max(Mf, float((np.linalg.norm(fp, axis=2)*(np.broadcast_to(q['ext'], 4)[k]-np.clip(o['s'][:,:,k], 0, 60))/1e3).max()))
            m = np.cross((ft-bc)/1e3+d, f); My = My+m[:,:,1]; Mx = Mx+m[:,:,0]; Nz = Nz+f[:,:,2]
        Bn.update({f'{x:g}': max(0., float((sx*My*1e3/(2*(xb[1]-xb[0]))+np.abs(Mx)*1e3/(4*BO['y'])-Nz/4).max()))*BO['k'][f'{x:g}'] for x, sx in zip(xb, (-1, 1))}); Hh = max(Hh, float(np.abs(F[:,:,2*i,0]+F[:,:,2*i+1,0]).max()))
    fr = {n: dict(sf=v[0], Nm=v[1]) for n, v in best.items()}; w = min(fr, key=lambda n: fr[n]['sf'])
    return o, dict(case=name, n=len(cs), g=round(float((np.linalg.norm(o['A'], axis=2).max(0)/9.81).max()), 1), foot_N=round(float(F[...,2].max())), foot_h_N=round(float(Fh.max())), hoop_x_N=round(Hh), screw_N=round(max(Bn.values())), bolt_N={k: round(v) for k, v in Bn.items()}, stroke=round(float(mx.max()), 1), crushed=round(float(c.max()), 1), n_crushed=int((c.max(1) > .05).sum()), frame_sf=fr[w]['sf'], frame_part=w, frame=fr, prop_mm=round(float(o['clr'][:,0].min())), tail_mm=round(float(o['clr'][:,1].min())), belly_mm=round(float(o['clr'][:,8:].min())), leg_Nm=round(Mt, 1), elbow_Nm=round(Me, 1), bar_Nm=round(Mb, 1), rod_Nm=round(Mf, 1), bar_T_Nm=round(Tb, 1), bar_use=round(Cb, 3), bar_al=round(Ab, 3), touch=int(np.isfinite(o['hit']).sum()), J=J)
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
        if ax == 'vx':      # 뒤로 미끄러질 때 꼬리 스키드가 땅에 닿는 빠르기와 힘: 닿는 자리의 몫 질량, 스키드 관 (Ø10/8 하나) 과 꼬리관 휨을 이은 스프링
            I_, M_, c_ = o['I'][1,1], o['M'], o['c']; me = 1/(1/M_+(.985-c_[0])**2/I_); k_ = 1/(1/(3*70e3*290/46**3)+1/(3*70e3*7740/640**3))*1e3; T_ = {}
            for u in (.5, 1.):
                vt = [float((o['zt'][j0-2,j]-o['zt'][j0,j])/2/o['dt']) for j, c in enumerate(cs) if abs(c['vx']) == u and hit[j] and o['hw'][j] == 1 for j0 in [int(o['hit'][j]/o['dt'])]]; T_[str(u)] = dict(n=len(vt), of=24, ms=round(max(vt), 2) if vt else 0., N=round(max(vt)*np.sqrt(k_*me)) if vt else 0)
            lim['skid'] = dict(T_, m_eff=round(me, 2), k_N_mm=round(k_/1e3, 1))
    return lim
def worst(p, q, pt, tg, name, cs, basis):      # 부싱 마찰 0.05 와 0.15, 토막 힘 ±20 % 를 모두 풀고 나쁜 값만
    S = p['screw']; snag = 1.2*2*S['N']*(q['bolts']['x'][1][1]-q['bolts']['x'][1][0])/(q['bar_z'][0]-q['foot'][0][2]) if basis == 'snag' else None; rs = []
    for mub, fpk in (((.05, .8), (.15, .8), (.15, 1.2)) if basis != 'snag' else ((.15, 1.2),)): rs.append(solve(p, q, pt, tg, name, cs, fpk=fpk, snag=snag, mub=mub)[1])
    r = dict(rs[0]); [r.update({k: max(a[k] for a in rs)}) for k in ('g', 'foot_N', 'foot_h_N', 'hoop_x_N', 'screw_N', 'stroke', 'crushed', 'n_crushed', 'leg_Nm', 'elbow_Nm', 'bar_Nm', 'rod_Nm', 'bar_T_Nm', 'bar_use', 'bar_al', 'touch')]; [r.update({k: min(a[k] for a in rs)}) for k in ('prop_mm', 'tail_mm', 'belly_mm')]; r['bolt_N'] = {k: max(a['bolt_N'][k] for a in rs) for k in rs[0]['bolt_N']}; r['J'] = {k: round(max(a['J'][k] for a in rs), 1) for k in rs[0]['J']}
    r['frame'] = {n: min((a['frame'][n] for a in rs), key=lambda v: v['sf']) for n in rs[0]['frame']}; w = min(r['frame'], key=lambda n: r['frame'][n]['sf']); r.update(frame_sf=r['frame'][w]['sf'], frame_part=w, basis=basis, n=len(cs)*len(rs)); print({k: v for k, v in r.items() if k != 'frame'}, flush=True); return r
def leg_sf(p, q, C):
    J, B = C[0], C[1]; S = p['screw']; L_ = []; (b, bi), (d, di), (r, ri) = q['bar'], q['leg'], q['rod']; E = q['elbow']; g = q['grip']-q['leg0']; LG = q['bar_end']-q['elbow_y0']; f1 = lambda v: round(float(v), 2 if v < 3 else 1)
    a = lambda n, k, s, need, unit=None: L_.append(dict(part=n, load36=J[k], load72=B[k], sf=f1(s/J[k]), sf72=f1(s/B[k]), need=need, **(dict(unit=unit) if unit else {})))
    gl = lambda k: (1.25*2*np.pi*(q['bar_in'][0]/2)**2*LG+TAU*2*Zt(b, bi))/1e3/k['bar_T_Nm']
    for n, k in (('겉 카본', 'bar_use'), ('속 알루미늄 (6063-T6 항복)', 'bar_al')): L_.append(dict(part=f"가로관 카본 Ø{b:.0f}/{bi:.0f} + 알루미늄 Ø18×2: {n}, 휨과 비틀림 (안장 끝)", load36=J['bar_Nm'], load72=B['bar_Nm'], T36=J['bar_T_Nm'], T72=B['bar_T_Nm'], sf=f1(1/J[k]), sf72=f1(1/B[k]), need=2.))
    L_.append(dict(part=f'가로관 속관 접착, 비틀림 넘김 (꺾쇠 자리 {LG:.0f}, 겉 관 몫 더함)', load36=J['bar_T_Nm'], load72=B['bar_T_Nm'], sf=f1(gl(J)), sf72=f1(gl(B)), need=2.))
    a(f'꺾쇠 ↔ 가로관 접착, 비틀림 (물림 {LG:.0f})', 'bar_T_Nm', 1.25*2*np.pi*(b/2)**2*LG/1e3, 2.); a('꺾쇠 PLA 소매 Ø28 비틀림 (절반은 이미 관으로 넘어감)', 'bar_T_Nm', 2*11.4*np.pi/16*(28**4-20.3**4)/28/1e3, 1.7)
    a(f'다리관 Ø{d:.0f}/{di:.0f} (꺾쇠 끝)', 'leg_Nm', 200*Zt(d, di)/1e3, 2.); a(f'미끄럼 봉 Ø{r:.0f}/{ri:.0f}', 'rod_Nm', 200*Zt(r, ri)/1e3, 2.); a(f'꺾쇠 PLA Ø{E:.0f} (다리관이 들어가는 자리)', 'elbow_Nm', 20*Zt(E, d+.3)/1e3, 1.7); a('꺾쇠 속에서 다리관이 눌리는 압력', 'elbow_Nm', 45*d*g*g/6/1e3, 1.8)
    fe = max(q['bolts']['fe'].values()); L_.append(dict(part=f"안장 볼트 {S['name']} (하나 {S['N']:.0f} N 가정, -20 % 로 셈. 판정 조건 = 부싱 0.15, 땅 0.4, 3도. cad/body 입체 풀이)", load36=round(fe), unit='N', sf=f1(.8*S['N']/fe), sf72=None, need=1.5)); L_.append(dict(part='안장 PLA (cad/body 입체 풀이, 같은 조건, 2 mm 평균 가운데 가장 낮은 것)', load36=round(fe), unit='N', sf=2.62, sf72=None, need=1.7))      # fe = cad/body/leg_twist/results.json (12-31)
    for n, c, need in ((f"안장 볼트, 땅 마찰 0.6 까지 (손 식, 기록만. 입체 풀이는 291 N)", .8*S['N'], 1.5), ('L 발 → 옆판 M3 하나 (옆판 구멍 눌림, 땅 마찰 0.6 까지)', 200*3.4*p['keel']['t'], 2.)): L_.append(dict(part=n, load36=round(J['screw_N']), load72=round(B['screw_N']), unit='N', sf=f1(c/J['screw_N']), sf72=f1(c/B['screw_N']), need=need))
    c = q['pre']+q['k']*min(J['stroke'], q['stroke']); L_.append(dict(part='발 속 PLA 통이 안 찌그러짐 (통 힘 -20 %)', load36=round(c), unit='N', sf=f1(q['fp']*.8/c), sf72=None, need=1.)); [v.update(ok=bool(v['sf'] >= v['need'])) for v in L_]; return L_
def matrix(p, q, pt, tg):      # 부싱 마찰 x 땅 마찰: 어디서 목표 아래로 내려가나 (3.6 km/h, 스프링 ±10 %)
    T = []
    for mub in (.1, .15, .25):
        for mu in (.3, .4, .5, .6):
            r = solve(p, q, pt, tg, '', grid(1., mus=(mu,)), fpk=.8, mub=mub)[1]; bad = [dict(part=v['part'], sf=v['sf'], need=v['need']) for v in leg_sf(p, q, [r, r]) if v['sf'] < v['need']]+[dict(part=n, sf=v['sf'], need=2. if '관절' not in n else 2.) for n, v in r['frame'].items() if v['sf'] < 2]
            T.append(dict(mub=mub, mu=mu, g=r['g'], frame_sf=r['frame_sf'], frame_part=r['frame_part'], bolt=round(.8*p['screw']['N']/r['screw_N'], 2), bar=round(1/r['bar_use'], 2), glue=next(v['sf'] for v in leg_sf(p, q, [r, r]) if '접착' in v['part']), tail_Nm=round(r['J']['tail'], 1), ok=not bad, bad=bad)); print(T[-1], flush=True)
    return T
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
    out.update(friction=fric, matrix=matrix(p, q, pt, tg), dims=[dims(q, 0), dims(q, 1)], sweep=sw, first_ms=next((a['ms'] for a in sw if max(a['crushed']) > 0), None), level=lv, level_first_kmh=round(3.6*next((a['ms'] for a in lv if a['crushed'] > 0), 9), 1), slide=lim, check=chk, spring=spring(q), note='착지 기준 3.6 km/h 는 제안 (사용자에게 알림, 확인은 안 받음)'); return out
