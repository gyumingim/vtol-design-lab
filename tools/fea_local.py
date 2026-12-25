"""구조 해석 3단계: 작은 부품 (격자 유한요소). python tools/fea_local.py [hub] [vblock] [adapter] [plug] [leg] -> results_2m/fea_local.json
힘 = fea_global 경우에서 자른 면의 합힘 (바깥쪽 무게 x 가속도 + 바깥 힘). 다리 = 발 힘 (무게 x g / 4 등), 배 밑은 누름만, 볼트는 당김만 (되풀이해서 맞춤)."""
import fea_core as C, fea_grid as Q, numpy as np, pickle, json, datetime, sys, functools, math
print = functools.partial(print, flush=True); G = pickle.load(open(C.WORK/'geom.pkl', 'rb')); D = pickle.load(open(C.WORK/'global.pkl', 'rb')); P = G['meta']; p = P['p']; GE = G['geo']; H = p['trZ']
def cut(case, pred, o):      # pred(마디 이름, 자리) 바깥쪽 전부의 합힘·점 o 둘레 모멘트
    c = D['cases'][case]; inv = {v: k for k, v in D['key'].items()}; F, M = np.zeros(3), np.zeros(3); o = np.asarray(o, float)
    for k, r, m in D['masses']:
        r = np.array(r)
        if pred(k, r): f = -m*(c['a']+np.cross(c['al'], r-c['c'])); F += f; M += np.cross(r-o, f)
    for n, r, f, m in c['L']:
        if pred(inv[n], r): F += f; M += np.cross(r-o, f)+m
    return F, M
LAY8 = 2.2; LAYT = float(__import__('os').environ.get('LAYT', .4)); AX08 = 0      # 위·아래 껍질 mm (프리셋 2겹 x 0.2), 08 은 앞뒤 (x) 로 층을 쌓음
TAG = next((' ('+a[4:]+')' for a in sys.argv if a.startswith('tag=')), '')
def save(name, h, R, extra):
    name += TAG
    f = C.ROOT/'results_2m/fea_local.json'; J = json.loads(f.read_text(encoding='utf8')) if f.exists() else {'뜻': __doc__}; J.setdefault(name, {})[f'칸 {h} mm'] = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), git=P['git'], **extra, 경우=R); f.write_text(json.dumps(C.clean(J), ensure_ascii=False, indent=1), encoding='utf8')
def page(name, g, h, SS, U, nL, si, sl):
    m = g.skin & (g.cov > .6); q = g.pts()[m].astype(np.float32); o = {}
    for k, S in SS.items(): a, b = C.measure(S if S.ndim == 2 else S[m], nL); o[k] = np.minimum(si/np.maximum(a, .05), sl/np.maximum(b, .05)).astype(np.float32)
    pickle.dump(dict(q=q, sf=o), open(C.WORK/f'local_{name}.pkl', 'wb'))
def keepu(g, name, UF, nm, L):      # 변위장과 격자를 남겨 다시 풀지 않고 다시 읽기 (12-25 독립 점검): $FEA_WORK/u_<이름><꼬리표>.pkl
    if UF: d = {k: v for k, v in g.__dict__.items() if k not in ('S', 'extra', 'rec')}; t = C.WORK/f'u_{name}{TAG.strip()}.tmp'; pickle.dump(dict(grid=d, U=np.concatenate(UF), names=nm[:sum(map(len, UF))], L=L), open(t, 'wb')); t.replace(t.with_suffix('.pkl'))
def show(k, r): print('  ', k, {a: (b['MPa'], b['안전율'], b['자리'], b['한점꼭대기MPa']) for a, b in r.items() if isinstance(b, dict) and 'MPa' in b})
CASES = list(D['cases'])
def hub(h):
    import manifold3d as m3; B = P['hub']; Y, BZ, X, Z = p['boomY'], p['boomZ'], p['sparX'], p['sparZ']; V, F = GE['hub']; m = m3.Manifold(m3.Mesh(V.astype(np.float32), F.astype(np.uint32))); scr = [m3.Manifold.cylinder(BZ+9-(B['seat']-1), 1.8, 1.8, 48).translate([x, B['sy'], B['seat']-1]) for x in B['screws']]; q = m3.Manifold.batch_boolean([m, *scr], m3.OpType.Add).to_mesh(); V, F = np.asarray(q.vert_properties)[:, :3].astype(float), np.asarray(q.tri_verts); dS = lambda x: np.min([np.hypot(x[..., 0]-s, x[..., 1]-B['sy']) for s in B['screws']], 0); zin = lambda x: (x[..., 2] > B['seat']-1) & (x[..., 2] < BZ+9)
    g = Q.Grid(V, F, h=h, walls=99, solid=lambda x: np.ones(len(x), bool), emod=lambda x, e, c: np.where((dS(x) < 1.8) & zin(x), 200e3*c, e), name='허브'); r = np.hypot(g.P[:, 0]-X, g.P[:, 2]-Z); d = np.stack([g.P[:, 0]-X, 0*r, g.P[:, 2]-Z], 1)/r[:, None]; k = (np.abs(r-10.2) < .3) & ((d*g.N).sum(1) < -.7); g.spring(g.P[k], 300*g.W[k], d[k]); g.spring(g.P[k], .5*g.W[k]); top = (g.N[:, 2] > .95) & (g.P[:, 2] > BZ+16); g.spring(g.P[top], 3*g.W[top]); g.solve_setup(); FF, L = [], {}
    for c in CASES:
        f = 0; L[c] = {}
        for nm, x0, x1, xm, sg in (('앞', B['x0'], B['xa'], B['x0'], -1), ('뒤', B['xb'], B['x1'], B['x1'], 1)):
            cm = np.array([(x0+x1)/2, Y, BZ]); F_, M_ = cut(c, lambda k, r: k[0] == 'b' and k[1] == 1 and (r[0]-xm)*sg > 0, cm); a, _ = g.bore(0, (Y, BZ), 12.65, x0, x1, F_, M_, tol=.5); f = f+a; Mm = M_+np.cross(cm-[xm, Y, BZ], F_); L[c][nm] = dict(힘N=F_.round(1).tolist(), 입구굽힘Nm=round(float(np.hypot(Mm[1], Mm[2]))/1e3, 2), 비틀림Nm=round(float(M_[0])/1e3, 2))
        FF.append(f)
    SN = pickle.load(open(C.WORK/'snap.pkl', 'rb'))['O'] if (C.WORK/'snap.pkl').exists() else {}; names = CASES+list(SN)
    for c, o in SN.items():      # 순간 하중 (snap_land): 붐이 허브 입구를 미는 힘
        f = 0; L[c] = {}
        for nm, x0, x1, xm, k_ in (('앞', B['x0'], B['xa'], B['x0'], 131), ('뒤', B['xb'], B['x1'], B['x1'], 315)): cm = np.array([(x0+x1)/2, Y, BZ]); F_, M0 = o['허브'][k_]; a, _ = g.bore(0, (Y, BZ), 12.65, x0, x1, F_, M0+np.cross(np.array([xm, Y, BZ])-cm, F_), tol=.5); f = f+a; L[c][nm] = dict(힘N=F_.round(1).tolist(), 입구굽힘Nm=round(float(np.hypot(M0[1], M0[2]))/1e3, 2), 비틀림Nm=round(float(M0[0])/1e3, 2))
        FF.append(f)
    U = g.solve(np.array(FF)); keepu(g, 'hub', [np.asarray(U)], names, L); R = {}; SS = {}; ex = lambda x: (dS(x) < 4.5) | (np.hypot(x[:, 0]-X, x[:, 2]-Z) < 11.2)
    m_ = g.skin & (g.cov > .6)
    for c, u in zip(names, U): S = g.stress(u); h >= 2 and SS.__setitem__(c, S[m_].astype(np.float32)); R[c] = dict(하중=L[c], **Q.hot(g, S, (0, 1, 0), ex), 겉면=__import__('fea_surf').hot(g, u, (0, 1, 0), ex), 처짐mm=round(float(np.abs(u).max()), 3), 세워뽑으면_층사이=Q.hot(g, S, (1, 0, 0), ex)['층 사이']['안전율']); show(c, R[c]); show('   겉면', R[c]['겉면']); print('      세워', R[c]['세워뽑으면_층사이'], L[c]['앞']['입구굽힘Nm'], L[c]['뒤']['입구굽힘Nm']); ZN_ = {'나사 둘레 r 1.9~4.5': lambda x: (dS(x) > 1.9) & (dS(x) < 4.5), '스파 통 구멍 r<11.2': lambda x: (np.hypot(x[:, 0]-X, x[:, 2]-Z) < 11.2) & (dS(x) > 1.9)}; FS_ = __import__('fea_surf').field(g, u); R[c]['뺀 자리 겉면'] = {n_: __import__('fea_surf').hot(g, u, (0, 1, 0), None, z_, FS=FS_) for n_, z_ in ZN_.items()}; [show('   뺀 자리 (판정에 안 씀) '+n_, q_) for n_, q_ in R[c]['뺀 자리 겉면'].items() if q_]
    save('붐 허브', h, R, dict(재료='PLA 100 %, 층 = 붐 옆 방향')); h >= 2 and page('hub', g, h, SS, U, (0, 1, 0), C.S_IN, C.S_LAY)      # 잔 칸은 그림 자료를 안 만듦 (30 경우에 메모리 10 GB)
def vblock(h):
    VT = P['VT']; ZT = VT['ZT']; import math; gm = math.radians(VT['G']); g = Q.Grid(*GE['vblock'], h=h, walls=3, rho=.15, name='V 블록'); r = np.hypot(g.P[:, 1], g.P[:, 2]-ZT); k = (np.abs(r-11.2) < .3) & (g.P[:, 0] < VT['x1T']) & (g.P[:, 1]*g.N[:, 1]+(g.P[:, 2]-ZT)*g.N[:, 2] < 0); g.spring(g.P[k], 200*g.W[k]); g.solve_setup(); FF, L = [], {}
    for c in CASES:
        f = 0; L[c] = {}
        for s, nm in ((1, '오른쪽'), (-1, '왼쪽')):
            xr = P['rodx'][0 if s > 0 else 1]; e = np.array([0, s*math.cos(gm), math.sin(gm)]); o = np.array([xr, 0, ZT]); cm = o+e*23; F_, M_ = cut(c, lambda k, r: k[0] == 'v' and k[1] == s, cm); a, _ = g.bore(e, o, 5.2, 6, 40, F_, M_, tol=.35); Tw = M_@e; xp = P['XL']+VT['pin'][2]; op = np.array([xp, 0, ZT]); n = np.cross(e, [1., 0, 0]); q = Tw/(xp-xr)/((np.cross([1., 0, 0], n))@e); b, _ = g.bore(e, op, 2.15, 26, 40, q*n, np.zeros(3), tol=.35); d, _ = g.bore(e, o, 5.2, 6, 40, -q*n, np.zeros(3), tol=.35); f = f+a+b+d; Ms = M_+np.cross(cm-(o+e*40), F_); L[c][nm] = dict(힘N=F_.round(1).tolist(), 이음굽힘Nm=round(float(np.linalg.norm(Ms-e*(Ms@e)))/1e3, 2), 비틀림Nm=round(float(Tw)/1e3, 2), 맞춤봉N=round(float(q), 1), 합=(f.sum(0)).round(1).tolist())
        FF.append(f)
    U = g.solve(np.array(FF)); R = {}; SS = {}; ex = lambda x: (np.hypot(x[:, 1], x[:, 2]-ZT) < 12.2) & (x[:, 0] < VT['x1T'])
    for c, u in zip(CASES, U): S = g.stress(u); SS[c] = S; R[c] = dict(하중=L[c], **Q.hot(g, S, (1, 0, 0), ex), 처짐mm=round(float(np.abs(u).max()), 3)); show(c, R[c])
    save('V 꼬리 가운데 블록', h, R, dict(재료='PLA 벽 3줄 15 %, 층 = 앞뒤 방향')); page('vblock', g, h, SS, U, (1, 0, 0), C.S_IN, C.S_LAY)
NOSEC = {'당김 3.8 g + 앞 모터': (3.8, 0, 45., .8), '하드 랜딩 15.6 g + 옆 2 g (고르게 = 나쁜 쪽)': (15.6, 2, 0., 0.), '착지 15.6 g + 전 스로틀 (nose_mount 와 같은 경우)': (15.6, 0, 45., .8)}
def nose(part, h):
    N = P['NM']; AD = N['AD']; ax = lambda r, dg: [(r*np.cos(np.radians(a)), H+r*np.sin(np.radians(a))) for a in dg]; mot = ax(12.5, (0, 90, 180, 270)); plg = ax(AD['rS'], (45, 135, 225, 315)); dm = lambda x, S: np.min([np.hypot(x[:, 1]-a, x[:, 2]-b) for a, b in S], 0); m = .263
    if part == 'adapter': g = Q.Grid(*GE['adapter'], h=h, walls=99, E=2000., name='모터 어댑터'); L = (dm(g.P, mot) < 3.6) & (np.abs(g.N[:, 0]) > .9); S_ = (dm(g.P, plg) < 3.6) & (np.abs(g.N[:, 0]) > .9); x0 = N['F']; ex = lambda x: (dm(x, mot) < 3.3) & (x[:, 0] < N['F']+1) | (dm(x, plg) < 3.3)
    else:
        g = Q.Grid(*GE['plug'], h=h, walls=5, rho=.4, E=2000., name='코 플러그'); xm = (N['PF']+N['PB'])/2; ra = np.minimum(np.hypot(g.P[:, 0]-xm, g.P[:, 2]-H), np.hypot(g.P[:, 0]-xm, g.P[:, 1])); L = (dm(g.P, plg) < 4) & (np.abs(g.N[:, 0]) > .9) & (g.P[:, 0] < N['PF']+1); S_ = (ra < 5.5) & (np.hypot(g.P[:, 1], g.P[:, 2]-H) > 28); x0 = N['PF']; ex = lambda x: (dm(x, plg) < 3.3) | (np.hypot(x[:, 1], x[:, 2]-H) > 29)
    print('  점', L.sum(), S_.sum()); g.spring(g.P[S_], 300*g.W[S_]); g.solve_setup(); FF = []
    for n, ny, T, q in NOSEC.values(): w = m*C.G0; Fv = np.array([-T, -w*ny, -w*n]); arm = np.array([N['F']-21.5-x0, 0, 0]); FF.append(g.patch(L, Fv, np.cross(arm, Fv)+[-q*1e3, 0, 0], (x0, 0, H)))
    U = g.solve(np.array(FF)); R = {}; SS = {}
    for c, u in zip(NOSEC, U): S = g.stress(u); SS[c] = S; R[c] = dict(**Q.hot(g, S, (1, 0, 0), ex, si=40., sl=30.), 처짐mm=round(float(np.abs(u).max()), 3)); show(c, R[c])
    save('모터 어댑터 32' if part == 'adapter' else '코 플러그 19', h, R, dict(재료='PETG E 2000, 층 안 40 / 층 사이 30 MPa (nose_mount 값)')); page(part, g, h, SS, U, (1, 0, 0), 40., 30.)
def leg(h):
    """다리 틀 (받침 07 + 가로대 + 모서리 08 두 개). 발마다 무게 1배 힘으로 한 번 풀고 (닿음 문제라 힘에 정비례), C.LAND 경우마다 힘 비로 곱함. 발 힘 = 땅에서, 다리 관을 거쳐 모서리 구멍 벽 (옆) 과 지붕 (축) 으로. 받침 윗면 = 몸통·타공판에 실제로 닿는 면만 (0.55 mm 안), 누를 때만. 나사 = 당길 때만."""
    import io, contextlib; OUT = {}; W0 = sum(m for *_, m in D['masses'])*C.G0; S_, B_ = P['SUS'], P['BARD']; FY = P['FY']; cases = {**C.LAND, **C.REAL}; LG = {}; fl = C.WORK/'legs.pkl'
    for i_, (nm, kr) in enumerate((('front', '앞'), ('rear', '뒤'))):
        q = P['LEG'][nm]; xb = q['bar']; g = Q.Grid(*GE['frame_'+nm], h=h, walls=P['LEGW'], rho=P['LEGF'], lay=(lambda x: np.where(np.abs(x[:, 1]) > 60, 0, 2), lambda x: np.where(np.abs(x[:, 1]) > 60, LAY8, LAYT)), tubes=[(1, (xb, B_['z']), B_['d']/2, B_['D']/2+.05)], true=[(B_['d']/2, B_['D']/2)], name='다리 틀 '+kr); near = C.cKDTree(np.vstack([Q.surf_samples(*GE[n], .8)[0] for n in ('body_pads', 'leg_plate')])); top = (g.N[:, 2] > .9) & (np.abs(g.P[:, 1]) < 50) & (g.P[:, 2] > -.5); top[top] = near.query(g.P[top], distance_upper_bound=1.)[0] < .55; print('  닿는 면 mm2', round(g.W[top].sum()), g.P[top].min(0).round(1), g.P[top].max(0).round(1)); hs = P['TOP']-P['SEAT']; fpt = lambda x, y: (np.hypot(g.P[:, 0]-x, g.P[:, 1]-y) < 3.2) & (np.abs(g.P[:, 2]-hs) < .5) & (g.N[:, 2] < -.7)
        bolts = {f'바깥 나사 {s}': fpt(q['tb'], s*P['YB']) for s in (1, -1)}; bolts.update({f'안쪽 나사 {s}': fpt(q['rows'][0], s*P['YS']) for s in (1, -1)}); assert all(b.sum() > 5 for b in bolts.values()); kb = {b: (3e3 if '바깥' in b else 1.5e3) for b in bolts}      # 나사 + 몸통 바닥 휨 단단함 N/mm (추정)
        Pt, Wt = g.P[top], g.W[top]; ea = np.array([0, 0, 1.]); cr_ = {s: np.array([xb, s*FY, B_['z']]) for s in (1, -1)}
        def push(s, Fv, sl):      # 발 하나의 힘
            o = cr_[s]; ax = Fv@ea; side = Fv-ax*ea; u0, u1 = S_['ub'], P['UT']-P['TUBL']-sl; mid = o-ea*(u0+u1)/2; ft = o-ea*(P['UG']-sl); d = g.P-o; h_ = d@ea; r = np.linalg.norm(d-h_[:, None]*ea, axis=1); roof = (np.abs(h_+S_['uc']) < .6) & (r < 6) & (g.N@ea < -.8); assert roof.sum() > 10; fr = g.fpoint(g.P[roof], ax*ea[None]*g.W[roof][:, None]/g.W[roof].sum())
            if np.linalg.norm(side) < 1e-6: return fr
            fb, got = g.tubefit(ea, mid, (14+S_['gap'])/2, -(u0-u1)/2, (u0-u1)/2, side, np.cross(ft-mid, side)); assert np.linalg.norm(got-side) < .1*np.linalg.norm(side)+1, (got, side); return fb+fr
        isc = lambda x: np.abs(x[:, 1]) > 60; hd = lambda x: np.any([np.hypot(x[:, 0]-g.P[k][:, 0].mean(), x[:, 1]-g.P[k][:, 1].mean()) < 4.2 for k in bolts.values()], 0) & (x[:, 2] < hs+2); hold = {}; UN = {}
        for cn, c in cases.items():
            ss = [s for j, s in C.landfeet(c) if j == i_]
            if not ss: continue
            key = (C.landmx(c, i_), c[2], len(ss), c[4]); W = W0+c[5]*C.G0; sc = c[0]*W/len(C.landfeet(c))/W0
            if key not in UN:
                act = np.ones(len(Pt), bool); bon = {b: True for b in bolts}; f = sum(push(s, np.array([key[0]*W0, key[1]*W0, W0]), key[3]) for s in ss)
                for it in range(14):
                    g.extra = []; [g.spring(Pt[act], k_*Wt[act], np.tile(e_, (act.sum(), 1))) for k_, e_ in ((40, [0, 0, 1.]), (4, [1., 0, 0]), (4, [0, 1., 0]))]      # 배 밑 누름 40 N/mm3, 마찰 (추정)
                    for b, k in bolts.items():
                        if bon[b]: g.spring(g.P[k], kb[b]*g.W[k]/g.W[k].sum(), np.tile([0, 0, 1.], (k.sum(), 1)))
                        for e_ in ([1., 0, 0], [0, 1., 0]): g.spring(g.P[k], 800*g.W[k]/g.W[k].sum(), np.tile(e_, (k.sum(), 1)))
                    if it: g.S.free()
                    with contextlib.redirect_stdout(io.StringIO()): g.solve_setup()
                    u = g.solve(f[None])[0]; i, s_ = g.locate(Pt); uz = np.einsum('ma,ma->m', Q.shp(s_)[0], u[g.con[i]][..., 2]); new = uz > 0; T = {}
                    for b, k in bolts.items(): i, s_ = g.locate(g.P[k]); T[b] = -float(np.average(np.einsum('ma,ma->m', Q.shp(s_)[0], u[g.con[i]][..., 2]), weights=g.W[k]))*kb[b]
                    nb = {b: t > 0 for b, t in T.items()}; same = (new != act).mean() < .004 and nb == bon; act, bon = new, nb
                    if same: break
                g.S.free(); S = g.stress(u); cf = np.maximum(uz[act], 0)*40*Wt[act]; LG[nm, key] = dict(cp=Pt[act], cf=cf, T=T); vz = (cf.sum()-sum(max(t, 0) for t in T.values()))/(W0*len(ss)); print('   ', nm, key, '되풀이', it, '누름-나사 / 발힘', round(vz, 3)); assert abs(vz-1) < .06, vz; UN[key] = (S, {part: Q.hot(g, S, nL, ex) for part, nL, ex in (('받침', (0, 0, 1.), lambda x: hd(x) | isc(x)), ('모서리', (1., 0, 0), lambda x: ~isc(x)))}, T, float(np.abs(u).max()))
            S, hh, T, um = UN[key]; hold[cn] = S*sc
            for part, r0 in hh.items():
                r = {a: dict(b, MPa=round(b['MPa']*sc, 1), 안전율=round(b['안전율']/sc, 2), 한점꼭대기MPa=round(b['한점꼭대기MPa']*sc, 1)) for a, b in r0.items()}; r['나사 당김 N'] = {b: round(max(t, 0)*sc) for b, t in T.items()}; r['최대 변위 mm'] = round(um*sc, 2); OUT[f'{kr} {part}: {cn}'] = r; show(f'{kr} {part} {cn}', r)
            print('     나사', {b: round(max(t, 0)*sc) for b, t in T.items()}, '변위', round(um*sc, 2))
        page('leg_'+nm, g, h, hold, None, (0, 0, 1.), C.S_IN, C.S_LAY); del g
        pickle.dump(LG, open(fl, 'wb'))
    save('다리 틀 07·08', h, OUT, dict(재료=f"PLA 벽 {P['LEGW']*.5:.1f} mm, 채움 {P['LEGF']*100:.0f} %, 층: 07 = z, 08 = 앞뒤"))
def corner(h):
    """다리 모서리 이음 08 하나를 잔 칸으로. 가로대 구멍 벽을 붙잡고, 발 힘은 관을 거쳐 구멍 벽 (옆) 과 지붕 (축). 자기 좌표: z = 다리 축, 층 = x (앞뒤). 평균 반지름 2 mm 와 1 mm 둘 다 (벽 3.2 mm 보다 작게)."""
    S_, B_ = P['SUS'], P['BARD']; W0 = sum(m for *_, m in D['masses'])*C.G0; g = Q.Grid(*GE['leg_corner'], h=h, walls=P['LEGW'], rho=P['LEGF'], lay=(AX08, LAY8), name='모서리 08'); q = g.P
    k = (np.abs(np.hypot(q[:, 0], q[:, 2])-(B_['D']+B_['gap'])/2) < .35) & (q[:, 1] < -9.5) & ((q[:, 0]*g.N[:, 0]+q[:, 2]*g.N[:, 2]) < 0); g.spring(q[k], 400*g.W[k]); print('  접착 점', k.sum()); g.solve_setup(); L = {}; FF = []
    for cn, c in {**C.LAND, **C.REAL}.items():
        W = W0+c[5]*C.G0; Fz = c[0]*W/len(C.landfeet(c)); key = (abs(c[1])*Fz, c[2]*Fz, Fz, c[4])
        if c[3] != 'S' and not c[1] < 0: L[cn] = key      # 앞뒤 대칭이라 한쪽만
        if c[2]: L[cn+' (반대쪽 발)'] = (key[0], -key[1], Fz, c[4])
    RC = []
    for x_, y_, z_, sl in L.values():
        g.rec = []
        v = np.array([x_, y_, z_]); u0, u1 = S_['ub'], P['UT']-P['TUBL']-sl; mid = np.array([0, 0, -(u0+u1)/2]); side = v*[1, 1, 0]; ft = np.array([0, 0, -(P['UG']-sl)]); roof = (np.abs(q[:, 2]+S_['uc']) < .6) & (np.hypot(q[:, 0], q[:, 1]) < 6.6) & (g.N[:, 2] < -.8); assert roof.sum() > 10; f = g.fpoint(q[roof], np.array([[0, 0, v[2]]])*g.W[roof][:, None]/g.W[roof].sum())
        if np.linalg.norm(side) > 1e-6: fb, got = g.tubefit((0, 0, 1.), mid, (14+S_['gap'])/2, -(u0-u1)/2, (u0-u1)/2, side, np.cross(ft-mid, side)); assert np.linalg.norm(got-side) < .1*np.linalg.norm(side)+1; f = f+fb
        FF.append(f); RC.append((np.concatenate([a_ for a_, _ in g.rec]), np.concatenate([b_ for _, b_ in g.rec])))
    g.rec = None; U = g.solve(np.array(FF)); R = {}; ex = lambda x: x[:, 1] < -34
    for c, u in zip(L, U): S = g.stress(u); R[c] = dict(**Q.hot(g, S, (1, 0, 0), ex), 평균반지름1mm=Q.hot(g, S, (1, 0, 0), ex, R=1.), 변위mm=round(float(np.abs(u).max()), 2)); show(c, R[c]); show('   (R 1 mm)', R[c]['평균반지름1mm'])
    save('다리 모서리 08 잔 칸', h, R, dict(재료='PLA 벽 5줄, 층 = 앞뒤'))
    if '--cut' in sys.argv: cornercut(g, U, list(L), RC, h)
def cornercut(g0, U, names, RC, h0, box=((-13., 14.5), (-24., 10.5), (-27., -3.)), hs=(1.5, .75)):
    """08 의 센 자리 (두 관이 만나는 안쪽 구석) 만 잘라 잔 칸으로. 자른 면에는 거친 온 부품의 변위, 상자 속에는 같은 관 힘·접착 스프링. 1.5 를 같이 풀어 자르기 자체가 맞는지 봄."""
    import manifold3d as m3; V, F = GE['leg_corner']; b0, b1 = np.array(box).T; q = (m3.Manifold(m3.Mesh(V.astype(np.float32), F.astype(np.uint32))) ^ m3.Manifold.cube((b1-b0).tolist()).translate(b0.tolist())).to_mesh(); V, F = np.asarray(q.vert_properties)[:, :3].astype(float), np.asarray(q.tri_verts); B_ = P['BARD']
    for h in hs:
        g = Q.Grid(V, F, h=h, walls=P['LEGW'], rho=P['LEGF'], lay=(AX08, LAY8), name=f'08 센 자리 {h}'); q = g.P; on = np.zeros(len(q), bool); print('  마디', g.nn, flush=True)
        for ax in (1, 2):
            for v in box[ax]: on |= (np.abs(q[:, ax]-v) < 1e-2) & (np.abs(g.N[:, ax]) > .99)
        pt, kw = q[on], 3e3*g.W[on]; i, s_ = g0.locate(pt); Nq = Q.shp(s_)[0]; g.spring(pt, kw)
        k = ~on & (np.abs(np.hypot(q[:, 0], q[:, 2])-(B_['D']+B_['gap'])/2) < .35) & (q[:, 1] < -9.5) & ((q[:, 0]*g.N[:, 0]+q[:, 2]*g.N[:, 2]) < 0); g.spring(q[k], 400*g.W[k]); g.solve_setup(); FF = []
        for u, (pr, fr) in zip(U, RC):
            ub = np.einsum('ma,max->mx', Nq, u[g0.con[i]]); f = g.fpoint(pt, ub*kw[:, None]); m = np.all((pr > b0+1e-3) & (pr < b1-1e-3), 1); FF.append(f+g.fpoint(pr[m], fr[m]) if m.any() else f)
        UU = g.solve(np.array(FF)); g.S.free(); R = {}; ex = lambda x: np.min([np.abs(x[:, a]-v) for a in (1, 2) for v in box[a]], 0) < 3
        for c, u in zip(names, UU): S = g.stress(u); R[c] = dict(**Q.hot(g, S, (1, 0, 0), ex), 평균반지름1mm=Q.hot(g, S, (1, 0, 0), ex, R=1.)); show(c, R[c]); show('   (R 1 mm)', R[c]['평균반지름1mm'])
        save('다리 모서리 08 센 자리만 잘라', h, R, dict(재료='PLA 벽 5줄, 층 = 앞뒤', 상자=box, 온부품칸=h0))
def wroot(h):
    """날개 1번 조각 (y 41~193.5): 스파는 안 붙어 있어 비틀림을 껍질 → 핀 Ø10 이 받음."""
    import manifold3d as m3; V, F = GE['wingR']; m = m3.Manifold(m3.Mesh(V.astype(np.float32), F.astype(np.uint32))) ^ m3.Manifold.cube([400, 153.5, 200]).translate([0, 40, 0]); print(m.status(), round(m.volume())); q = max(m.decompose(), key=lambda t: t.volume()).to_mesh(); V, F = np.asarray(q.vert_properties)[:, :3].astype(float), np.asarray(q.tri_verts); X, Z = p['sparX'], p['sparZ']; cx, cz = P['CP']['x'], P['CP']['z']; r1 = lambda x: np.hypot(x[:, 0]-X, x[:, 2]-Z); r2 = lambda x: np.hypot(x[:, 0]-cx, x[:, 2]-cz)
    g = Q.Grid(V, F, h=h, walls=lambda x: np.where(((r1(x) < 12) | (r2(x) < 7)) & (x[:, 1] < 124), 2., 1.), rho=lambda x: np.where(x[:, 1] < 124, .15, .05), name='날개 뿌리'); inw = lambda c: ((g.P[:, 0]-c[0])*g.N[:, 0]+(g.P[:, 2]-c[1])*g.N[:, 2]) < 0
    for c, r, ku in (((X, Z), 10.2, 300), ((cx, cz), 5.15, 300)): k = (np.abs(np.hypot(g.P[:, 0]-c[0], g.P[:, 2]-c[1])-r) < .3) & inw(c); d = np.stack([g.P[k, 0]-c[0], 0*g.P[k, 0], g.P[k, 2]-c[1]], 1); d /= np.linalg.norm(d, axis=1)[:, None]; print('  점', k.sum()); g.spring(g.P[k], ku*g.W[k], d); g.spring(g.P[k], .5*g.W[k], np.tile([0, 1., 0], (k.sum(), 1)))
    g.solve_setup(); e = (g.N[:, 1] > .99) & (g.P[:, 1] > 193.4); o = np.array([X, 193.5, Z]); FF, L = [], {}
    for c in CASES: F_, M_ = cut(c, lambda k, r: (k[0] == 'w' and r[1] > 193.5) or (k[0] == 'b' and k[1] == 1), o); FF.append(g.patch(e, (0, 0, 0), (0, M_[1], 0), o)); L[c] = dict(비틀림Nm=round(float(M_[1])/1e3, 2), 핀힘N=round(float(abs(M_[1])/(cx-X)), 1))
    U = g.solve(np.array(FF)); R = {}; SS = {}; ex = lambda x: (x[:, 1] > 186) | (r1(x) < 11.2) | (r2(x) < 6)
    for c, u in zip(CASES, U): S = g.stress(u); SS[c] = S; R[c] = dict(하중=L[c], **Q.hot(g, S, (0, 1, 0), ex), 구멍가장자리=Q.hot(g, S, (0, 1, 0), None, only=lambda x: r2(x) < 7), 처짐mm=round(float(np.abs(u).max()), 3)); show(c, R[c]); print('     ', L[c], R[c]['구멍가장자리'])
    save('날개 뿌리 (핀·껍질)', h, R, dict(재료='PLA 벽 1줄 (구멍 둘레 2줄), 채움 15 / 5 %, 층 = 날개 길이 방향')); page('wroot', g, h, SS, U, (0, 1, 0), C.S_IN, C.S_LAY)
def wbend(h):
    """날개 1번 조각이 스파 휨을 따라 휠 때 껍질의 층 사이 힘 (뿌리 끝은 몸통에 안 붙은 자유 끝). 스파 처짐은 뼈대 모델 값."""
    import manifold3d as m3; from scipy.interpolate import CubicHermiteSpline as CH; V, F = GE['wingR']; m = m3.Manifold(m3.Mesh(V.astype(np.float32), F.astype(np.uint32))) ^ m3.Manifold.cube([400, 153.5, 200]).translate([0, 40, 0]); q = max(m.decompose(), key=lambda t: t.volume()).to_mesh(); V, F = np.asarray(q.vert_properties)[:, :3].astype(float), np.asarray(q.tri_verts); X, Z = p['sparX'], p['sparZ']; r1 = lambda x: np.hypot(x[:, 0]-X, x[:, 2]-Z); r2 = lambda x: np.hypot(x[:, 0]-P['CP']['x'], x[:, 2]-P['CP']['z'])
    g = Q.Grid(V, F, h=h, walls=lambda x: np.where(((r1(x) < 12) | (r2(x) < 7)) & (x[:, 1] < 124), 2., 1.), rho=lambda x: np.where(x[:, 1] < 124, .15, .05), name='날개 휨'); bore = (np.abs(r1(g.P)-10.2) < .3) & (((g.P[:, 0]-X)*g.N[:, 0]+(g.P[:, 2]-Z)*g.N[:, 2]) < 0); d = np.stack([g.P[bore, 0]-X, 0*g.P[bore, 0], g.P[bore, 2]-Z], 1); d /= np.linalg.norm(d, axis=1)[:, None]; g.spring(g.P[bore], 300*g.W[bore], d); g.spring(g.P[bore], .02*g.W[bore]); e = (g.N[:, 1] > .99) & (g.P[:, 1] > 193.4); g.spring(g.P[e], 3e3*g.W[e]); g.solve_setup()
    ks = sorted((k[1], i) for k, i in D['key'].items() if k[0] == 'w' and 0 <= k[1] <= 420); y = np.array([a for a, _ in ks]); ii = [i for _, i in ks]; FF = []; cs = [c for c in D['cases'] if c in D['u']]; ku = {}
    for c in cs:
        u = D['u'][c].reshape(-1, 6)[ii]; f = CH(y, u[:, 2], u[:, 3]); w = f(193.5); th = f.derivative()(193.5); T = np.zeros((bore.sum(), 3)); T[:, 2] = f(g.P[bore, 1])-w; ku[c] = float(np.abs(f.derivative(2)(np.linspace(60, 190, 60))).max())
        A = g.fpoint(g.P[bore], (T*d).sum(1)[:, None]*d*(300*g.W[bore])[:, None]+T*(.02*g.W[bore])[:, None]); B = np.zeros((e.sum(), 3)); B[:, 1] = -th*(g.P[e, 2]-Z); FF.append(A+g.fpoint(g.P[e], B*(3e3*g.W[e])[:, None]))
    U = g.solve(np.array(FF)); R = {}; SS = {}; ex = lambda x: (x[:, 1] > 178) | (r1(x) < 11.7)
    for c, u in zip(cs, U): S = g.stress(u); SS[c] = S; R[c] = dict(스파곡률_1_m=round(ku[c]*1e3, 3), **Q.hot(g, S, (0, 1, 0), ex)); show(c, R[c])
    save('날개 뿌리 휨 (스파 따라)', h, R, dict(재료='PLA 벽 1줄, 층 = 날개 길이 방향')); page('wbend', g, h, SS, U, (0, 1, 0), C.S_IN, C.S_LAY)
def nnls_(A, b): from_ = __import__('scipy.optimize', fromlist=['nnls']); return from_.nnls(A, b, maxiter=5000)[0]
_wr = lambda k: (lambda v: '' if v is None else ':'.join(map(str, v)) if isinstance(v, tuple) else str(v))(__import__('make_v3').WROOT[k])      # 환경변수가 없으면 출력 설정과 같은 값
def wside(h):
    """날개 1번 조각, 세 힘을 한꺼번에 (12-25 독립 검사): 스파 휨을 따라 휨 + 핀 힘 (비틀림) + 뿌리 판이 몸통 옆벽에 눌리는 힘과 클램프가 핀을 당기는 힘 (root_contact, fea_body 결과의 '뿌리 옆힘 N').
    바깥 끝 (y 193.5) = 다음 조각에 붙어 스파 기울기를 따라감. 벽 = 실제 두께 (1줄 0.42, 2줄 0.87, 바깥 스파 통 y > 124 는 1줄 + 채움 5 %), 층과 나란한 면 0.4 mm. 왼쪽 날개는 거울로 같은 격자에. 환경변수 WKEYS = fea_body 열쇠 (쉼표)."""
    import os; YE = float(os.environ.get('WYE', 193.5))      # 바깥 끝을 자르는 y (110 = 뿌리만 가볍게)
    import manifold3d as m3, fea_global as FG, root_contact as RC, fea_surf as SF; from scipy.interpolate import CubicHermiteSpline as CH; V, F = GE['wingR']; m = m3.Manifold(m3.Mesh(V.astype(np.float32), F.astype(np.uint32))) ^ m3.Manifold.cube([400, YE-40, 200]).translate([0, 40, 0]); q = max(m.decompose(), key=lambda t: t.volume()).to_mesh(); V, F = np.asarray(q.vert_properties)[:, :3].astype(float), np.asarray(q.tri_verts); X, Z = p['sparX'], p['sparZ']; cx, cz = P['CP']['x'], P['CP']['z']; r1 = lambda x: np.hypot(x[:, 0]-X, x[:, 2]-Z); r2 = lambda x: np.hypot(x[:, 0]-cx, x[:, 2]-cz)
    WS = [tuple(map(float, q_.split(':'))) for q_ in os.environ.get('WSOLID', _wr('solid')).split(',') if q_]; SOL = (lambda x: np.any([np.all([(x[:, i] > w_[2*i]) & (x[:, i] < w_[2*i+1]) for i in range(len(w_)//2)], 0) for w_ in WS], 0)) if WS else None; TOP = float(os.environ.get('WTOP', _wr('top')))      # 고침 견줌: WSOLID = 꽉 채울 상자 x0:x1:y0:y1[:z0:z1],... / WTOP = 뿌리 면 (인쇄 때 맨 위) 껍질 mm
    WB = [tuple(map(float, q_.split(':'))) for q_ in os.environ.get('WWALL', _wr('wall')).split(',') if q_]      # 벽 줄 수를 바꿀 상자 x0:x1:y0:y1:줄수
    def WLL(x):
        w = np.where(((r1(x) < 12) | (r2(x) < 7)) & (x[:, 1] < 124), 1.74, .84)
        for a, b_, c, d_, n in WB: w = np.where((x[:, 0] > a) & (x[:, 0] < b_) & (x[:, 1] > c) & (x[:, 1] < d_), np.maximum(w, (.42+.45*(n-1))/.5), w)
        return w
    g = Q.Grid(V, F, h=h, walls=WLL, rho=lambda x: np.where(x[:, 1] < 124, .15, .05), name='날개 1 옆힘', lay=(1, lambda x: np.where(x[:, 1] < 100, TOP, LAYT)), solid=SOL); print('무게 g', round(float((np.clip(g.Ee/g.E, 0, 1)+np.where(g.pts()[..., 1] < 124, .15, .05)*np.clip(g.cov-np.clip(g.Ee/g.E, 0, 1), 0, 1)).sum()*g.d**3*.00124), 1)); bore = (np.abs(r1(g.P)-10.2) < .3) & (((g.P[:, 0]-X)*g.N[:, 0]+(g.P[:, 2]-Z)*g.N[:, 2]) < 0); d = np.stack([g.P[bore, 0]-X, 0*g.P[bore, 0], g.P[bore, 2]-Z], 1); d /= np.linalg.norm(d, axis=1)[:, None]; g.spring(g.P[bore], 300*g.W[bore], d); g.spring(g.P[bore], .02*g.W[bore]); e = (g.N[:, 1] > .99) & (g.P[:, 1] > YE-.1); g.spring(g.P[e], 3e3*g.W[e]); g.solve_setup()
    pin = (np.abs(r2(g.P)-5.15) < .3) & (((g.P[:, 0]-cx)*g.N[:, 0]+(g.P[:, 2]-cz)*g.N[:, 2]) < 0); py = g.P[pin, 1]; print('핀 구멍 y', py.min().round(1), py.max().round(1)); P_, N_, _ = Q.surf_samples(*GE['body_pads'], 2.); k = (N_[:, 1] > .9) & (P_[:, 1] > 45); dn = C.cKDTree(P_[k]).query(g.P, distance_upper_bound=1.2)[0]; root = np.isfinite(dn) & (g.N[:, 1] < -.9) & (g.P[:, 1] < 53) & (SF.mat(g, g.P-.2*g.N) > 0); ib = np.digitize(g.P[:, 0], RC.XE)-1; print('뿌리 닿는 넓이 mm2', g.W[root].sum().round())
    f, _ = FG.model(); J = json.loads((C.ROOT/'results_2m/fea_body.json').read_text(encoding='utf8')); snp = pickle.load(open(C.WORK/'snap.pkl', 'rb'))['O'] if (C.WORK/'snap.pkl').exists() else {}; CA = []
    for ky in os.environ['WKEYS'].split(','):
        for c, x in J['칸 3.0 mm 고침: '+ky]['경우'].items():
            if os.environ.get('WCASES') and not any(q_ in c for q_ in os.environ['WCASES'].split(',')): continue
            c0 = c.split(' [')[0]
            if c0 in D['u']: u = D['u'][c0]
            else:
                n_, t_ = c0.rsplit(' @', 1); o_ = snp.get(n_, {}).get('몸통', {}); k_ = next((a for a in o_ if a == t_ or not isinstance(a, str) and f'x{a:.0f}' == t_), None)
                if k_ is None: continue
                u = o_[k_]['u']
            CA.append((c, np.asarray(u).reshape(-1, 6), x['하중']['뿌리 옆힘 N']))
    ks = sorted((k[1], i) for k, i in D['key'].items() if k[0] == 'w' and -420 <= k[1] <= 420); FF, nm = [], []; L = {}
    def add(c, u, N, s):      # s = -1: 왼쪽 날개를 y 거울로
        z = [(s*a, u[i, 2], s*u[i, 3]) for a, i in ks if s*a >= 0]; z = np.array(sorted(z)); W_ = CH(z[:, 0], z[:, 1], z[:, 2]); th = W_.derivative()(YE); T = np.zeros((bore.sum(), 3)); T[:, 2] = W_(g.P[bore, 1])-W_(YE)
        A = g.fpoint(g.P[bore], (T*d).sum(1)[:, None]*d*(300*g.W[bore])[:, None]+T*(.02*g.W[bore])[:, None]); B = np.zeros((e.sum(), 3)); B[:, 1] = -th*(g.P[e, 2]-Z); A = A+g.fpoint(g.P[e], B*(3e3*g.W[e])[:, None])
        fp = -f.links(u.ravel())[('f', 266), ('pin', s)][0]; A = A+g.bore(1, (cx, cz), 5.15, py.min()-.1, min(py.max(), 122)+.1, [fp[0], 0, fp[2]], (0, 0, 0))[0]; o = dict(핀N=[round(float(fp[0])), round(float(fp[2]))], 뿌리판N=0, 클램프N=0)
        for a, v in N.items():
            if not a.endswith('+1' if s > 0 else '-1') or not v: continue
            if a.startswith('클램프'): w = g.W[pin]; A = A+g.fpoint(g.P[pin], np.array([[0, -float(v), 0]])*w[:, None]/w.sum()); o['클램프N'] += v
            else: xx = float(a.split('x')[1].split()[0]); i = RC.XC.index(xx); mk = root & (ib == i); zc = np.average(g.P[mk, 2], weights=g.W[mk]); mk &= (g.P[:, 2] > zc) == ('위' in a); w = g.W[mk]; assert mk.sum() > 10, a; A = A+g.fpoint(g.P[mk], np.array([[0, float(v), 0]])*w[:, None]/w.sum()); o['뿌리판N'] += v
        n = f'{c} {"오른쪽" if s > 0 else "왼쪽"}'; L[n] = o; nm.append(n); FF.append(A)
        if CT: PR = [(a, v) for a, v in N.items() if a.endswith('+1' if s > 0 else '-1') and v and not a.startswith('클램프')]; con.append((n, len(FF)-1, PR))
    CT = 'WCONTACT' in os.environ; con = []
    if os.environ.get('WFLEX'):      # 뿌리 판 자리마다 1 N 에 날개 뿌리가 눌리는 거리 mm/N (root_contact 의 옆벽 무름에 더해 닿음 힘을 다시 구할 때)
        PF, NF = [], []
        for i, xx in enumerate(RC.XC):
            mk0 = root & (ib == i)
            if mk0.sum() < 30: continue
            zc = np.average(g.P[mk0, 2], weights=g.W[mk0])
            for up in (0, 1): mk = mk0 & ((g.P[:, 2] > zc) == bool(up)); w = g.W[mk]; NF.append((xx, '위' if up else '아래')); PF.append(g.fpoint(g.P[mk], np.array([[0, 1., 0]])*w[:, None]/w.sum()))
        PF = np.array(PF); AW = g.solve(PF).reshape(len(PF), -1)@PF.reshape(len(PF), -1).T; pickle.dump((NF, (AW+AW.T)/2), open(C.WORK/(os.environ['WFLEX']+'.pkl'), 'wb')); print('날개 뿌리 무름 mm/N', dict(zip([f'{a}{b}' for a, b in NF], AW.diagonal().round(6).tolist())))
    for c, u, N in CA: [add(c, u, N, s) for s in (1, -1)]
    if CT:      # 견줌: 같은 합힘·모멘트를 자리마다 고르게 주지 않고, 곧은 단단한 판에 닿는 것 (밀기만) 으로. 뿌리 면을 6 mm 조각으로 나눠 조각마다 1 N 의 눌림을 풀고, 판의 옮김 1 + 기울기 2 와 누름 >= 0 을 맞춤
        ri = np.where(root)[0]; kk = np.unique(np.floor(g.P[ri][:, [0, 2]]/6).astype(int), axis=0, return_inverse=True); lab = kk[1].ravel(); gs = [ri[lab == j] for j in range(len(kk[0]))]; gs = [a for a in gs if g.W[a].sum() > 6]; yv = np.array([[0, 1., 0]]); T1 = np.array([g.fpoint(g.P[a], yv*g.W[a][:, None]/g.W[a].sum()) for a in gs]); U1 = np.concatenate([g.solve(T1[a:a+12]) for a in range(0, len(gs), 12)]); AC = U1.reshape(len(gs), -1)@T1.reshape(len(gs), -1).T; AC = (AC+AC.T)/2; pc = np.array([np.average(g.P[a], axis=0, weights=g.W[a]) for a in gs]); print('닿음 조각', len(gs)); H_ = np.c_[np.ones(len(gs)), pc[:, 0]-X, pc[:, 2]-Z]
        for n, i, PR in con:
            if not PR: continue
            fl_ = np.zeros_like(FF[i]); w0 = np.zeros(3)
            for a, v in PR: xx = float(a.split('x')[1].split()[0]); mk = root & (ib == RC.XC.index(xx)); zc = np.average(g.P[mk, 2], weights=g.W[mk]); mk &= (g.P[:, 2] > zc) == ('위' in a); w = g.W[mk]; fl_ += g.fpoint(g.P[mk], np.array([[0, float(v), 0]])*w[:, None]/w.sum()); w0 += float(v)*np.array([1, *(np.average(g.P[mk], axis=0, weights=w)[[0, 2]]-[X, Z])])
            rest = FF[i]-fl_; d0 = T1.reshape(len(gs), -1)@g.solve(rest[None])[0].ravel(); use = pc[:, 0] < (RC.XMAX if not any('x285' in a or 'x325' in a for a, _ in PR) else 1e9); sc = np.array([1, .02, .02]); K_ = AC[np.ix_(use, use)]; h_ = H_[use]*sc; m0 = w0*sc; pen = 1e3*np.trace(K_)/len(K_); q_ = nnls_(np.vstack([np.linalg.cholesky(K_+1e-9*np.eye(len(K_))).T, math.sqrt(pen)*h_.T]), np.r_[-np.linalg.solve(np.linalg.cholesky(K_+1e-9*np.eye(len(K_))), d0[use]), math.sqrt(pen)*m0]); full = np.zeros(len(gs)); full[use] = q_; got = H_.T@full
            FF.append(rest+np.einsum('i,ijk->jk', full, T1)); nm.append(n+' (닿음)'); L[nm[-1]] = dict(L[n], 닿은조각=int((full > .5).sum()), 가장센누름MPa=round(float(max(a_/g.W[b_].sum() for a_, b_ in zip(full, gs))), 1), 합=[np.round(w0, 1).tolist(), np.round(got, 1).tolist()]); print(nm[-1], L[nm[-1]])
    R, SS = {}, {}; ex = lambda x: (x[:, 1] > YE-15) | (r1(x) < 11.7) | (r2(x) < 6); ZN = {'바깥 스파 통 y 124 뒤': lambda x: (x[:, 1] > 124) & (r1(x) < 16), '뿌리 면 둘레 y < 60': lambda x: x[:, 1] < 60, '핀 구멍 둘레': lambda x: (r2(x) < 11) & (x[:, 1] < 126), '나머지 껍질': lambda x: (x[:, 1] >= 60) & (r1(x) > 16) & (r2(x) >= 11)}
    UF = []; keepu(g, 'wside', UF, nm, L)
    for a in range(0, len(FF), 12):
        U_ = g.solve(np.array(FF[a:a+12])); UF.append(U_.astype(np.float32)); keepu(g, 'wside', UF, nm, L)
        for n, u in zip(nm[a:a+12], U_): old = g.n <= 6; S = g.stress(u) if old else None; oh = lambda fn=None: Q.hot(g, S, (0, 1, 0), ex, only=fn) if old else {}; R[n] = dict(하중=L[n], **oh(), 자리={z_: {k_: v_ for k_, v_ in oh(fn).items()} for z_, fn in ZN.items() if YE > 150 or '바깥' not in z_}); FS = SF.field(g, u); R[n]['겉면읽기'] = {z_: SF.hot(g, u, (0, 1, 0), ex, fn, FS=FS) for z_, fn in ZN.items() if YE > 150 or '바깥' not in z_}; R[n]['못 읽은 벽'] = SF.read_check(g); show(n, R[n]); print('     못 읽은 벽', R[n]['못 읽은 벽'][:6], '겉면', {z_: {k_: (v_['안전율'], v_['자리'], v_['깊이'], v_['막MPa']) for k_, v_ in q_.items()} for z_, q_ in R[n]['겉면읽기'].items()}); SS[n] = None
    save('날개 1 옆힘까지', h, R, dict(재료='PLA 벽 실제 두께, 층 = 날개 길이 방향', 열쇠=os.environ['WKEYS'], 꽉채움=os.environ.get('WSOLID', ''), 벽상자=os.environ.get('WWALL', ''), 뿌리껍질mm=TOP, 바깥끝y=YE, 잔칸=g.n))
if __name__ == '__main__':
    a = sys.argv[1:]; hh = float(next((x[2:] for x in a if x.startswith('h=')), 0)); w = [x for x in a if not x.startswith(('h=', '--', 'tag='))] or ['hub', 'vblock', 'adapter', 'plug']
    for x in w: print('\n==', x); dict(hub=lambda: hub(hh or 2.), vblock=lambda: vblock(hh or 2.), adapter=lambda: nose('adapter', hh or 1.5), plug=lambda: nose('plug', hh or 2.), leg=lambda: leg(hh or 3.), corner=lambda: corner(hh or 1.5), wroot=lambda: wroot(hh or 3.), wbend=lambda: wbend(hh or 3.), wside=lambda: wside(hh or 3.))[x]()
