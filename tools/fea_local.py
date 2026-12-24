"""구조 해석 3단계: 작은 부품 (격자 유한요소). python tools/fea_local.py [hub] [vblock] [adapter] [plug] [leg] -> results_2m/fea_local.json
힘 = fea_global 경우에서 자른 면의 합힘 (바깥쪽 무게 x 가속도 + 바깥 힘). 다리 = 발 힘 (무게 x g / 4 등), 배 밑은 누름만, 볼트는 당김만 (되풀이해서 맞춤)."""
import fea_core as C, fea_grid as Q, numpy as np, pickle, json, datetime, sys, functools
print = functools.partial(print, flush=True); G = pickle.load(open(C.WORK/'geom.pkl', 'rb')); D = pickle.load(open(C.WORK/'global.pkl', 'rb')); P = G['meta']; p = P['p']; GE = G['geo']; H = p['trZ']; LEGCASE = ('네 발', '한 발')
def cut(case, pred, o):      # pred(마디 이름, 자리) 바깥쪽 전부의 합힘·점 o 둘레 모멘트
    c = D['cases'][case]; inv = {v: k for k, v in D['key'].items()}; F, M = np.zeros(3), np.zeros(3); o = np.asarray(o, float)
    for k, r, m in D['masses']:
        r = np.array(r)
        if pred(k, r): f = -m*(c['a']+np.cross(c['al'], r-c['c'])); F += f; M += np.cross(r-o, f)
    for n, r, f, m in c['L']:
        if pred(inv[n], r): F += f; M += np.cross(r-o, f)+m
    return F, M
def save(name, h, R, extra):
    f = C.ROOT/'results_2m/fea_local.json'; J = json.loads(f.read_text(encoding='utf8')) if f.exists() else {'뜻': __doc__}; J.setdefault(name, {})[f'칸 {h} mm'] = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), git=P['git'], **extra, 경우=R); f.write_text(json.dumps(C.clean(J), ensure_ascii=False, indent=1), encoding='utf8')
def page(name, g, h, SS, U, nL, si, sl):
    m = g.skin & (g.cov > .6); q = g.pts()[m].astype(np.float32); o = {}
    for k, S in SS.items(): a, b = C.measure(S[m], nL); o[k] = np.minimum(si/np.maximum(a, .05), sl/np.maximum(b, .05)).astype(np.float32)
    pickle.dump(dict(q=q, sf=o), open(C.WORK/f'local_{name}.pkl', 'wb'))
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
    U = g.solve(np.array(FF)); R = {}; SS = {}; ex = lambda x: (dS(x) < 4.5) | (np.hypot(x[:, 0]-X, x[:, 2]-Z) < 11.2)
    for c, u in zip(CASES, U): S = g.stress(u); SS[c] = S; R[c] = dict(하중=L[c], **Q.hot(g, S, (0, 1, 0), ex), 처짐mm=round(float(np.abs(u).max()), 3)); show(c, R[c])
    save('붐 허브', h, R, dict(재료='PLA 100 %, 층 = 붐 옆 방향')); page('hub', g, h, SS, U, (0, 1, 0), C.S_IN, C.S_LAY)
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
FORCE_ONLY = '--force' in sys.argv      # 몸통 해석에 넣을 누름·볼트 힘만 다시
LC = {'네 발 15.6 g': (15.6/4, 0, 0, 2, 0), '네 발 15.6 g + 앞뒤 끌림 0.4': (15.6/4, .4, 0, 2, 0), '한 발 3 g': (3., 0, 0, 1, 0), '한 발 3 g + 옆 끌림 0.4': (3., 0, .4, 1, 0)}
def leg(h):
    """다리 틀 (받침 07 + 가로대 + 모서리 08 두 개). 발 힘 = 땅에서, 다리 관 (다 눌린 자리 = 스프링이 가장 큰 힘) 을 거쳐 모서리 구멍 벽 (옆) 과 지붕 (축) 으로. 받침 윗면 = 몸통·타공판에 실제로 닿는 면만 (0.55 mm 안), 누를 때만."""
    OUT = {}; W0 = sum(m for *_, m in D['masses'])*C.G0; S_, B_ = P['SUS'], P['BARD']; tl = np.radians(P['TILT']); FY = P['FY']
    only = next((x[6:] for x in sys.argv if x.startswith('--leg=')), '')      # --leg=front / rear: 한 틀만 (둘을 나눠 돌리려고)
    for nm, kr in (('front', '앞'), ('rear', '뒤')):
        if only and nm != only: continue
        q = P['LEG'][nm]; xb = q['bar']; g = Q.Grid(*GE['frame_'+nm], h=h, walls=P['LEGW'], rho=P['LEGF'], tubes=[(1, (xb, B_['z']), B_['d']/2, B_['D']/2+.05)], name='다리 틀 '+kr); near = C.cKDTree(np.vstack([Q.surf_samples(*GE[n], .8)[0] for n in ('body_pads', 'leg_plate')])); top = (g.N[:, 2] > .9) & (np.abs(g.P[:, 1]) < 50) & (g.P[:, 2] > -.5); top[top] = near.query(g.P[top], distance_upper_bound=1.)[0] < .55; print('  닿는 면 mm2', round(g.W[top].sum()), g.P[top].min(0).round(1), g.P[top].max(0).round(1)); hs = P['TOP']-P['SEAT']; fpt = lambda x, y: (np.hypot(g.P[:, 0]-x, g.P[:, 1]-y) < 3.2) & (np.abs(g.P[:, 2]-hs) < .5) & (g.N[:, 2] < -.7)
        bolts = {f'막대 볼트 {s}': fpt(q['tb'], s*P['YB']) for s in (1, -1)}; bolts.update({f'귀 나사 {s}': fpt(q['rows'][0], s*P['YS']) for s in (1, -1)}); assert all(b.sum() > 5 for b in bolts.values()); kb = {b: (4e3 if '막대' in b else 1.5e3) for b in bolts}      # 볼트 + 몸통 바닥 휨 단단함 N/mm (추정)
        Pt, Wt = g.P[top], g.W[top]; ZG = -125.75; ea = np.array([q['sg']*np.sin(tl), 0, np.cos(tl)]); cr_ = {s: np.array([xb, s*FY, B_['z']]) for s in (1, -1)}      # ea = 다리 축 (위로)
        def push(s, Fv, sl):      # 발 하나의 힘
            o = cr_[s]; at = lambda p_: (p_-o)@ea; ax = Fv@ea; side = Fv-ax*ea; u0, u1 = S_['ub'], P['UT']-P['TUBL']-sl; mid = o-ea*(u0+u1)/2; ft = o-ea*(P['UG']-sl); fb, got = g.bore(ea, mid, (14+S_['gap'])/2, -(u0-u1)/2, (u0-u1)/2, side, np.cross(ft-mid, side), tol=.5); d = g.P-o; h_ = d@ea; r = np.linalg.norm(d-h_[:, None]*ea, axis=1); roof = (np.abs(h_+S_['uc']) < .6) & (r < 6) & (g.N@ea < -.8); fr = g.fpoint(g.P[roof], ax*ea[None]*g.W[roof][:, None]/g.W[roof].sum()); assert roof.sum() > 10 and np.linalg.norm(got-side) < .1*np.linalg.norm(side)+1, (got, side, roof.sum()); return fb+fr
        hold = {}; dc = lambda x: np.min([np.abs(np.abs(x[:, 1])-FY)], 0); isc = lambda x: np.abs(x[:, 1]) > 60
        for c, (n, mx, my, nf, _) in LC.items():
          if FORCE_ONLY and not mx: continue
          for pay in (0.,):      # 짐 500 g = 같은 답 x (무게 비): 틈·닿음 문제라 힘에 정비례
            Fz = n*(W0+pay*C.G0); act = np.ones(len(Pt), bool); bon = {b: True for b in bolts}
            for sg in ((1, -1) if (mx or my) and not FORCE_ONLY else (1,)):
              act[:] = True; f = 0
              for s in ((1, -1) if nf == 2 else (1,)): f = f+push(s, np.array([sg*mx*Fz, s*sg*my*Fz, Fz]), S_['st'])
              for it in range(9):
                g.extra = []; g.spring(Pt[act], 40*Wt[act], np.tile([0, 0, 1.], (act.sum(), 1))); g.spring(Pt[act], 4*Wt[act], np.tile([1., 0, 0], (act.sum(), 1))); g.spring(Pt[act], 4*Wt[act], np.tile([0, 1., 0], (act.sum(), 1)))      # 배 밑 누름 40 N/mm3, 마찰 (추정)
                for b, k in bolts.items():
                    if bon[b]: g.spring(g.P[k], kb[b]*g.W[k]/g.W[k].sum(), np.tile([0, 0, 1.], (k.sum(), 1)))
                    g.spring(g.P[k], 800*g.W[k]/g.W[k].sum(), np.tile([1., 0, 0], (k.sum(), 1))); g.spring(g.P[k], 800*g.W[k]/g.W[k].sum(), np.tile([0, 1., 0], (k.sum(), 1)))
                if it: g.S.free()
                import io, contextlib
                with contextlib.redirect_stdout(io.StringIO()): g.solve_setup()
                u = g.solve(f[None])[0]; i, s_ = g.locate(Pt); uz = np.einsum('ma,ma->m', Q.shp(s_)[0], u[g.con[i]][..., 2]); new = uz > 0; T = {}
                for b, k in bolts.items(): i, s_ = g.locate(g.P[k]); w = float(np.average(np.einsum('ma,ma->m', Q.shp(s_)[0], u[g.con[i]][..., 2]), weights=g.W[k])); T[b] = -w*kb[b]
                nb = {b: t > 0 for b, t in T.items()}; same = (new != act).mean() < .01 and nb == bon; act, bon = new, nb
                if same: break
              g.S.free(); S = g.stress(u); key = c+(f' (끌림 {"뒤로" if sg > 0 else "앞으로"})' if mx else f' ({"바깥" if sg > 0 else "안"}쪽)' if my else '')+(' + 짐 500 g' if pay else ''); hd = lambda x: np.any([np.hypot(x[:, 0]-g.P[k][:, 0].mean(), x[:, 1]-g.P[k][:, 1].mean()) < 4.2 for k in bolts.values()], 0) & (x[:, 2] < hs+2)
              for part, nL, ex in (('받침', (0, 0, 1.), lambda x: hd(x) | isc(x)), ('모서리', tuple(np.array([np.cos(tl), 0, -q['sg']*np.sin(tl)])), lambda x: ~isc(x))):
                r = Q.hot(g, S, nL, ex)
                if part == '받침': r['볼트 당김 N'] = {b: round(max(t, 0)) for b, t in T.items()}
                r['최대 변위 mm'] = round(float(np.abs(u).max()), 2); r['짐 500 g 안전율'] = {a_: round(b_['안전율']*W0/(W0+.5*C.G0), 2) for a_, b_ in r.items() if isinstance(b_, dict) and 'MPa' in b_}; OUT[f'{kr} {part}: '+key] = r; show(f'{kr} {part} '+key, r)
              print('     볼트', OUT[f'{kr} 받침: '+key]['볼트 당김 N'], '되풀이', it, '변위', round(float(np.abs(u).max()), 2))
              if pay == 0: hold[key] = (S, u.copy())
              for pay in (0., .5):
                kp = (W0+pay*C.G0)/W0; dd = dict(cp=Pt[act], cf=np.maximum(uz[act], 0)*40*Wt[act]*kp, T={a_: b_*kp for a_, b_ in T.items()})
                if mx and sg > 0: pickle.dump(dict(dd, foot=(q['foot'], 0, ZG), Fz=2*Fz*kp), open(C.WORK/f'legforce4_{nm}_{pay}.pkl', 'wb'))
                if '한 발' in key and '바깥' in key: pickle.dump(dict(dd, foot=(q['foot'], 121.5, ZG), Fz=Fz*kp), open(C.WORK/f'legforce_{nm}_{pay}.pkl', 'wb'))
              pay = 0.
        if FORCE_ONLY: continue
        page('leg_'+nm, g, h, {k: v[0] for k, v in hold.items()}, None, (0, 0, 1.), C.S_IN, C.S_LAY)
    if FORCE_ONLY: return
    save('다리 틀 07·08'+(f' ({only})' if only else ''), h, OUT, dict(재료=f"PLA 벽 {P['LEGW']*.5:.1f} mm, 채움 {P['LEGF']*100:.0f} %, 층: 07 = z, 08 = 앞뒤"))
def corner(h):
    """다리 모서리 이음 08 하나를 잔 칸으로 (먼저 부러지는 홈 둘레). 가로대 구멍 벽을 붙잡고, 발 힘은 관을 거쳐 구멍 벽 (옆) 과 지붕 (축). 자기 좌표: z = 다리 축, 층 = x (앞뒤)."""
    S_, B_ = P['SUS'], P['BARD']; W0 = sum(m for *_, m in D['masses'])*C.G0; tl = np.radians(P['TILT']); g = Q.Grid(*GE['leg_corner'], h=h, walls=P['LEGW'], rho=P['LEGF'], name='모서리 08'); q = g.P
    k = (np.abs(np.hypot(q[:, 0], q[:, 2])-(B_['D']+B_['gap'])/2) < .35) & (q[:, 1] < -9.5) & ((q[:, 0]*g.N[:, 0]+q[:, 2]*g.N[:, 2]) < 0); g.spring(q[k], 400*g.W[k]); print('  접착 점', k.sum()); g.solve_setup()
    F = 15.6/4*W0; LCS = {'네 발 15.6 g 곧게': (0, 0, F), '+ 끌림 0.4 (벌어지는 쪽)': (-.4*F, 0, F), '+ 끌림 0.4 (모이는 쪽)': (.4*F, 0, F), '한 발 3 g + 옆 0.4 (바깥)': (0, 1.2*W0, 3*W0), '한 발 3 g + 옆 0.4 (안)': (0, -1.2*W0, 3*W0)}; FF = []
    for Fv in LCS.values():
        Fv = np.array(Fv, float); v = np.array([Fv[0]*np.cos(tl)-Fv[2]*np.sin(tl), Fv[1], Fv[0]*np.sin(tl)+Fv[2]*np.cos(tl)]); sl = S_['st']; u0, u1 = S_['ub'], P['UT']-P['TUBL']-sl; mid = np.array([0, 0, -(u0+u1)/2]); side = v*[1, 1, 0]; ft = np.array([0, 0, -(P['UG']-sl)])
        fb, got = g.bore((0, 0, 1.), mid, (14+S_['gap'])/2, -(u0-u1)/2, (u0-u1)/2, side, np.cross(ft-mid, side), tol=.5); roof = (np.abs(q[:, 2]+S_['uc']) < .6) & (np.hypot(q[:, 0], q[:, 1]) < 6.6) & (g.N[:, 2] < -.8); assert roof.sum() > 10 and np.linalg.norm(got-side) < .1*np.linalg.norm(side)+1; FF.append(fb+g.fpoint(q[roof], np.array([[0, 0, v[2]]])*g.W[roof][:, None]/g.W[roof].sum()))
    U = g.solve(np.array(FF)); R = {}; ex = lambda x: x[:, 1] < -34
    for c, u in zip(LCS, U): S = g.stress(u); R[c] = dict(**Q.hot(g, S, (1, 0, 0), ex), 홈=Q.hot(g, S, (1, 0, 0), ex, only=lambda x: np.abs(x[:, 2]+19) < 6), 변위mm=round(float(np.abs(u).max()), 2)); show(c, R[c]); print('     홈', {a: (b['MPa'], b['안전율'], b['자리']) for a, b in R[c]['홈'].items()})
    save('다리 모서리 08 잔 칸', h, R, dict(재료='PLA 벽 5줄, 층 = 앞뒤'))
def wroot(h):
    """날개 1번 조각 (y 41~193.5): 스파는 안 붙어 있어 비틀림을 껍질 → 핀 Ø10 이 받음."""
    import manifold3d as m3; V, F = GE['wingR']; m = m3.Manifold(m3.Mesh(V.astype(np.float32), F.astype(np.uint32))) ^ m3.Manifold.cube([400, 153.5, 200]).translate([0, 40, 0]); print(m.status(), round(m.volume())); q = max(m.decompose(), key=lambda t: t.volume()).to_mesh(); V, F = np.asarray(q.vert_properties)[:, :3].astype(float), np.asarray(q.tri_verts); X, Z = p['sparX'], p['sparZ']; cx, cz = P['CP']['x'], P['CP']['z']; r1 = lambda x: np.hypot(x[:, 0]-X, x[:, 2]-Z); r2 = lambda x: np.hypot(x[:, 0]-cx, x[:, 2]-cz)
    g = Q.Grid(V, F, h=h, walls=lambda x: np.where((r1(x) < 12) | (r2(x) < 7), 2., 1.), rho=lambda x: np.where(x[:, 1] < 124, .15, .05), name='날개 뿌리'); inw = lambda c: ((g.P[:, 0]-c[0])*g.N[:, 0]+(g.P[:, 2]-c[1])*g.N[:, 2]) < 0
    for c, r, ku in (((X, Z), 10.2, 300), ((cx, cz), 5.15, 300)): k = (np.abs(np.hypot(g.P[:, 0]-c[0], g.P[:, 2]-c[1])-r) < .3) & inw(c); d = np.stack([g.P[k, 0]-c[0], 0*g.P[k, 0], g.P[k, 2]-c[1]], 1); d /= np.linalg.norm(d, axis=1)[:, None]; print('  점', k.sum()); g.spring(g.P[k], ku*g.W[k], d); g.spring(g.P[k], .5*g.W[k], np.tile([0, 1., 0], (k.sum(), 1)))
    g.solve_setup(); e = (g.N[:, 1] > .99) & (g.P[:, 1] > 193.4); o = np.array([X, 193.5, Z]); FF, L = [], {}
    for c in CASES: F_, M_ = cut(c, lambda k, r: (k[0] == 'w' and r[1] > 193.5) or (k[0] == 'b' and k[1] == 1), o); FF.append(g.patch(e, (0, 0, 0), (0, M_[1], 0), o)); L[c] = dict(비틀림Nm=round(float(M_[1])/1e3, 2), 핀힘N=round(float(abs(M_[1])/(cx-X)), 1))
    U = g.solve(np.array(FF)); R = {}; SS = {}; ex = lambda x: (x[:, 1] > 186) | (r1(x) < 11.2) | (r2(x) < 6)
    for c, u in zip(CASES, U): S = g.stress(u); SS[c] = S; R[c] = dict(하중=L[c], **Q.hot(g, S, (0, 1, 0), ex), 구멍가장자리=Q.hot(g, S, (0, 1, 0), None, only=lambda x: r2(x) < 7), 처짐mm=round(float(np.abs(u).max()), 3)); show(c, R[c]); print('     ', L[c], R[c]['구멍가장자리'])
    save('날개 뿌리 (핀·껍질)', h, R, dict(재료='PLA 벽 1줄 (구멍 둘레 2줄), 채움 15 / 5 %, 층 = 날개 길이 방향')); page('wroot', g, h, SS, U, (0, 1, 0), C.S_IN, C.S_LAY)
def wbend(h):
    """날개 1번 조각이 스파 휨을 따라 휠 때 껍질의 층 사이 힘 (뿌리 끝은 몸통에 안 붙은 자유 끝). 스파 처짐은 뼈대 모델 값."""
    import manifold3d as m3; from scipy.interpolate import CubicHermiteSpline as CH; V, F = GE['wingR']; m = m3.Manifold(m3.Mesh(V.astype(np.float32), F.astype(np.uint32))) ^ m3.Manifold.cube([400, 153.5, 200]).translate([0, 40, 0]); q = max(m.decompose(), key=lambda t: t.volume()).to_mesh(); V, F = np.asarray(q.vert_properties)[:, :3].astype(float), np.asarray(q.tri_verts); X, Z = p['sparX'], p['sparZ']; r1 = lambda x: np.hypot(x[:, 0]-X, x[:, 2]-Z); r2 = lambda x: np.hypot(x[:, 0]-P['CP']['x'], x[:, 2]-P['CP']['z'])
    g = Q.Grid(V, F, h=h, walls=lambda x: np.where((r1(x) < 12) | (r2(x) < 7), 2., 1.), rho=lambda x: np.where(x[:, 1] < 124, .15, .05), name='날개 휨'); bore = (np.abs(r1(g.P)-10.2) < .3) & (((g.P[:, 0]-X)*g.N[:, 0]+(g.P[:, 2]-Z)*g.N[:, 2]) < 0); d = np.stack([g.P[bore, 0]-X, 0*g.P[bore, 0], g.P[bore, 2]-Z], 1); d /= np.linalg.norm(d, axis=1)[:, None]; g.spring(g.P[bore], 300*g.W[bore], d); g.spring(g.P[bore], .02*g.W[bore]); e = (g.N[:, 1] > .99) & (g.P[:, 1] > 193.4); g.spring(g.P[e], 3e3*g.W[e]); g.solve_setup()
    ks = sorted((k[1], i) for k, i in D['key'].items() if k[0] == 'w' and 0 <= k[1] <= 420); y = np.array([a for a, _ in ks]); ii = [i for _, i in ks]; FF = []; cs = [c for c in D['cases'] if c in D['u']]; ku = {}
    for c in cs:
        u = D['u'][c].reshape(-1, 6)[ii]; f = CH(y, u[:, 2], u[:, 3]); w = f(193.5); th = f.derivative()(193.5); T = np.zeros((bore.sum(), 3)); T[:, 2] = f(g.P[bore, 1])-w; ku[c] = float(np.abs(f.derivative(2)(np.linspace(60, 190, 60))).max())
        A = g.fpoint(g.P[bore], (T*d).sum(1)[:, None]*d*(300*g.W[bore])[:, None]+T*(.02*g.W[bore])[:, None]); B = np.zeros((e.sum(), 3)); B[:, 1] = -th*(g.P[e, 2]-Z); FF.append(A+g.fpoint(g.P[e], B*(3e3*g.W[e])[:, None]))
    U = g.solve(np.array(FF)); R = {}; SS = {}; ex = lambda x: (x[:, 1] > 178) | (r1(x) < 11.7)
    for c, u in zip(cs, U): S = g.stress(u); SS[c] = S; R[c] = dict(스파곡률_1_m=round(ku[c]*1e3, 3), **Q.hot(g, S, (0, 1, 0), ex)); show(c, R[c])
    save('날개 뿌리 휨 (스파 따라)', h, R, dict(재료='PLA 벽 1줄, 층 = 날개 길이 방향')); page('wbend', g, h, SS, U, (0, 1, 0), C.S_IN, C.S_LAY)
if __name__ == '__main__':
    a = sys.argv[1:]; hh = float(next((x[2:] for x in a if x.startswith('h=')), 0)); w = [x for x in a if not x.startswith(('h=', '--'))] or ['hub', 'vblock', 'adapter', 'plug']
    for x in w: print('\n==', x); dict(hub=lambda: hub(hh or 2.), vblock=lambda: vblock(hh or 2.), adapter=lambda: nose('adapter', hh or 1.5), plug=lambda: nose('plug', hh or 2.), leg=lambda: leg(hh or 3.), corner=lambda: corner(hh or 1.5), wroot=lambda: wroot(hh or 3.), wbend=lambda: wbend(hh or 3.))[x]()
