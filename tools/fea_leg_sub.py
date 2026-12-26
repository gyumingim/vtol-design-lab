"""12-25 다리 틀의 센 자리만 1 mm 칸으로 따로 풀어 3 mm 칸 읽기가 맞는지 봄. 자른 면 = 3 mm 풀이의 변위 (fea_keep 저장), 상자 속 닿음·나사 스프링과 재료 (G-code 채움) 는 온 모델과 같은 것.
python tools/fea_leg_sub.py leg h=3 → FEA_WORK/leg_sub.json (경우 = 단위 힘마다, 값은 몸무게 1 g 일 때). BOX=이름:x0:x1:y0:y1:z0:z1,... HF=1 KEYS=0,1. 상자 이름 뒤에 @파일.pkl = 그 모양으로 바꿔 꽉 찬 살로 풂 (끝 모양 견줌)"""
import os, sys, json, pickle, runpy, pathlib, contextlib, io; sys.path.insert(0, str(pathlib.Path(__file__).parent))
import fea_core as C, fea_grid as Q, fea_surf as FS, numpy as np, manifold3d as m3
def cut(V, F, bx): m = m3.Manifold(m3.Mesh(np.asarray(V, np.float32), np.asarray(F, np.uint32))); assert m.status() == m3.Error.NoError, m.status(); q = (m ^ m3.Manifold.cube(list(bx[:, 1]-bx[:, 0])).translate(list(bx[:, 0]))).to_mesh(); return np.asarray(q.vert_properties)[:, :3].astype(float), np.asarray(q.tri_verts).astype(int)
I0, S0, P0, R0 = Q.Grid.__init__, Q.Grid.spring, Q.Grid.solve_setup, Q.refill; TR0, SV0 = Q.Grid.stress, Q.Grid.solve
HF = float(os.environ.get('HF', 1)); BX = [(b.split(':')[0], np.array([float(v) for v in b.split(':')[1:]]).reshape(3, 2)) for b in os.environ['BOX'].split(',')]; KEYS = [int(k) for k in os.environ['KEYS'].split(',')] if os.environ.get('KEYS') else None
def init(g, *a, **k): I0(g, *a, **k); g.kw = (a, k); g.sp = []; g.fp = []
LAT = float(os.environ.get('LAT', 1))
def spring(g, p, k, dirs=None):
    if not g.extra: g.sp = []
    if LAT != 1 and dirs is not None and abs(np.sum(k)-800) < 1: k = np.asarray(k)*LAT      # 나사 머리 옆 단단함 (800 N/mm 추정) 을 바꿔 봄
    g.sp.append((np.asarray(p, float), np.broadcast_to(k, len(p)).astype(float), dirs)); return S0(g, p, k, dirs)
SOL = os.environ.get('SOL')      # 받침 윗면 덩이 (가로대 위 x ±반폭 : y 처음 : y 끝 : 깊이) 를 꽉 채움
def solidify(g, name):
    if not SOL: return
    w, y0, y1, dz = map(float, SOL.split(':')); xb = 121. if name == 'front' else 284.; p = g.pts(); k = (np.abs(p[..., 0]-xb) < w) & (np.abs(p[..., 1]) > y0) & (np.abs(p[..., 1]) < y1) & (p[..., 2] > -dz) & (p[..., 2] < 0) & (g.tb == 0) & (g.cov > .3); add = float(((g.E*g.cov-g.Ee)[k]/g.E).sum())*g.d**3; g.Ee[k] = g.E*g.cov[k]; g.skin[k] = True; print('  꽉 채운 덩이: 강성으로 센 더한 부피', round(add), 'mm3')
INF = os.environ.get('INF')      # 같은 꼴 + 채움 몫: 덩이 안의 성긴 채움을 올림 (반폭:y처음:y끝:깊이:채움)
S1_ = solidify
def solidify(g, name):
    S1_(g, name)
    if INF: w, y0, y1, dz, ro = map(float, INF.split(':')); xb = 121. if name == 'front' else 284.; p = g.pts(); k = (np.abs(p[..., 0]-xb) < w) & (np.abs(p[..., 1]) > y0) & (np.abs(p[..., 1]) < y1) & (p[..., 2] > -dz) & (p[..., 2] < 0) & (g.tb == 0) & ~g.skin; g.Ee[k] = np.maximum(g.Ee[k], C.core_E(ro, g.E)*g.cov[k])
CR = os.environ.get('CRUSH')      # 속채움이 눌려 없어졌다고 친 나쁜 경우: 덩이 (반폭:y처음:y끝:깊이) 안의 성긴 채움 강성을 2 % 로
S2_ = solidify
def solidify(g, name):
    S2_(g, name)
    if CR: w, y0, y1, dz = map(float, CR.split(':')); xb = 121. if name == 'front' else 284.; p = g.pts(); k = (np.abs(p[..., 0]-xb) < w) & (np.abs(p[..., 1]) > y0) & (np.abs(p[..., 1]) < y1) & (p[..., 2] > -dz) & (p[..., 2] < 0) & (g.tb == 0) & ~g.skin & (g.Ee < .3*g.E*np.maximum(g.cov, .01)); g.Ee[k] *= .02; print('  속채움 없앤 칸 mm3', round(float(k.sum())*g.d**3), flush=True)
def tw2(g, q, name):
    t = twall(q) if q is g else np.where(np.abs(q.N[:, 2]) > .9, .4, 2.2)
    if SOL: w, y0, y1, dz = map(float, SOL.split(':')); xb = 121. if name == 'front' else 284.; t = np.where((np.abs(q.P[:, 0]-xb) < w) & (np.abs(q.P[:, 1]) > y0) & (np.abs(q.P[:, 1]) < y1) & (q.P[:, 2] > -.5) & (q.N[:, 2] > .9), dz, t)
    return t
def refill(g, f, name, keep=None): g.rf = (f, name, keep); o = R0(g, f, name, keep); solidify(g, name); return o
def solve9(g, F, *a, **k): g.F9 = np.asarray(F)[0]; return SV0(g, F, *a, **k)
def loadcheck(g, bx, f, ff, on):      # 12-26: 확대 상자가 힘 넣는 자리를 자르는지. 스프링·닿음·나사 몫은 점마다 상자 안의 것만 넘기고, 그 밖의 바깥 힘 (다리 관) 이 상자 안에 있으면 안 넘어가므로 멈춤
    if not hasattr(g, 'F9'): print('      힘 자리 확인 못 함 (저장 변위 읽기)'); return
    G9 = g.fpoint(*g.gapf) if getattr(g, 'gapf', None) else 0; E9 = g.F9-G9; X9 = getattr(g, 'X', None)
    if X9 is None: X9 = np.zeros((g.nn, 3)); X9[g.con.ravel()] = (g.cx[:, None]+Q.ND[None]*g.h/2).reshape(-1, 3)
    i9 = np.all((X9 > bx[:, 0]) & (X9 < bx[:, 1]), 1); a, b = float(np.abs(E9[i9]).sum()), float(np.abs(E9).sum()); print('      상자 안 바깥 힘 N', round(a, 4), '/ 온 모델', round(b, 1)); assert a < .01*b, '힘 넣는 자리가 확대 상자 안에 있는데 안 넘어감'
Q.Grid.__init__, Q.Grid.spring, Q.refill, Q.Grid.solve = init, spring, refill, solve9
from fea_leg_tw import twall
KC = os.environ.get('KC'); CASE = os.environ.get('CASE', '').split('|')      # KC = 몸통 바닥 누름 단단함 N/mm3: 주면 저장 변위 대신 다시 풂 (CASE 에 든 말이 있는 경우만, FR = front / rear)
if KC:
    class RR:
        N = {}
        def st(g): return [None, RR.N[id(g)]]
    def rst(g, u, cells=None): g.tw = tw2(g, g, g.rf[1]); RR.N[id(g)] = RR.N.get(id(g), 0)+(cells is None); g.u_ = u; g.fs_ = None; return np.zeros((1, 6))
    def hot(g, S, nL, excl=None, R=2., only=None, si=C.S_IN, sl=C.S_LAY):
        if g.fs_ is None: g.fs_ = FS.field(g, g.u_)
        return FS.hot(g, g.u_, nL, excl, only, R=1., si=si, sl=sl, FS=g.fs_)
    Q.hot = hot
else: import fea_leg_reread_core as RR; rst = RR.stress      # 저장 변위 읽기 + 읽는 법
def tens(S, nL): T = np.empty(S.shape[:-1]+(3, 3)); [T.__setitem__((..., i, j), S[..., k]) or T.__setitem__((..., j, i), S[..., k]) for k, (i, j) in enumerate(C.VOI)]; e = np.linalg.eigvalsh(T); return e[..., 2], -e[..., 0], e[..., 2]      # 가장 큰 당김, 가장 큰 누름
OUT = {}; FINE = {}
def stress(g, u, cells=None):
    r = rst(g, u, cells); i = RR.st(g)[1]-1
    if KEYS is not None and i not in KEYS: return r
    nm = g.rf[1]
    for b, bx in BX:
        if not b.startswith(nm): continue
        if (nm, b) not in FINE:
            a, k = g.kw; k = dict(k, h=HF, n=int(os.environ.get('NF') or round(HF/.5)), name=f'{b} {HF} mm'); v_ = b.split('@')[1:]; f = Q.Grid(*cut(*(pickle.load(open(C.WORK/v_[0], 'rb'))['geo']['frame_'+nm] if v_ else a[:2]), bx), **(dict(k, walls=99.) if v_ else k)); v_ or refill_part(f, *g.rf); on = np.zeros(len(f.P), bool)
            for ax in range(3):
                for v in bx[ax]: on |= (np.abs(f.P[:, ax]-v) < 1e-2) & (np.abs(f.N[:, ax]) > .99)
            f.tw = tw2(g, f, nm) if abs(bx[1]).max() < 60 else np.full(len(f.P), 2.2); FINE[nm, b] = (f, on); print('   확대', b, '마디', f.nn, '자른 면', round(float(f.W[on].sum())), 'mm2', flush=True)
        f, on = FINE[nm, b]; pt, kw = f.P[on], 3e4*f.W[on]; ci, s = g.locate(pt); ub = np.einsum('ma,max->mx', Q.shp(s)[0], u[g.con[ci]]); f.extra = []; S0(f, pt, kw)
        for p, k, d in g.sp:
            q = np.all((p > bx[:, 0]) & (p < bx[:, 1]), 1)
            if q.any(): S0(f, p[q], k[q], None if d is None else np.asarray(d)[q])
        ff = f.fpoint(pt, ub*kw[:, None])
        if getattr(g, 'gapf', None): q = np.all((g.gapf[0] > bx[:, 0]) & (g.gapf[0] < bx[:, 1]), 1); ff = ff+f.fpoint(g.gapf[0][q], g.gapf[1][q])      # 몸통 바닥과의 처음 틈
        loadcheck(g, bx, f, ff, on)
        with contextlib.redirect_stdout(io.StringIO()): P0(f); uf = SV0(f, ff[None])[0]; f.S.free()
        inn = lambda x: np.all((x > bx[:, 0]+(2.5*(bx[:, 0] > g.lo+3))) & (x < bx[:, 1]-(2.5*(bx[:, 1] < g.lo+g.D*g.h-3))), 1); nL = (0, 0, 1.) if abs(bx[1]).max() < 60 else (1., 0, 0); r = {}
        for p, k, d in g.sp:      # 나사 머리가 옆으로 받는 힘 (1 g)
            if d is not None and abs(np.sum(k)-800*LAT) < 1: ci, s_ = g.locate(p); print('      머리 옆 힘 N', p.mean(0).round(1).tolist(), np.asarray(d)[0].tolist(), round(float((np.einsum('ma,max,mx->m', Q.shp(s_)[0], u[g.con[ci]], np.asarray(d))*k).sum()), 1))
        for lab, q, v in (('3 mm', g, u), (f'{HF} mm', f, uf)):
            r[lab] = {}
            for R in (1., 2.):
                for fx in (True, False): r[lab][f'R{R:.0f}{"" if fx else " 그대로"}'] = {a: (w['MPa'], w['자리']) for a, w in FS.hot(q, v, nL, None, inn, R=R, FS=FS.field(q, v, None, fx)).items()}
            fs = FS.field(q, v, None, True); m0 = FS.meas; FS.meas = tens; w = FS.hot(q, v, nL, None, inn, R=1., FS=fs); FS.meas = m0; r[lab]['주응력'] = {n: (w[a]['MPa'], w[a]['자리'], w[a]['깊이']) for n, a in (('당김', '층 안'), ('누름', '층 사이')) if a in w}
            # 성긴 채움의 눌림: 채움 칸의 가장 큰 누름 변형 (%) 과 벽·껍질·꽉 찬 칸 가운데 응력 (von Mises) 을 1.5 mm 둘레 평균으로
            c_ = np.repeat(np.arange(len(q.cell)), q.n**3); p_ = q.pts().reshape(-1, 3); e_ = q.Ee.ravel()/q.E; ok_ = inn(p_) & (q.tb.ravel() == 0) & (q.cov.ravel() > .9); T_ = FS.at(q, v, p_[ok_]); pp, ee = p_[ok_], e_[ok_]; tr_ = C.cKDTree(pp)
            if (hf_ := ee > .8).sum() > 20:      # 부피 읽기: 꽉 찬 잔 칸 텐서를 반지름 1 mm 로 평균 (칼날 끝 겉면 읽기에 흔들리지 않음) → 층 사이 안전율 (당김 20, 전단 11.4)
                P9, T9 = pp[hf_], T_[hf_]; t9 = C.cKDTree(P9); cr = lambda A: np.sqrt((np.maximum(A[:, 2], 0)/20)**2+(A[:, 3]**2+A[:, 4]**2)/11.4**2); i9 = np.argsort(-cr(T9))[:4000]; l9 = t9.query_ball_point(P9[i9], 1.); M9 = np.array([T9[l].mean(0) for l in l9]); n9 = np.array([len(l) for l in l9]); full_ = n9 > .35*n9.max(); j9 = int(np.where(full_, cr(M9), 0).argmax()); r[lab]['부피 누름 아님 층사이'] = (round(float(1/cr(M9)[j9]), 3), P9[i9][j9].round(1).tolist(), M9[j9].round(2).tolist(), round(float(n9[j9]/n9.max()), 2))
            for nn, sel in (('채움', ee < .3), ('꽉 찬 곳', ee > .8)):
                if sel.sum() < 20: continue
                pr3 = -np.linalg.eigvalsh(np.stack([np.stack([T_[sel][:, a] for a in rw], -1) for rw in ((0, 5, 4), (5, 1, 3), (4, 3, 2))], -2))[:, 0]; t3 = C.cKDTree(pp[sel]); i3 = np.argsort(-pr3)[:300]; av = np.array([pr3[l].mean() for l in t3.query_ball_point(pp[sel][i3], 1.5)]); m3_ = int(av.argmax()); r[lab][f'{nn} 누름 (꽉 찬 PLA 로 친 MPa)'] = (round(float(av[m3_]), 2), pp[sel][i3][m3_].round(1).tolist())
            band = lambda x: inn(x) & ~((x[:, 2] > -1.5) & (np.abs(x[:, 1]) > 34)); w = FS.hot(q, v, nL, None, band, R=1., FS=fs); r[lab]['윗면 끝띠 빼고'] = {a: (z['MPa'], z['자리']) for a, z in w.items()}
            k_, S_ = fs; j = int(np.argmin(np.linalg.norm(q.P[k_]-np.array(r[lab]['주응력']['누름'][1]), axis=1))); print('      누름 자리 응력 xx yy zz yz xz xy (겉, 가운데, 안)', S_[j].round(1).tolist())
            print('   ', b, i, lab, {k: z for k, z in r[lab].items() if k in ('R1', '주응력', '윗면 끝띠 빼고') or '누름' in k}, flush=True)
        OUT[f'{b} | 단위힘 {i}'] = r; (C.WORK/f"leg_sub{'_k'+KC if KC else ''}_{nm}.json").write_text(json.dumps(OUT, ensure_ascii=False, indent=1), encoding='utf8')
    return r
from fea_refill12 import refill as R12
def refill_part(f, F, name, keep):      # 상자 밖 재료가 있으니 부피 검사는 건너뜀
    try: (R12 if f.d < .49 else R0)(f, F, name, keep)
    except AssertionError: pass
    solidify(f, name)
Q.Grid.stress = stress; f = pathlib.Path(__file__).with_name('fea_local.py')
if KC:
    t = f.read_text(encoding='utf8'); fr = os.environ.get('FR', 'front')
    if os.environ.get('GEO'): t = t.replace("'geom.pkl'", repr(os.environ['GEO']))
    for a, b in ((" ((40, [0, 0, 1.])", f" (({KC}, [0, 0, 1.])"), ("0)*40*Wt[act]", f"0)*{KC}*Wt[act]"), ("cases = {**C.LAND, **C.REAL}; LG", f"cases = {{k: v for k, v in {{**C.LAND, **C.REAL}}.items() if any(q in k for q in {CASE!r})}}; LG"), ("(('front', '앞'), ('rear', '뒤'))", "(('front', '앞'),)" if fr == 'front' else "(('rear', '뒤'),)"), ("ckf.exists()", "False"), ("Pt, Wt = g.P[top], g.W[top];", "Pt, Wt = g.P[top], g.W[top]; GQ = np.load(C.WORK/'leg_gap.npz'); from scipy.interpolate import RegularGridInterpolator as RGI; GP0 = RGI((GQ['xs'], GQ['ys']), GQ['gap'], bounds_error=False, fill_value=None)(Pt[:, :2]);"), ("act = np.ones(len(Pt), bool);", "GP = GP0/sc; act = GP0 < .05;"), ("u = g.solve(f[None])[0];", f"g.gapf = (Pt[act], np.outer({KC}*GP[act]*Wt[act], [0, 0, 1.])); u = g.solve((f+g.fpoint(*g.gapf))[None])[0];"), ("new = uz > 0;", "new = uz > GP;"), ("cf = np.maximum(uz[act], 0)", "pr_ = np.maximum(uz-GP, 0)*%s; pi_ = np.argsort(-pr_)[:3]; print('    닿음 압력 (1 g) 큰 곳', pr_[pi_].round(2), Pt[pi_].round(1).tolist(), '합', round(float((pr_*Wt).sum())), '넓이', round(float(Wt[pr_ > 0].sum()))); cf = np.maximum((uz-GP)[act], 0)" % KC), ("pickle.dump(UN, open(ckf, 'wb'))", "None"), ("pickle.dump(LG, open(fl, 'wb'))", "None")): assert t.count(a) >= 1, a; t = t.replace(a, b)
    if os.environ.get('PRE'):      # 나사 조임 힘 N 과 바깥 나사 받침 (Ø11) 의 처음 틈 mm 을 착지 힘과 한 풀이에 넣음. GPAD=틈, GONE=1 이면 오른쪽 바깥 나사만 틈 (다른 쪽 0)
        PRE, GPAD, ONE = float(os.environ['PRE']), float(os.environ.get('GPAD', 0)), os.environ.get('GONE') == '1'
        for a, b in (("(Pt[:, :2]);", f"(Pt[:, :2]); GS = {{1: {GPAD}, -1: {0. if ONE else GPAD}}}; [GP0.__setitem__(np.hypot(Pt[:, 0]-q['tb'], Pt[:, 1]-s_*P['YB']) < 5.5, GS[s_]) for s_ in (1, -1)]; E0 = {{b: {PRE}/kb[b]+(GS[int(b.split()[-1])] if '바깥' in b else 0.) for b in bolts}};"),
                     ("T[b] = -float(", "T[b] = kb[b]*E0[b]/sc-float("), ("bon = {b: True for b in bolts}", "bon = {b: True for b in bolts}"),
                     ("u = g.solve((f+g.fpoint(*g.gapf))[None])[0];", "g.gapf = (np.vstack([g.gapf[0]]+[g.P[k] for b, k in bolts.items() if bon[b]]), np.vstack([g.gapf[1]]+[np.outer(kb[b]*E0[b]/sc*g.W[k]/g.W[k].sum(), [0, 0, 1.]) for b, k in bolts.items() if bon[b]])); u = g.solve((f+g.fpoint(*g.gapf))[None])[0];"),
                     ("assert abs(vz-1) < .06, vz", "print('     바깥 받침 닿음 N', round(float(cf[np.abs(Pt[act][:, 0]-q['tb']) < 5.5].sum()*sc)), '나사 N', {b: round(t*sc) for b, t in T.items()}, '힘 비', round(sc, 4)); assert abs(vz-1) < max(.06, .03*sum(T.values())/W0), vz")): assert t.count(a) == 1, (t.count(a), a); t = t.replace(a, b)
    f = f.with_name(f'_kc_{fr}_{KC}.py'); f.write_text(t, encoding='utf8')
f = str(f); sys.argv[0] = f; runpy.run_path(f, run_name='__main__')
