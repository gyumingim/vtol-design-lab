"""다리 타공판을 온몸통에 별도 부품으로 (12-26, FEA_PLATE=1). 판 나사 4 = 스프링, 기둥 밑·뒤 끝·앞 끝 = 눌림만 전하는 닿음 (벌어지면 뗌).
방법: 이음 자리마다 몸통에 1 N, 판에 1 N 을 넣어 무름을 재고 (한 번), 경우마다 작은 연립식 + 닿음 되풀이로 이음 힘을 풂. 판은 강체 움직임 6개가 자유 (평형식으로 풂).
온몸통 변위 = 판 없는 변위 + 이음 힘 x 단위 변위. 경우 이름 끝 ' [판 뒤틈]' = 뒤 끝 에폭시를 빼먹음, ' [판 기둥뜸]' = 기둥 넷이 안 닿음.
가정: 나사 단단함 옆 3000 / 당김 6000 N/mm, 뒤 끝 채움 에폭시 0.2 mm (E 2500, 틈이 다 참), 기둥 닿음 1000 N/mm3, 옆 틈 0.5 는 안 닿음, 닿는 면 마찰 없음, 다리 안쪽 나사는 판 구멍을 그냥 지남."""
import os, pickle, numpy as np, fea_grid as Q, fea_core as C, fea_surf as SF
ON = os.environ.get('FEA_PLATE') == '1'; KS, KC = (3e3, 3e3, 6e3), {'기둥': 1e3, '뒤 끝': 2500/.2, '앞 끝': 1e3}; PLF = {}; MARKS = {'[판 뒤틈]': '뒤 끝', '[판 기둥뜸]': '기둥', '[판 기둥틈 0.2]': None, '[판 뒤기둥 하나 틈 0.2]': None}; GAPS = {'[판 기둥틈 0.2]': ('기둥', .2), '[판 뒤기둥 하나 틈 0.2]': ('기둥 268 +30', .2)}
def conns(B, g, L):      # [이름, 종류, 방향 (판이 몸통을 미는 쪽), 단단함, 틈, 몸통 점, 무게, 판 점, 무게]
    o = []; P, N, W, p, n, w = g.P, g.N, g.W, L.P, L.N, L.W; lo, hi = p.min(0), p.max(0); wall = lambda P_, N_, x, y, r, a, b: (np.hypot(P_[:, 0]-x, P_[:, 1]-y) < r) & (np.abs(N_[:, 2]) < .5) & (P_[:, 2] > a) & (P_[:, 2] < b)
    for x in (157.5, 247.5):
        for s in (1, -1):
            a, b = wall(P, N, x, s*30., 2.4, 9.3, 17.7), wall(p, n, x, s*30., 3.6, lo[2]-1, hi[2]+1); assert a.sum() > 6 and b.sum() > 6, (x, s, a.sum(), b.sum())
            for c in range(3): o.append([f'판 나사 {x:.0f} {30*s:+d} {"xyz"[c]}', '스프링', np.eye(3)[c], KS[c], 0., P[a], W[a], p[b], w[b]])
    for x in B.MV.EAR['x']:
        for s in (1, -1):
            a = (N[:, 2] < -.9) & (np.abs(P[:, 2]-B.MV.EAR['post']) < .15) & (np.abs(P[:, 0]-x) < 9) & (np.abs(P[:, 1]-s*30) < 9); assert a.sum() > 6, (x, s, a.sum()); d, i = C.cKDTree(P[a][:, :2]).query(p[:, :2], distance_upper_bound=.8); b = np.isfinite(d) & (n[:, 2] > .9); assert b.sum() > 6, (x, s, b.sum()); o.append([f'기둥 {x:.0f} {30*s:+d}', '닿음', np.array([0, 0, 1.]), KC['기둥']*W[a].sum(), max(0., float(np.average(P[a][:, 2], weights=W[a])-np.average(p[b][:, 2], weights=w[b]))), P[a], W[a], p[b], w[b]])
    for nm, sg, x0 in (('뒤 끝', 1, hi[0]), ('앞 끝', -1, lo[0])):
        c1 = -.35 if sg > 0 else -.9; tr = C.cKDTree(p); d, j = tr.query(P, distance_upper_bound=1.2); ok = np.isfinite(d); j = np.where(ok, j, 0); a_ = ok & (sg*N[:, 0] < c1) & (np.abs(N[:, 2]) < .3) & (np.einsum('ij,ij->i', N, n[j]) < -.8) & (np.abs(P[:, 0]-x0) < 20) & (np.abs(P[:, 1]) < 37.2); db, jb = C.cKDTree(P[a_]).query(p, distance_upper_bound=1.2) if a_.sum() > 5 else (np.full(len(p), np.inf), None); b_ = np.isfinite(db) & (sg*n[:, 0] > -c1) & (np.abs(n[:, 2]) < .3)
        print('  판', nm, '마주 보는 벽 mm2', round(float(W[a_].sum())), '판', round(float(w[b_].sum())), '틈 mm 가운데값', round(float(np.median(np.einsum('ij,ij->i', p[j[a_]]-P[a_], N[a_]))), 2) if a_.any() else '-')
        if a_.sum() < 30: print('  경고, 닿음 없음', nm); continue
        zm = np.median(P[a_][:, 2]); ye = np.linspace(-37.2, 37.2, 11)
        for i in range(10):
            for z0, z1 in ((-9, zm), (zm, 99)):
                a = a_ & (P[:, 1] >= ye[i]) & (P[:, 1] < ye[i+1]) & (P[:, 2] >= z0) & (P[:, 2] < z1); b = b_ & (p[:, 1] >= ye[i]) & (p[:, 1] < ye[i+1]) & (p[:, 2] >= z0) & (p[:, 2] < z1)
                if a.sum() < 5 or b.sum() < 5: continue
                v = -(N[a]*W[a][:, None]).sum(0)*[1, 1, 0]; v /= np.linalg.norm(v); gp = float(np.average(np.einsum('ij,ij->i', P[a]-p[j[a]], np.tile(v, (a.sum(), 1))), weights=W[a])); o.append([f'{nm} y{(ye[i]+ye[i+1])/2:+.0f} {"아래" if z0 < 0 else "위"}', '닿음', v, KC[nm]*W[a].sum(), 0. if sg > 0 else max(0., gp), P[a], W[a], p[b], w[b]])      # 뒤 끝은 채웠다고 봄 (틈 0), 앞은 잰 틈
    return o
def solve_small(cn, A, H, uL, FL, u0, skip=(), gaps=()):      # -> 이음 힘 (판이 몸통을 미는 쪽 +), 강체 움직임, 되풀이. A = 두 쪽 무름 합
    m = len(cn); k = np.array([c[3] for c in cn]); gap = np.array([next((v_ for s_, v_ in gaps if c[0].startswith(s_)), c[4]) for c in cn]); ct = np.array([c[1] == '닿음' for c in cn]); no = np.array([any(c[0].startswith(s) for s in skip) for c in cn]); act = ~no & (~ct | (gap < 1e-3)); d0 = uL-u0-gap; seen = set()
    for it in range(300):
        i = np.where(act)[0]; n = len(i); M = np.block([[A[np.ix_(i, i)]+np.diag(1/k[i]), -H[i]], [-H[i].T, np.zeros((6, 6))]]); s_ = np.r_[np.full(n, 1.), np.full(6, 1e-2)]; x = np.linalg.solve(M*s_[:, None]*s_[None], np.r_[d0[i], -FL]*s_)*s_; f = np.zeros(m); f[i] = x[:n]; q = x[n:]; op = d0-A@f+H@q      # 겹침 (+ 면 눌려야 함)
        bad = act & ct & (f < -1e-9); add = ~act & ct & ~no & (op > 1e-9)
        if not bad.any() and not add.any(): return f, q, it
        key = act.tobytes(); cyc = key in seen; seen.add(key)
        if cyc: j = np.where(bad | add)[0][0]; act = act.copy(); act[j] = ~act[j]      # 맴돌면 하나씩
        else: act = (act & ~bad) | add
    raise AssertionError('판 닿음이 안 풀림')
class Plate:
    def __init__(s, B, g):
        s.B, s.g, s.ready = B, g, None; h = float(os.environ.get('FEA_LIDH') or 1.5); s.L = L = Q.Grid(*B.G['geo']['leg_plate'], h=h, walls=float(B.LW(4)), rho=.5, name='타공판', lay=(2, .4)); s.cn = cn = conns(B, g, L)      # 판 06: 벽 4줄, 속 50 %, z 로 쌓음
        print('  판 이음', [(c[0], round(c[3]), round(c[4], 2), len(c[5]), len(c[7])) for c in cn], flush=True)
        ap = lambda G, i, j: np.stack([G.fpoint(c[i], c[2][None]*c[j][:, None]/c[j].sum()) for c in cn]); rec, g.rec = getattr(g, 'rec', None), None; s.Tb = ap(g, 5, 6); s.Tp = ap(L, 7, 8); g.rec = rec
        X = L.X-L.X.mean(0); s.R = R = np.zeros((L.nn, 3, 6)); R[:, 0, 0] = R[:, 1, 1] = R[:, 2, 2] = 1; R[:, 0, 4] = X[:, 2]; R[:, 0, 5] = -X[:, 1]; R[:, 1, 3] = -X[:, 2]; R[:, 1, 5] = X[:, 0]; R[:, 2, 3] = X[:, 1]; R[:, 2, 4] = -X[:, 0]; s.mw = np.bincount(L.con.ravel(), minlength=L.nn).astype(float); s.G = np.linalg.inv(np.einsum('nai,n,naj->ij', R, s.mw, R))
    def self_eq(s, F): r = np.einsum('nai,cna->ci', s.R, F); return F-np.einsum('nai,ci,n->cna', s.R, r@s.G, s.mw)      # 스스로 평형인 힘
    def plate(s, FL):      # 판 쪽 (작아서 다른 풀이와 따로)
        L = s.L; L.extra = []; L.spring(L.P, 1e-4*L.W); L.solve_setup(); F = np.concatenate([s.Tp, FL]); E = s.self_eq(F); s.Up = L.solve(E); Q.GPU and L.S.free(); m = len(s.cn); T = E[:m].reshape(m, -1); s.Ap = T@s.Up[:m].reshape(m, -1).T; s.aL = T@s.Up[m:].reshape(len(FL), -1).T; print('  판 무름 비대칭', float(np.abs(s.Ap-s.Ap.T).max()/np.abs(s.Ap).max())); s.H = np.einsum('jna,nai->ji', s.Tp, s.R); s.RL = np.einsum('nai,cna->ci', s.R, FL)
    def body(s):
        nb = 24 if Q.GPU else 4; g = s.g; Us = []; tf = []; Um = []; import hashlib; q_ = hashlib.sha256()      # 단위 힘 답은 몸통이 같으면 같음 → 파일로 남김
        for v_ in (np.round(s.Tb, 6), g.Ee, g.con, *[np.asarray(x_) for x_ in (g.tb, os.environ.get('FEA_LIDK', ''))], *[x_ for e_ in g.extra for x_ in (e_[0], e_[2])]): q_.update(np.ascontiguousarray(v_).tobytes())
        fn = C.WORK/f'plateU_{q_.hexdigest()[:12]}.npz'; T = s.Tb.reshape(len(s.cn), -1)
        if fn.exists(): z = np.load(fn); s.Ub = z['Ub']; s.tf, s.Um = (z[a] if a in z.files else None for a in ('tf', 'Um')); s.Ab = T@s.Ub.reshape(len(s.cn), -1).T; print('  단위 힘 답 다시 씀', fn.name); return
        s.ready and s.ready()
        for a in range(0, len(s.cn), nb): Us.append(g.solve(s.Tb[a:a+nb]).astype(np.float32)); t_, u_ = getattr(g, 'tf', None), getattr(g, 'Um', None); tf.append(t_); Um.append(None if u_ is None else u_.astype(np.float32))
        s.Ub = np.concatenate(Us); s.tf = None if tf[0] is None else np.concatenate(tf); s.Um = None if Um[0] is None else np.concatenate(Um); np.savez(fn, Ub=s.Ub, **{a: v for a, v in (('tf', s.tf), ('Um', s.Um)) if v is not None}); s.Ab = T@s.Ub.reshape(len(s.cn), -1).T; print('  몸통 무름 비대칭', float(np.abs(s.Ab-s.Ab.T).max()/np.abs(s.Ab).max()), '대각 mm/N', s.Ab.diagonal().round(5).tolist())
    def run(s, names, got, REC, VAR):
        cn, L = s.cn, s.L; FL = np.zeros((len(names), L.nn, 3)); bot = np.where(L.N[:, 2] < -.9)[0]; tr = C.cKDTree(L.P[bot][:, :2])
        for c, k in enumerate(names):
            for p, f in PLF.get(k, ()): d, i = tr.query(p[:, :2]); assert np.percentile(d, 95) < 4, np.percentile(d, 95); FL[c] += L.fpoint(L.P[bot[i]], f)
            if PLF.get(k):      # 가까운 판 밑면 점으로 옮기며 생긴 모멘트를 채움 (12-26)
                p, f = [np.concatenate([np.atleast_2d(v_[j]) for v_ in PLF[k]]) for j in (0, 1)]; o_ = L.P[bot].mean(0); Fw, Mw = f.sum(0), np.cross(p-o_, f).sum(0); e_ = Mw-np.cross(L.X-o_, FL[c]).sum(0); m_ = np.zeros(len(L.P), bool); m_[bot] = True; FL[c] += L.patch(m_, Fw-FL[c].sum(0), e_, o_); e1, e2 = np.linalg.norm(FL[c].sum(0)-Fw), np.linalg.norm(np.cross(L.X-o_, FL[c]).sum(0)-Mw); print('  판에 넣은 힘 점검', k, '채운 모멘트 N m', (e_/1e3).round(2).tolist(), '남은 오차 N, N mm', round(e1, 3), round(e2, 2)); assert e1 < .01*np.linalg.norm(Fw)+1e-3 and e2 < .01*(np.linalg.norm(Mw)+50*np.linalg.norm(Fw))
        s.plate(FL); s.body(); T = s.Tb.reshape(len(cn), -1); A = s.Ab+s.Ap; A = (A+A.T)/2; OUT = {}
        for c, k in enumerate(names):
            u, tf, um = got[k]; f, q, it = solve_small(cn, A, s.H, s.aL[:, c], s.RL[c], T@np.asarray(u, float).reshape(-1), [v for m_, v in MARKS.items() if v and m_ in k], [v for m_, v in GAPS.items() if m_ in k]); got[k] = (u+np.tensordot(f, s.Ub, 1), None if tf is None else tf+np.tensordot(f, s.tf, 1), None if um is None else um+np.tensordot(f, s.Um, 1))
            res = s.H.T@f-s.RL[c]; pts = np.concatenate([x[5] for x in cn]); fr = np.concatenate([x[2][None]*(f_*x[6]/x[6].sum())[:, None] for f_, x in zip(f, cn)]); pr, f0, ac = REC[k]; REC[k] = (*Q.pack([(pr, f0), (pts, fr)]), ac); v = s.Up[len(cn)+c]-np.tensordot(f, s.Up[:len(cn)], 1); sc = lambda x: np.min([np.hypot(x[:, 0]-a, np.abs(x[:, 1])-30) for a in (*s.B.MV.EAR['x'], 157.5, 247.5)], 0) < 4.5; hv = SF.hot(L, v, (0, 0, 1.), sc)
            tot = lambda w: round(float(sum(f_ for f_, x in zip(f, cn) if x[0].startswith(w))), 1); inf = dict(되풀이=it, 다리가판을민힘N=s.RL[c][:3].round(1).tolist(), 뒤끝누름N=tot('뒤 끝'), 뒤끝닿은곳=[x[0][4:] for f_, x in zip(f, cn) if x[0].startswith('뒤 끝') and f_ > 0], 앞끝누름N=tot('앞 끝'), 이음N={x[0]: round(float(f_), 1) for f_, x in zip(f, cn) if x[0][0] in '판기'}, 평형오차=float(np.abs(res).max()), 판안전율={a: (b['안전율'], b['자리']) for a, b in hv.items()}); OUT[k] = dict(pts=pts, f=fr, tf=got[k][1], info=inf); print('타공판', k, inf, flush=True)
        pickle.dump(OUT, open(C.WORK/f'plate_{VAR}.pkl', 'wb')); return got
def saved(VAR):      # 확대 상자 도구가 씀: {경우: dict(pts, f, tf)}
    p = C.WORK/f'plate_{VAR}.pkl'; return pickle.load(open(p, 'rb')) if ON and p.exists() else None
