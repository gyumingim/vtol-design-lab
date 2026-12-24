"""구조 해석 2단계: 몸통 4조각 + 이음고리 + 꼬리관 (접착해 붙은 한 덩어리) 격자 유한요소. python tools/fea_body.py [칸 mm] -> results_2m/fea_body.json
힘 = fea_global 의 경우마다: 부품 무게 x 가속도 (끈 다리·바닥·코 나사 자리), 날개 핀 힘, 꼬리관 끝 힘, 다리 자리 (배 밑 누름). 스파 통 구멍 = 스프링 받침 (양쪽 다 받는 선형 접촉)."""
import fea_core as C, fea_grid as Q, numpy as np, pickle, json, datetime, sys, functools
print = functools.partial(print, flush=True); G = pickle.load(open(C.WORK/'geom.pkl', 'rb')); D = pickle.load(open(C.WORK/'global.pkl', 'rb')); P = G['meta']; p = P['p']; X, Z = p['sparX'], p['sparZ']; H = p['trZ']; ZT = P['VT']['ZT']; J12 = P['BCUT'][1]
def walls(q): x = q[:, 0]; return np.select([(x >= 96) & (x < 132), (x >= 90) & (x < 200), (x >= 252) & (x < 281), x < 291.75, x < 465], [3, 2, 2, 1, 2], 3).astype(float)
WZ = __import__('make_v3').WALL3; _w0 = walls
def walls(q):      # 12-24: 약한 곳만 벽 3줄 (make_3mf 수정 상자와 같은 자리)
    w = _w0(q); m = np.zeros(len(q), bool)
    for x0, x1, yh, z0, z1 in WZ: m |= (q[:, 0] >= x0) & (q[:, 0] < x1) & (q[:, 2] >= z0) & (q[:, 2] <= z1)
    return np.where(m, 3., w) if 'oldwalls' not in VAR else w
def rho(q): x = q[:, 0]; return np.where(((x > 164) & (x < 200)) | ((x > 252) & (x < 281)), .15, .05)
def solid(q): x = q[:, 0]; return ((x > 100) & (x < 128)) | ((x > 283) & (x < 299.7)) | ((x > 461) & (x < 473))      # 고리·입술이 겹쳐 붙은 곳 = 거의 속이 참
VAR = next((a[6:] for a in sys.argv if a.startswith('--var=')), '')      # 고침 견줌: walls = 뚜껑 자리 x 200~400 벽 3줄 / hatch = 뒤 뚜껑이 몸통에 붙어 같이 힘을 받음
def walls_v(q): w = walls(q); x = q[:, 0]; return np.where((x > 200) & (x < 400), 3., w) if 'walls' in VAR else w
def withhatch():
    import manifold3d as m3, trimesh, make_v3 as M; m_ = lambda v, f: m3.Manifold(m3.Mesh(np.asarray(v, np.float32), np.asarray(f, np.uint32))); t = trimesh.load(next(M.OUT.glob('10_뚜껑*'))); b = m_(*G['geo']['body_pads']); hs = [m_(c.vertices, c.faces) for c in t.split(only_watertight=False)]; hs = [x for x in hs if abs(x.volume()) > 1]; print('뚜껑', t.bounds.round(1).tolist(), [round(x.volume()) for x in hs]); r = b
    for x in hs:
        for d in ((0, 0, 0), (.4, 0, 0), (-.4, 0, 0), (0, .4, 0), (0, -.4, 0), (0, 0, -.3)): r = r+x.translate(d)      # 둘레 틈 0.4 를 메워 붙음
    q = r.to_mesh(); return np.asarray(q.vert_properties)[:, :3].astype(float), np.asarray(q.tri_verts)
def grid(h, geo='body_pads', box=None):
    g = Q.Grid(*(withhatch() if 'hatch' in VAR else G['geo'][geo]), h=h, walls=walls_v, rho=rho, solid=solid, tubes=[(0, (0., ZT), 10., 11.2)], name='몸통')
    if 'hatch' in G['geo'] and 'nolid' not in VAR: hatch_ties(g, min(h, 2.5))
    return g
KS = (3e3, 3e3, 6e3)      # 나사 하나의 단단함 N/mm (옆, 옆, 당김): M3 + PLA 눌림, 추정
def scr_patch(g, x, y, lid):      # 나사 자리 겉면 점 (뚜껑 = 접시·구멍 벽, 몸통 = 인서트 구멍 벽)
    H = P['HATCH']; r = np.hypot(g.P[:, 0]-x, g.P[:, 1]-y); return (r < 3.3) & (np.abs(g.N[:, 2]) < .9) if lid else (r < H['ins']/2+.35) & (np.abs(g.N[:, 2]) < .5)
SCR = [(x, s*y) for x, y in P['HATCH']['scr'] for s in (1, -1)] if 'HATCH' in P else []
def hatch_ties(g, h):
    L = Q.Grid(*G['geo']['hatch'], h=h, walls=3, rho=.15, name='뒤 뚜껑'); g.mate = L; g.ties = []; g.scr = SCR
    for x, y in SCR: a, b = scr_patch(g, x, y, False), scr_patch(L, x, y, True); assert a.sum() > 20 and b.sum() > 20, (x, y, a.sum(), b.sum()); g.ties.append((g.P[a], g.W[a], L.P[b], L.W[b], KS))
def supports(g):
    q = g.P; r = np.hypot(q[:, 0]-X, q[:, 2]-Z); d = np.stack([q[:, 0]-X, 0*r, q[:, 2]-Z], 1)/r[:, None]; k = (np.abs(r-10.2) < .3) & ((d*g.N).sum(1) < -.7) & (np.abs(q[:, 1]) < 52.6); print('  스파 통 점', k.sum()); g.spring(q[k], 300*g.W[k], d[k]); g.spring(q[k], .5*g.W[k]); return k
def under(g, cp):      # 받침이 미는 점 -> 몸통의 아래 보는 겉면. 타공판에 닿는 점은 판을 거쳐 판이 앉은 홈 바닥 (z 약 9.7) 으로 (전에는 빈 곳 z 0 에 힘을 줬음)
    k = np.where((g.N[:, 2] < -.9) & (g.P[:, 2] < 14) & (np.abs(g.P[:, 1]) < 50))[0]; d, i = C.cKDTree(g.P[k][:, :2]).query(cp[:, :2]); q = g.P[k][i]; assert np.percentile(d, 95) < 4, np.percentile(d, 95); o['다리 누름 점'] = dict(배밑=int((q[:, 2] < 2).sum()), 홈바닥=int((q[:, 2] >= 2).sum())); return q
def loads(g, case, wt=None):
    c = D['cases'][case]; F = np.zeros((g.nn, 3)); key = D['key']; inv = {v: k for k, v in key.items()}; a0 = lambda r: -(c['a']+np.cross(c['al'], np.asarray(r)-c['c'])); q, N = g.P, g.N; tail_F, tail_M = np.zeros(3), np.zeros(3); T0 = np.array([700., 0, ZT]); bat = [np.zeros(3), np.zeros(3)]; o_b = np.array([66., 0, 34.]); nose = [np.zeros(3), np.zeros(3)]; o_n = np.array([-21.25, 0, H]); un = 0
    floor = lambda x, w=13.: (N[:, 2] > .5) & (np.abs(q[:, 0]-x) < w) & (np.abs(q[:, 1]) < 40) & (q[:, 2] < (14 if x < 375 else 45))
    body_m = .3785; F += g.body(body_m/g.mass, a0((250, 0, 43))); g.acc = (body_m/g.mass, a0((250, 0, 43)))
    skip = {k: 0 for k in ()}
    its = {round(m, 7): 1 for k, r, m in D['masses']}
    for (k, r, m), nm in zip(D['masses'], D['names']):
        f = m*a0(r); r = np.array(r)
        if k[0] in 'tv' : tail_F += f; tail_M += np.cross(r-T0, f)
        elif k[0] == 'f':
            if nm.startswith('출력 몸통 ') : continue      # 자기 무게는 위에서
            if '배터리 6S' in nm: bat[0] += f; bat[1] += np.cross(r-o_b, f)
            elif r[0] < -20 and '배터리' not in nm: nose[0] += f; nose[1] += np.cross(r-o_n, f)
            else: F += g.patch(floor(np.clip(r[0], -5, 600)), f, (0, 0, 0), r)
    for n, r, f, m in c['L']:
        k = inv[n]
        if k[0] in 'tv': tail_F += f; tail_M += np.cross(r-T0, f)+m
        elif k == ('f', -30): nose[0] += f; nose[1] += np.cross(r-o_n, f)+m
        elif k[0] == 'f':      # 다리: 배 밑을 막대 윗면이 누름. 한 발로 닿는 경우는 다리 부품 해석의 누름·볼트 힘을 그대로
            pay = .5 if '짐' in case else 0.; nm = 'front' if r[0] < 200 else 'rear'; Lg = P['LEG'][nm]; x0, x1 = Lg['pad']; four = '끌림' in case and not case.startswith('한 발')
            if four and r[1] < 0: continue      # 두 발 힘은 y > 0 쪽에서 한꺼번에
            if four or case.startswith('한 발'):
                J = pickle.load(open(C.WORK/f'legforce{"4" if four else ""}{"f" if "앞으로" in case else ""}_{nm}_{pay}.pkl', 'rb')); cp = J['cp'][J['cf'] > 0]; cf = J['cf'][J['cf'] > 0]; F += g.fpoint(under(g, cp), np.stack([0*cf, 0*cf, cf], 1)); T = J['T']; fz = cf.sum(); f = f*(2 if four else 1)
                for s in (1, -1):
                    for bn, (bx, by, z0, z1, rr) in ((f'막대 볼트 {s}', (Lg['tb'], s*P['YB'], 5, 16, 3.4)), (f'귀 나사 {s}', (Lg['rows'][0], s*P['YS'], 9.4, 13.6, 2.4))):
                        t = max(T[bn], 0); fz -= t; ear = '귀' in bn; k_ = (np.hypot(q[:, 0]-bx, q[:, 1]-by) < rr) & (q[:, 2] > z0) & (q[:, 2] < z1) & (np.abs(N[:, 2]) < .5) if ear else (np.hypot(q[:, 0]-bx, q[:, 1]-by) < rr) & (q[:, 2] > z0) & (q[:, 2] < z1) & (N[:, 2] > .3); k_ = k_ if k_.sum() > 6 else (np.hypot(q[:, 0]-bx, q[:, 1]-by) < rr+2) & (q[:, 2] > -.5) & (q[:, 2] < z1) & (np.abs(N[:, 2]) > .3); assert k_.sum() > 6, bn
                        if t > 0: F += g.fpoint(q[k_], np.array([[0, 0, -t]])*g.W[k_][:, None]/g.W[k_].sum())
                assert abs(fz-f[2]) < .15*f[2], (nm, fz, f[2]); F += g.patch((N[:, 2] < -.9) & (q[:, 0] > x0) & (q[:, 0] < x1) & (np.abs(q[:, 1]) < P['HB']) & (q[:, 2] < 1), (f[0], f[1], f[2]-fz), (0, 0, 0), ((x0+x1)/2, 0, 0)); o['다리 볼트 '+nm] = {a: round(max(b, 0)) for a, b in T.items()}
            else: x0, x1 = P['LEG']['front' if r[0] < 200 else 'rear']['pad']; F += g.patch((N[:, 2] < -.9) & (q[:, 0] > x0) & (q[:, 0] < x1) & (np.abs(q[:, 1]) < P['HB']) & (q[:, 2] < 1), f, m, r)
    for k, r, m in c['extra']: f = m*a0(r); F += g.patch((N[:, 2] < -.9) & (np.abs(q[:, 0]-202) < 47) & (np.abs(q[:, 1]) < 33) & (q[:, 2] < 14), f, (0, 0, 0), r)      # 짐
    e = (q[:, 0] > 672) & (N[:, 0] < .5); F += g.patch(e, tail_F, tail_M, T0)
    for s_ in (22., 86.): w = (86-66)/64 if s_ == 22 else (66-22)/64; F += g.patch((N[:, 2] > .5) & (np.abs(q[:, 0]-s_) < 10) & (np.abs(q[:, 1]) < 26) & (q[:, 2] < 14), bat[0]*w, bat[1]*0, (s_, 0, 34.))
    screws = (np.abs(q[:, 0]+21.25) < 5) & (np.minimum(np.hypot(q[:, 0]+21.25, q[:, 1]), np.hypot(q[:, 0]+21.25, q[:, 2]-H)) < 5); F += g.patch(screws, nose[0], nose[1], o_n)
    for s in (1, -1):
        fp, mp = c['link'][('f', 266), ('pin', s)]; pin = np.array([P['CP']['x'], s*49, P['CP']['z']]); r = np.hypot(q[:, 0]-P['CP']['x'], q[:, 2]-P['CP']['z']); k = (np.abs(r-5.15) < .4) & (s*q[:, 1] > 36); f, got = g.bore(1, (P['CP']['x'], P['CP']['z']), 5.15, *sorted((s*46.5, s*52.6)), (fp[0], 0, fp[2]), (0, 0, 0), tol=.4); F += f; o['핀힘N'] = max(o.get('핀힘N', 0), round(float(np.hypot(fp[0], fp[2])), 1)); assert abs(np.linalg.norm(got)-np.hypot(fp[0], fp[2])) < .1*np.hypot(fp[0], fp[2])+.5, (got, fp)
    o['꼬리관끝'] = [tail_F.round(1).tolist(), (tail_M/1e3).round(2).tolist()]; o['합힘N'] = F.sum(0).round(1).tolist(); o['코'] = [nose[0].round(1).tolist(), (nose[1]/1e3).round(2).tolist()]; return F
o = {}
REG = {'코 나사 자리': lambda x: x[..., 0] < 0, '배터리 뚜껑 구멍 둘레': lambda x: (x[..., 0] > 0) & (x[..., 0] < 100) | (x[..., 0] > 128) & (x[..., 0] < 160), '몸통 1-2 이음 (고리)': lambda x: (x[..., 0] > 100) & (x[..., 0] < 128), '스파 통': lambda x: (x[..., 0] > 160) & (x[..., 0] < 205), '클램프·핀 자리': lambda x: (x[..., 0] > 205) & (x[..., 0] < 285), '몸통 2-3 이음': lambda x: (x[..., 0] > 283) & (x[..., 0] < 300), '몸통 3': lambda x: (x[..., 0] > 300) & (x[..., 0] < 461), '몸통 4 (꼬리관)': lambda x: x[..., 0] > 461}
def excl(x):      # 힘을 넣은 자리 바로 옆 (스파·핀 구멍 둘레 1.5 mm, 다리 막대 자리 밑면)
    return (np.hypot(x[:, 0]-X, x[:, 2]-Z) < 11.7) | (np.hypot(x[:, 0]-P['CP']['x'], x[:, 2]-P['CP']['z']) < 6.5) | ((np.abs(x[:, 0]+21.25) < 6) & (np.minimum(np.hypot(x[:, 0]+21.25, x[:, 1]), np.hypot(x[:, 0]+21.25, x[:, 2]-H)) < 6)) | (x[:, 0] > 628) | (np.abs(x[:, 1]) < 42) & (x[:, 2] < 14) & ((np.abs(x[:, 0]-22) < 13) | (np.abs(x[:, 0]-86) < 13)) | (np.min([np.hypot(x[:, 0]-a, x[:, 1]-b) for a, b in SCR] or [np.full(len(x), 1e9)], 0) < 4.) & (x[:, 2] > 50)
def joint(g, S):      # 이음 1-2 접착: 맞댄 면 (x 114) 과 고리 바깥 면에 걸리는 힘 / 넓이 (반지름 3 mm 평균)
    q = g.pts(); m = g.cov > .6; r = {}; Pq, Sq = q[m], S[m]; near = np.abs(Pq[:, 0]-J12) < 20; Pq, Sq = Pq[near], Sq[near]; tr = C.cKDTree(Pq)
    def tract(pt, n):
        i = tr.query_ball_point(pt, 3., workers=2); T = np.array([Sq[a].mean(0) if len(a) else np.zeros(6) for a in i]); M = np.empty((len(T), 3, 3))
        for k, (a, b) in enumerate(C.VOI): M[:, a, b] = M[:, b, a] = T[:, k]
        t = np.einsum('kij,kj->ki', M, n); sn = (t*n).sum(1); tau = np.linalg.norm(t-sn[:, None]*n, axis=1); return sn, tau, sn/2+np.hypot(sn/2, tau)
    dR, _ = g.ringtree.query(Pq); b = (np.abs(Pq[:, 0]-J12) < .3) & (dR > 2.2); pt = Pq[b][::3]; sn, tau, e = tract(pt, np.tile([1., 0, 0], (len(pt), 1))); j = e.argmax(); r['맞댄 면'] = dict(MPa=round(float(e[j]), 2), 안전율=round(float(C.S_BOND/e[j]), 2), 자리=pt[j].round(1).tolist())
    sn, tau, e = tract(g.ringP, g.ringN); j = e.argmax(); r['고리 면'] = dict(MPa=round(float(e[j]), 2), 안전율=round(float(C.S_BOND/e[j]), 2), 자리=g.ringP[j].round(1).tolist(), 평균전단=round(float(np.average(tau, weights=g.ringW)), 2)); return r
def ringpts(g):      # 고리 바깥 면 (접착 면) 점
    P_, N_, W_ = Q.surf_samples(*G['geo']['col1'], 1.5); yz = P_[:, 1:]-[0, 43.]; k = (np.abs(N_[:, 0]) < .3) & ((N_[:, 1:]*yz).sum(1) > 0); P_ = P_+N_*.07; g.ringtree = C.cKDTree(P_[k]); k &= np.random.default_rng(0).random(len(k)) < .3; g.ringP, g.ringN, g.ringW = P_[k], N_[k], W_[k]
SUB = {'꼬리 쪽 윗면·꼬리관 받침': ((405, 480), (-60, 60), (38, 75)), '뒤 뚜껑 구멍 뒤 모서리': ((340, 405), (-60, 60), (25, 95)), '뒤 뚜껑 구멍 앞 모서리': ((186, 240), (-60, 60), (55, 95)), '몸통 2-3 이음·뒤 다리 자리': ((262, 335), (-60, 60), (-2, 30)), '배터리 구멍 앞 모서리·코 나사': ((-40, 20), (-60, 60), (40, 95)), '핀 구멍·클램프 벽': ((250, 283), (30, 60), (50, 95)), '앞다리 안쪽 받침': ((82, 135), (15, 60), (-2, 35))}
def cutgeo(box):
    import manifold3d as m3, trimesh; V, F = G['geo']['body_pads']; (a, b), (c, d), (e, f) = box; m = m3.Manifold(m3.Mesh(V.astype(np.float32), F.astype(np.uint32))) ^ m3.Manifold.cube([b-a, d-c, f-e]).translate([a, c, e]); q = m3.Manifold.batch_boolean([t for t in m.decompose() if t.volume() > 300], m3.OpType.Add).to_mesh(); return np.asarray(q.vert_properties)[:, :3].astype(float), np.asarray(q.tri_verts)
def sub(g0, U, REC, names, R, hs=(2., 1.5), TF=None):
    """거친 온 몸통 결과의 변위를 자른 면에 주고, 센 자리만 잔 칸으로 다시. 상자 안에 걸리는 바깥 힘 (다리 누름·볼트, 장비 무게, 자기 무게) 과 스파 받침 스프링도 그대로 넣음 (12-24 독립 검사: 전에는 빠져 있었음). (칸을 줄여도 값이 그대로면 진짜, 계속 커지면 모서리 특이점)."""
    out = {}
    for nm, box in SUB.items():
        V, F = cutgeo(box); out[nm] = {}
        for h in hs:
            g = Q.Grid(V, F, h=h, walls=walls, rho=rho, solid=solid, tubes=[(0, (0., ZT), 10., 11.2)], name=nm, ); on = np.zeros(len(g.P), bool)
            for ax in range(3):
                for v in box[ax]: on |= (np.abs(g.P[:, ax]-v) < 1e-2) & (np.abs(g.N[:, ax]) > .99)
            pt, kw = g.P[on], 3e3*g.W[on]; i, s_ = g0.locate(pt); Nq = Q.shp(s_)[0]; g.spring(pt, kw); rs = np.hypot(g.P[:, 0]-X, g.P[:, 2]-Z); ds = np.stack([g.P[:, 0]-X, 0*rs, g.P[:, 2]-Z], 1)/np.maximum(rs, 1e-6)[:, None]; ks = ~on & (np.abs(rs-10.2) < .3) & ((ds*g.N).sum(1) < -.7) & (np.abs(g.P[:, 1]) < 52.6)
            if ks.any(): g.spring(g.P[ks], 300*g.W[ks], ds[ks]); g.spring(g.P[ks], .5*g.W[ks])
            g.solve_setup(); FF = []; dm = lambda x: np.min([np.abs(x[:, a]-v) for a in range(3) for v in box[a]], 0)
            for k, u in zip(names, U):
                if nm in R[k]['고를']:
                    ub = np.einsum('ma,max->mx', Nq, u[g0.con[i]]); f = g.fpoint(pt, ub*kw[:, None]); pr, fr, ac = REC[k]; ins = np.all([(pr[:, a] > box[a][0]+1e-3) & (pr[:, a] < box[a][1]-1e-3) for a in range(3)], 0); f += g.body(*ac)
                    if ins.any(): f += g.fpoint(pr[ins], fr[ins])
                    if TF is not None:      # 상자 속 뚜껑 나사 힘
                        for (sx, sy), fs in zip(SCR, TF[names.index(k)]):
                            if box[0][0]+4 < sx < box[0][1]-4 and box[1][0]+4 < sy < box[1][1]-4 and box[2][1] > 60: m_ = scr_patch(g, sx, sy, False); f += g.fpoint(g.P[m_], fs[None]*g.W[m_][:, None]/g.W[m_].sum())
                    FF.append((k, f))
            UU = g.solve(np.array([f for _, f in FF])); g.S.free()
            for (k, _), u in zip(FF, UU): S = g.stress(u); r = Q.hot(g, S, (1, 0, 0), lambda x: excl(x) | (dm(x) < 5)); out[nm].setdefault(k, {})[f'칸 {h}'] = r; print('  ', nm, h, k, {a: (b['MPa'], b['안전율'], b['자리'], b['한점꼭대기MPa']) for a, b in r.items()})
    return out
if __name__ == '__main__':
    h = float(sys.argv[1]) if len(sys.argv) > 1 else 3.; import fea_global as FG; D['names'] = FG.names(); assert len(D['names']) == len(D['masses']), (len(D['names']), len(D['masses']))
    g = grid(h); ringpts(g); sup = supports(g); g.solve_setup(); names = list(D['cases']); FF = []; OO = {}
    REC = {}
    for k in names: o.clear(); g.rec = []; FF.append(loads(g, k)); REC[k] = (np.concatenate([a_ for a_, _ in g.rec]), np.concatenate([b_ for _, b_ in g.rec]), g.acc); g.rec = None; OO[k] = dict(o); print(k, dict(o))
    U = g.solve(np.array(FF)); R = {}; surf = g.P[::max(1, len(g.P)//60000)]; page = {}
    TF = getattr(g, 'tf', None); UL = getattr(g, 'Um', None)
    for ic, (k, u) in enumerate(zip(names, U)):
        S = g.stress(u); r = dict(하중=OO[k], 부위={n: Q.hot(g, S, (1, 0, 0), excl, only=f) for n, f in REG.items()}, 이음12_접착=joint(g, S), 최대변위mm=round(float(np.linalg.norm(u, axis=1).max()), 2)); R[k] = r
        if TF is not None: t_ = TF[ic]; r['뚜껑 나사 힘 N'] = {f'{a[0]:.0f},{a[1]:.0f}': [round(float(np.hypot(b[0], b[1]))), round(float(b[2]))] for a, b in zip(SCR, t_)}; r['뚜껑'] = Q.hot(g.mate, g.mate.stress(UL[ic]), (1, 0, 0), lambda x: np.min([np.hypot(x[:, 0]-a, x[:, 1]-b) for a, b in SCR], 0) < 4.2); print('  나사 최대 [옆, 당김]', np.hypot(t_[:, 0], t_[:, 1]).max().round(), t_[:, 2].max().round(), t_[:, 2].min().round(), '뚜껑', {a: (b['MPa'], b['안전율'], b['자리']) for a, b in r['뚜껑'].items()})
        print('\n'+k, r['최대변위mm']); [print('  ', n, {a: (b['MPa'], b['안전율'], b['자리'], b['한점꼭대기MPa']) for a, b in v.items()}) for n, v in r['부위'].items()]; print('  ', r['이음12_접착'])
        a, b = C.measure(S, (1, 0, 0)); m = g.skin & (g.cov > .6); q = g.pts()[m]; sf = np.minimum(C.S_IN/np.maximum(a[m], .05), C.S_LAY/np.maximum(b[m], .05)); page[k] = (q.astype(np.float32), sf.astype(np.float32), u)
    # 자리마다 가장 나쁜 경우 2개 + 하드 랜딩만 잔 칸으로
    for k in names: R[k]['고를'] = []
    for nm, box in SUB.items():
        f = lambda x: np.all([(x[..., a] > box[a][0]+5) & (x[..., a] < box[a][1]-5) for a in range(3)], 0); w = {k: float(np.sort(page[k][1][f(page[k][0])])[:50].mean()) for k in names}
        for k in sorted(w, key=w.get)[:3]: R[k]['고를'].append(nm)
    g.S.free(); SB = sub(g, U, REC, names, R, TF=TF) if '--no-sub' not in sys.argv else {}
    pickle.dump(dict(page=page, X=g.X, names=names), open(C.WORK/(f'var_{VAR}.pkl' if VAR else f'body_{h}.pkl'), 'wb')); f = C.ROOT/'results_2m/fea_body.json'; VAR and print('부피', g.mass, '벽 g', float(((g.Ee > 1e3)*g.cov).sum()*g.d**3*.00124)); J = json.loads(f.read_text(encoding='utf8')) if f.exists() else {}; J[f'칸 {h} mm'+(' 고침: '+VAR if VAR else '')] = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), git=P['git'], 뜻=__doc__, 마디=g.nn, 경우=R, 부분확대=SB); f.write_text(json.dumps(C.clean(J), ensure_ascii=False, indent=1), encoding='utf8')
