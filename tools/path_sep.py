"""옆벽 안팎 휨의 원인 가르기 (12-25): 형상 하나 (몸통 격자 3 mm) 에 하중만 바꿔 한 번에 풂. python tools/path_sep.py [칸 mm]
스파-날개: 붙음 / 미끄러짐.  뿌리판: 지금 / R = x 172~195, 255~275 에서만 닿음.  다리 받침: 지금 / E = 누름 자리를 |y| 40~45 로.  버팀대: 없음 / S1 (x 163, z 62) / S2 (+ x 222, z 60).
잣대: 옆벽이 안으로 휜 거리 mm, 벽 속 막 + 휨 응력 MPa (겉면 읽기 아님: 벽 두께를 따라 직선을 맞춘 값). 버팀대와 뿌리판 힘은 겹치기 (선형) 로 같이 풂."""
import sys, pathlib; sys.path.insert(0, 'tools'); sys.argv = [sys.argv[0]]+(sys.argv[1:] or ['3']); ARGV = list(sys.argv); import fea_body as B, numpy as np, pickle, json, root_contact as RC, fea_core as C, fea_grid as Q, fea_surf as SF, functools; print = functools.partial(print, flush=True); RC.print = print; import time; t0 = time.time()
B.RC = RC; D, P, G = B.D, B.P, B.G; h = float(sys.argv[1]); import fea_global as FG; D['names'] = FG.names(); g = B.grid(h); B.supports(g); W1 = C.WORK; WE = W1/'E'; WE.mkdir(exist_ok=True)
LG = pickle.load(open(W1/'legs.pkl', 'rb'))
for k, J in LG.items():      # E: 누름 점을 같은 쪽 |y| 40~45 로 옮기고, 합힘과 앞뒤 축 모멘트가 그대로가 되게 좌우 몫을 고침 (틀을 다시 푼 것이 아님 = 어림)
    p, f = J['cp'].copy(), J['cf'].copy(); s = np.where(p[:, 1] >= 0, 1., -1.); M0 = (p[:, 1]*f).sum(); F0 = f.sum(); T = J['T']
    p[:, 1] = s*(40+5*np.clip(np.abs(p[:, 1])/44, 0, 1)); a = [(f[s == q].sum(), (p[s == q, 1]*f[s == q]).sum()) for q in (1, -1)]
    if k[1][1]:
        tb = {b: v for b, v in T.items() if v > 0}; Fz = F0-sum(tb.values()); Mx = M0-sum(v*(B.P['YB'] if '바깥' in b else B.P['YS'])*(-1 if b.endswith('-1') else 1) for b, v in tb.items()); y1 = a[0][1]/max(a[0][0], 1e-9); y2 = a[1][1]/a[1][0] if a[1][0] > 1e-6 else -42.; c1 = (Mx-Fz*y2)/(y1-y2); c2 = Fz-c1; T = {b: 0. for b in T}
        if c2 < 0: c1 = (Mx+Fz*B.P['YB'])/(y1+B.P['YB']); T['바깥 나사 -1'] = c1-Fz; c2 = 0
        if a[1][0] < 1e-6 and c2 > 0: j = np.argmin(np.abs(p[:, 1])); c2 = 0
        f = np.where(s > 0, f*c1/max(a[0][0], 1e-9), f*c2/max(a[1][0], 1e-9))
    LG[k] = dict(J, cp=p, cf=f, T=T)
pickle.dump(LG, open(WE/'legs.pkl', 'wb'))
PA = RC.patches(g, G, P['CP']); xe, xc = RC.XE, RC.XC; RC.XE, RC.XC = (172., 195., 255., 275.), (183., 225., 265.); 
def pat2():      # R 자리: 가운데 칸 (195~255) 은 뺌
    return [q for q in RC.patches(g, G, P['CP']) if 'x225' not in q[0] and q[0] != '클램프']
PB = pat2(); RC.XE, RC.XC = xe, xc; g.solve_setup(); PT = PA+PB; nA = len(PA); print('자리', [(q[0], q[1], np.round(q[4], 1).tolist()) for q in PB[:4]])
def pair(x, z):      # 버팀대: 두 옆벽 안쪽 면 지름 10 자리에 벌리는 힘 1 N
    F = np.zeros((g.nn, 3))
    for s in (1, -1):
        m = (np.hypot(g.P[:, 0]-x, g.P[:, 2]-z) < 6) & (s*g.P[:, 1] > 44) & (s*g.N[:, 1] < -.8); assert m.sum() > 5, (x, z, m.sum()); F += g.fpoint(g.P[m], np.array([[0, s*1., 0]])*g.W[m][:, None]/g.W[m].sum())
    return F
ST = [pair(163., 62.), pair(222., 60.)]
A0 = RC.flex(g, PT); T = np.array([RC.pforce(g, q, 1.) for q in PT]); US = g.solve(np.array(ST)); css = np.einsum('iab,jab->ij', US, np.array(ST)); cps = np.einsum('iab,jab->ij', T, US); ks = 28.27*120e3/99
def strut(n):      # 버팀대 n 개일 때 뿌리판 무름이 주는 만큼
    if not n: return A0, None
    X = np.linalg.inv(css[:n, :n]+np.eye(n)/ks); return A0-cps[:, :n]@X@cps[:, :n].T, X
def root(f, U, lk, PS, N):      # 날개 1 뿌리와 클램프·핀 (뼈대 모델): 껍질 / 스파의 축힘 N, 휨 N m, 비틀림 N m (|y| 40~110 에서 가장 큼), 핀 힘 N
    o = {}; q = f.forces(U)
    for (a, b, sec, m, nm), (f0, f1) in zip(f.el, q):
        ya, yb = f.X[a][1], f.X[b][1]; s = '+' if ya+yb > 0 else '-'
        if (nm == '날개 껍질' or nm.startswith('안쪽 스파')) and 40 < abs(ya+yb)/2 < 110:
            k = ('껍질' if nm == '날개 껍질' else '스파')+s; v = [f0[0], np.hypot(f0[4], f0[5])/1e3, abs(f0[3])/1e3, np.hypot(f0[1], f0[2])]; w = o.setdefault(k, [0., 0., 0., 0.])
            o[k] = [v[0] if abs(v[0]) > abs(w[0]) else w[0]]+[max(x, y) for x, y in zip(w[1:], v[1:])]
    for (a, b), (F, M) in lk.items():
        if isinstance(b, tuple) and b[0] == 'pin' or isinstance(a, tuple) and a[0] == 'pin': o[f'핀 {a}->{b}'] = list(F)+[float(np.hypot(F[0], F[2]))]
    o['클램프 당김 +/-'] = [float(v) for q_, v in zip(PS, N) if q_[0] == '클램프']; return {k: np.round(np.array(v, float), 1).tolist() for k, v in o.items()}
def pins(lk):      # 핀이 구멍을 누르는 힘 (fea_body.loads 와 같음)
    F = np.zeros((g.nn, 3)); q = P['CP']
    for s in (1, -1): fp = lk[('f', 266), ('pin', s)][0]; F += g.bore(1, (q['x'], q['z']), 5.15, *sorted((s*46.5, s*52.6)), (fp[0], 0, fp[2]), (0, 0, 0), tol=.4)[0]
    return F
@functools.lru_cache(None)
def base(k, lg):      # 하중 중 뼈대 풀이와 상관없는 부분: 한 번만 만듦
    c = D['cases'][k]; c.pop('side', None); C.WORK = W1 if lg == '-' else WE; B.o.clear(); f = B.loads(g, k)-pins(c['link']); C.WORK = W1; print('바탕 하중', k, lg, B.o.get('다리 힘 점검'), f'{time.time()-t0:.0f}s'); return f
NS = (0, 1, 2) if '--버팀' in ARGV else (0,); RT = ('-', 'R', 'C0.3', 'C0.5', 'C0.8')      # C틈 = x 252~266 (클램프 바로 앞) 에서만 닿고 나머지 뿌리판은 그만큼 더 비움 (12-25: 스파가 양 날개를 묶을 때 앞쪽 판이 옆벽을 380 N 으로 누르던 길이 끊김)
LD = {'앞으로': '네 발 15.6 g + 앞으로 끌림 0.4 + 짐', '곧게': '네 발 15.6 g 곧게 + 짐', '뒤로': '네 발 15.6 g + 뒤로 끌림 0.4 + 짐', '옆': '네 발 15.6 g + 옆 끌림 0.4 + 짐'}; lk0 = {k: dict(D['cases'][k]['link']) for k in LD.values()}; runs, FF = [], []
for sp in ('붙음', '미끄러짐'):
    bm = RC.beam(sp != '붙음')
    for ln, k in LD.items():
        L_ = RC.forces(D, k); RC._LAST[:] = [None]*3; R_, H_, u_ = RC._part(bm, PT, L_)
        for ns in NS:
            AS, X = strut(ns)
            for rt in RT:
                ix = list(range(nA)) if rt != 'R' else [i for i, q in enumerate(PA) if q[0] == '클램프']+list(range(nA, len(PT))); PS = [PT[i] for i in ix]; jx = ix+[len(PT)]; RC._LAST[:] = [bm, L_, (R_[:, jx], H_[ix], u_[:, jx])]; lk, N, re = RC.solve(bm, PS, AS[np.ix_(ix, ix)], L_, gap=np.array([float(rt[1:]) if rt[0] == 'C' and q[0] != '클램프' and not 252 < q[4][0] < 266 else 0. for q in PS]), rel=.7 if rt[0] != 'C' else max(0, .7-float(rt[1:]))); gap = RC.solve.gap; bj = root(bm, RC.solve.U, lk, PS, N)
                for lg in ('-', 'E'):
                    f = base(k, lg)+pins(lk)+sum(v*T[i] for i, v in zip(ix, N) if v > .5); runs.append(dict(스파=sp, 하중=ln, 버팀=ns, 뿌리=rt, 다리=lg, 미는힘={f'{q[0]} {q[1]:+d}'.replace('뿌리판 ', ''): round(float(v)) for q, v in zip(PS, N) if v > .5}, 뼈대=bj, 클램프벌어짐=[round(float(v), 2) for q, v in zip(PS, gap) if q[0] == '클램프'], X=X)); FF.append(f)
            print(f'하중 만듦 {len(FF)}/{len(LD)*2*len(NS)*len(RT)*2}  {time.time()-t0:.0f}s')
print('풀 하중', len(FF)); U = []; NB = 24 if Q.GPU else 6
for a in range(0, len(FF), NB): U += list(g.solve(np.array(FF[a:a+NB]))); print(f'풂 {len(U)}/{len(FF)}  {time.time()-t0:.0f}s')
np.savez(W1/f'path_sep_{h}.npz', U=np.array(U, 'f4'), US=np.array(US, 'f4')); pickle.dump(runs, open(W1/f'path_sep_{h}.pkl', 'wb'))      # 읽기가 멈춰도 다시 안 풀게
xs, zs = np.arange(100, 306, 5.), np.arange(18, 78, 5.); xx, zz = [v.ravel() for v in np.meshgrid(xs, zs, indexing='ij')]; yy = np.array([49.7, 50.3, 51., 51.7, 52.3]); WL = {}
for s in (1, -1):
    p = np.stack([np.repeat(xx, 5)+.3, s*np.tile(yy, len(xx)), np.repeat(zz, 5)+.3], 1); ok = (SF.mat(g, p) >= 0).reshape(-1, 5); i, _ = g.locate(p); far = (np.abs(p-g.cx[i]).max(1) > g.h/2*1.001).reshape(-1, 5); WL[s] = (p, ~far.any(1))
def wall(u):
    r = {}
    for s in (1, -1):
        p, ok = WL[s]; S = SF.at(g, u, p); S = np.asarray(S).reshape(-1, 5, 6); t = yy-51; m = S.mean(1); b = np.einsum('t,ntk->nk', t, S)/(t**2).sum()*1.5
        for nm, a0, a1 in (('스파앞 125~170', 125, 170), ('창 190~250', 190, 250), ('뒤 250~300', 250, 300)):
            q = ok & (xx >= a0) & (xx <= a1); sx = np.maximum(m[:, 0]+b[:, 0], m[:, 0]-b[:, 0]); v = np.where(q, sx, -9); j = v.argmax(); bz = np.where(q, np.abs(b[:, 2]), -9); r[f'{nm} {"+" if s > 0 else "-"}'] = [round(float(v[j]), 1), [float(xx[j]), float(zz[j])], round(float(bz.max()), 1)]
    return r
def dis(u, q): i, s = g.locate(np.array([q])); return (Q.shp(s)[0][0]@u[g.con[i[0]]])
blk = np.stack([v.ravel() for v in np.meshgrid(np.arange(134, 142, 1.5), np.arange(33, 38, 1.5), [17., 18., 19.], indexing='ij')], 1)
UJ = np.asarray(US); OUT = []
for r, u in zip(runs, U):
    u = np.asarray(u, float); n = r['버팀']; X = r.pop('X'); 
    if n: s_ = -X@np.array([(ST[i]*u).sum() for i in range(n)]); u = u+np.einsum('i,iab->ab', s_, UJ[:n]); r['버팀힘N'] = np.round(-s_).tolist()
    r['좌우좁아짐mm'] = {f'x{x:.0f} z{z:.0f}': round(float(dis(u, [x, 51., z])[1]-dis(u, [x, -51., z])[1]), 2) for x, z in ((150, 50), (150, 65), (163, 55), (220, 50), (220, 63), (235, 50))}; r['벽'] = wall(u); r['다리 덩이 위 당김'] = round(float(max(np.asarray(SF.at(g, u, blk*[1, s, 1]))[:, 0].mean() for s in (1, -1))), 1); OUT.append(r)
json.dump(C.clean(OUT), open(W1/f'path_sep_{h}.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
for r in OUT: print(r['스파'], r['하중'], '버팀', r['버팀'], '뿌리', r['뿌리'], '다리', r['다리'], '|', r['좌우좁아짐mm'], '| 벽', {k: (v[0], v[1], v[2]) for k, v in r['벽'].items()}, '| 덩이', r['다리 덩이 위 당김'], '| 미는힘', r['미는힘'], r['클램프벌어짐'], r.get('버팀힘N'), '| 뼈대', r['뼈대'] if r['다리'] == '-' else '')
