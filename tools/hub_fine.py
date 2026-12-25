"""붐 허브의 센 자리를 0.5 mm 칸으로 다시 풀어 1.5 mm 읽기와 견줌. 자른 면 = 저장된 1.5 mm 풀이의 변위, 상자 속 힘·스프링 = 허브 풀이와 같은 것.
python tools/hub_fine.py <꼬리표> <칸 mm> <x0:x1:y0:y1:z0:z1> ... @ "<경우>" ...   ($FEA_WORK/u_hub<꼬리표>.pkl) -> results_2m/hub_fine.json"""
import sys, json, pickle, datetime, numpy as np; TAG, hf, *A = sys.argv[1:]; hf = float(hf); BX, CS = A[:A.index('@')], A[A.index('@')+1:]; sys.argv = ['x', 'none']
import fea_grid as Q, fea_core as C, fea_surf as SF, fea_local as FL, manifold3d as m3
src = open(C.ROOT/'tools/fea_boxread.py', encoding='utf8').read(); ns = dict(np=np, C=C, SF=SF); exec(src[src.index('LIM = {'):src.index('R = {}; TB')], ns); LIM, kinds = ns['LIM'], ns['kinds']
class Stop(Exception): pass
ARG, SPR, FP = [], [], []; G0 = Q.Grid; i0, sp0, fp0, so0, se0 = G0.__init__, G0.spring, G0.fpoint, G0.solve, G0.solve_setup      # 허브 함수를 그대로 돌리되 풀지 않고 도형·스프링·힘만 받아 적음
def init(g, V, F, **k): ARG.append((g, V, F, k)); i0(g, V, F, **k)
def spring(g, p, w, d=None): SPR.append((p, w, d)); return sp0(g, p, w, d) if d is not None else sp0(g, p, w)
def fpoint(g, p, f): FP.append((np.array(p), np.array(f))); return fp0(g, p, f)
def solve(g, F): raise Stop
G0.__init__, G0.spring, G0.fpoint, G0.solve, G0.solve_setup = init, spring, fpoint, solve, lambda g: None
try: FL.hub(1.5)
except Stop: pass
G0.__init__, G0.spring, G0.fpoint, G0.solve, G0.solve_setup = i0, sp0, fp0, so0, se0; g, V, F, kw = ARG[0]
z = pickle.load(open(C.WORK/f'u_hub{TAG}.pkl', 'rb')); assert np.allclose(z['grid']['X'], g.X); assert len(FP) == 2*len(z['names']), (len(FP), len(z['names'])); ix = [z['names'].index(c) for c in CS]
B = FL.P['hub']; X, Z = FL.p['sparX'], FL.p['sparZ']; dS = lambda x: np.min([np.hypot(x[:, 0]-s, x[:, 1]-B['sy']) for s in B['screws']], 0); ex = lambda x: (dS(x) < 4.5) | (np.hypot(x[:, 0]-X, x[:, 2]-Z) < 11.2); ZN = {'뺀 자리: 나사 둘레 r 1.9~4.5 진짜 겉면': lambda x: (dS(x) > 1.9) & (dS(x) < 4.5), '뺀 자리: 스파 통 구멍 r<11.2 진짜 겉면': lambda x: (np.hypot(x[:, 0]-X, x[:, 2]-Z) < 11.2) & (dS(x) > 1.9)}; J = {}      # 12-26: 힘·받침을 바로 준 곳이라 판정에는 안 쓰지만 값은 따로 찍음
for b in BX:
    q = [float(v) for v in b.split(':')]; bx = [(q[2*i], q[2*i+1]) for i in range(3)]; (x0, x1), (y0, y1), (z0, z1) = bx; m = (m3.Manifold(m3.Mesh(V.astype(np.float32), F.astype(np.uint32))) ^ m3.Manifold.cube([x1-x0, y1-y0, z1-z0]).translate([x0, y0, z0])).to_mesh()
    gf = Q.Grid(np.asarray(m.vert_properties)[:, :3].astype(float), np.asarray(m.tri_verts), **{**kw, 'h': hf, 'n': 6, 'name': f'칸 {hf}'}); on = np.zeros(len(gf.P), bool); ins = lambda p, e=1e-3: np.all([(p[:, a] > bx[a][0]+e) & (p[:, a] < bx[a][1]-e) for a in range(3)], 0)
    for a in range(3):
        for v in bx[a]: on |= (np.abs(gf.P[:, a]-v) < 1e-2) & (np.abs(gf.N[:, a]) > .99)
    pt, w = gf.P[on], 3e4*gf.W[on]; i, s = g.locate(pt); Nq = Q.shp(s)[0]; gf.spring(pt, w); ns_ = 0
    for p, k, d in SPR:
        k = np.broadcast_to(k, len(p)); j = ins(p); ns_ += int(j.sum())
        if j.any(): gf.spring(p[j], k[j], d[j]) if d is not None else gf.spring(p[j], k[j])
    FF = []; nf = 0
    for t in ix:
        ub = np.einsum('ma,max->mx', Nq, z['U'][t][g.con[i]].astype(float)); f = gf.fpoint(pt, ub*w[:, None])
        for p, v in FP[2*t:2*t+2]:
            j = ins(p); nf += int(j.sum())
            if j.any(): f = f+gf.fpoint(p[j], v[j])
        FF.append(f)
    br = gf.bridge(); print('상자', b, '칸', len(gf.ck), '틈을 이은 칸', len(br), '스프링 점', ns_, '힘 점', nf, flush=True); gf.solve_setup(); UU = gf.solve(np.array(FF)); gf.S.free(); kd = kinds(gf); tr = C.cKDTree(gf.P); inn = __import__('read_range').inside(gf.P, gf.N, bx, 3)[0]; __import__('read_range').note(gf.P, gf.N, gf.W, bx, inn, ex, f'허브 {hf}')      # 살을 자른 면에서만 3 mm 를 둠
    for c, t, u in zip(CS, ix, UU):
        FS = SF.field(gf, u, None, False); r = {'1.5': SF.hot(g, z['U'][t].astype(float), (0, 1, 0), ex, inn), f'{hf}': SF.hot(gf, u, (0, 1, 0), ex, inn, FS=FS)}
        for k, n in enumerate(('평벽', '모서리', '구멍')): r[n] = SF.hot(gf, u, (0, 1, 0), ex, lambda x, k=k: inn(x) & (kd[tr.query(x, workers=2)[1]] == k), FS=FS)
        for n, z_ in ZN.items(): q_ = SF.hot(gf, u, (0, 1, 0), None, lambda x, z_=z_: inn(x) & z_(x), FS=FS); r.update({n: q_} if q_ else {})
        J[f'{b} | {c}'] = r; [print('허브잔칸 |', b, '|', c, '|', n, '|', [(v['안전율'], v['자리'], '의심' if v.get('의심') else '') for v in d.values()], '|', LIM.get(n), flush=True) for n, d in r.items()]
(C.ROOT/'results_2m/hub_fine.json').write_text(json.dumps(C.clean(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻=__doc__, 값=J)), ensure_ascii=False, indent=1), encoding='utf8')
