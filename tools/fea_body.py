"""구조 해석 2단계: 몸통 4조각 + 이음고리 + 꼬리관 (접착해 붙은 한 덩어리) 격자 유한요소. python tools/fea_body.py [칸 mm] -> results_2m/fea_body.json
힘 = fea_global 의 경우마다: 부품 무게 x 가속도 (끈 다리·바닥·코 나사 자리), 날개 핀 힘, 꼬리관 끝 힘, 다리 자리 (배 밑 누름). 스파 통 구멍 = 스프링 받침 (양쪽 다 받는 선형 접촉)."""
import os, pathlib, fea_core as C, fea_grid as Q, fea_surf as SF, numpy as np, pickle, json, datetime, sys, functools
if Q.GPU: import fea_gpu; SF.at, SF.thick = fea_gpu.at, fea_gpu.thick      # 겉면 읽기도 GPU 로 (같은 답)
print = functools.partial(print, flush=True); G = pickle.load(open(C.WORK/'geom.pkl', 'rb')); D = pickle.load(open(C.WORK/'global.pkl', 'rb')); P = G['meta']; p = P['p']; X, Z = p['sparX'], p['sparZ']; H = p['trZ']; ZT = P['VT']['ZT']; J12, J23 = P['BCUT'][1:3]; import make_v3 as MV; LAND = {**C.LAND, **C.REAL}
if 'seat' not in G:      # 12-25: 클램프 받침 22 (옆벽 안쪽에 접착, PETG 100 %) 도 몸통에 붙여 같이 풂
    import manifold3d as _m3; _m = lambda v, f, s=1: _m3.Manifold(_m3.Mesh((np.asarray(v)*[1, s, 1]).astype(np.float32), np.asarray(f)[:, ::s].astype(np.uint32))); _b = _m(*G['geo']['body_pads'])
    for _s in (1, -1): _c = _m(*G['geo']['cl_base'], _s); assert _c.volume() > 0; _b = _b+_c+_c.translate([0, _s*.12, 0])+_c.translate([0, 0, .12])
    _q = _b.to_mesh(); G['geo']['body_pads'] = (np.asarray(_q.vert_properties)[:, :3].astype(float), np.asarray(_q.tri_verts)); G['seat'] = 1
if os.environ.get('RIB'):      # 이음 2-3 앞 안쪽 테 견줌: RIB=자리x,높이
    import manifold3d as _m3; _x, _h = map(float, os.environ['RIB'].split(',')); _b = _m3.Manifold(_m3.Mesh(G['geo']['body_pads'][0].astype(np.float32), G['geo']['body_pads'][1].astype(np.uint32))); _r = MV.rib23(p, _x, _h)-_b; print('테', _x, _h, '더한 mm3', round(_r.volume())); _q = (_b+MV.rib23(p, _x, _h)).to_mesh(); G['geo']['body_pads'] = (np.asarray(_q.vert_properties)[:, :3].astype(float), np.asarray(_q.tri_verts))
seatbox = lambda x: (x[:, 0] > 252.5) & (x[:, 0] < 282.7) & (np.abs(x[:, 1]) < 49.5) & (np.abs(x[:, 1]) > 37) & (x[:, 2] > 33) & (x[:, 2] < 85)
TUBES = [(0, (0., ZT), 10., 11.2)]+[(0, (s*MV.J23['rod'][0], MV.J23['rod'][1]), -1., 1.75, *MV.J23['hx']) for s in (1, -1)]+[(0, (s*y_, z_), -1., 1.75, a_, b_) for y_, z_, a_, b_ in MV.RODS for s in (1, -1)]      # 꼬리관, 이음 2-3 맞춤 봉 Ø4 (반지름 1.75 + 작은 칸 반 = 2.0)
def walls(q): x = q[:, 0]; c1, c2, c3 = P['BCUT'][1:4]; return np.select([(x >= c1-18) & (x < c1+20), (x >= c1-24) & (x < 200), (x >= 252) & (x < 281), x < c2, x < c3], [3, 2, 2, 1, 2], 3).astype(float)      # = make_v3.body_walls
def legbox(q): return np.any([(q[:, 0] > a) & (q[:, 0] < b) & (q[:, 2] > c) & (q[:, 2] < d) for a, b, c, d in MV.LEGBOX], 0)
inrod = lambda q: np.any([np.zeros(len(q), bool)]+[(q[:, 0] > a-4) & (q[:, 0] < b) & (np.abs(np.abs(q[:, 1])-y) < 4.2) & (np.abs(q[:, 2]-z) < 5.5) for y, z, a, b in MV.RODS], 0)      # 카본 봉 둘레 살 (꽉 채움)
inear = lambda q: np.any([np.zeros(len(q), bool)]+[(q[:, 0] > a) & (q[:, 0] < b) & (np.abs(q[:, 1]) > c) & (np.abs(q[:, 1]) < d) & (q[:, 2] > e) & (q[:, 2] < f) for a, b, c, d, e, f in MV.EARSOLID], 0)      # 다리 안쪽 나사 구멍 둘레 (꽉 채움)
inseat = lambda q: (q[:, 0] > MV.SEATSOLID[0]) & (q[:, 0] < MV.SEATSOLID[1]) & (np.abs(q[:, 1]) > MV.SEATSOLID[2]) & (q[:, 2] > MV.SEATSOLID[3]) & (q[:, 2] < MV.SEATSOLID[4]) & bool(MV.PADS)
inpad = lambda q: np.any([np.zeros(len(q), bool)]+[(q[:, 0] > a) & (q[:, 0] < b) & (np.abs(q[:, 1]) > y) & (q[:, 2] > c) & (q[:, 2] < d) for a, b, y, c, d in MV.padzone()], 0)      # 옆벽 덧댐 (make_v3.PADS)
WZ = __import__('make_v3').WALL3; _w0 = walls
def walls(q):      # 12-24: 약한 곳만 벽 3줄 (make_3mf 수정 상자와 같은 자리)
    w = _w0(q); m = np.zeros(len(q), bool)
    for x0, x1, yh, z0, z1 in WZ: m |= (q[:, 0] >= x0) & (q[:, 0] < x1) & (q[:, 2] >= z0) & (q[:, 2] <= z1)
    m |= inpad(q)
    return np.where(legbox(q), 4., np.where(m, 3., w)) if 'oldwalls' not in VAR else w
def rho(q): x = q[:, 0]; return np.where(legbox(q), .4, np.where(inpad(q), max(MV.PADF, .15), np.where(((x > 164) & (x < 200)) | ((x > 252) & (x < 281)), .15, .05)))
J34_ = MV.TAILB
inls = lambda q: np.any([np.zeros(len(q), bool)]+[(q[:, 0] > a) & (q[:, 0] < b) & (np.abs(q[:, 1]) > c) & (np.abs(q[:, 1]) < d) & (q[:, 2] > e) & (q[:, 2] < f) for a, b, c, d, e, f in P.get('LIDSOLID', ())], 0)      # 배터리 뚜껑 나사 받침 속 (꽉 채움, 도형 파일의 meta)
def solid(q): x = q[:, 0]; return inls(q) | ((x > J12-MV.RING12['a']) & (x < J12+MV.RING12['b'])) | ((x > J23-9) & (x < J23+8)) | ((x > MV.SOLID23[0]) & (x < MV.SOLID23[1]) & (np.abs(q[:, 1]) > MV.SOLID23[2]) & (q[:, 2] > MV.SOLID23[3]) & (q[:, 2] < MV.SOLID23[4])) | ((x > J34_) & (x < 473)) | inear(q) | seatbox(q) | inseat(q) | inrod(q) | (inpad(q) & (MV.PADF > .99)) | ((x > MV.CONNPAD[0]) & (x < MV.CONNPAD[1]) & (np.abs(q[:, 1]) > MV.CONNPAD[2]) & (q[:, 2] > MV.CONNPAD[3]) & (q[:, 2] < MV.CONNPAD[4]))      # 고리·입술이 겹쳐 붙은 곳 = 거의 속이 참
TRUE = [(10., 11.), (0., 2.), (0., 2.)]+[(0., 2.)]*(2*len(MV.RODS))      # 관의 진짜 안·바깥 반지름 (꼬리관 Ø22/20, 봉 Ø4)
LAY = (0, .4) if '--껍질벽' not in sys.argv else None; LAYL = (1, .4) if LAY else None      # 12-25: 몸통은 x 로 쌓음, 위·아래 껍질 2겹 = 0.4 mm (--껍질벽 = 전처럼 벽 두께만큼 참). 뒤 뚜껑은 y 로 쌓음
VAR = next((a[6:] for a in sys.argv if a.startswith('--var=')), '')      # 고침 견줌: walls = 뚜껑 자리 x 200~400 벽 3줄 / hatch = 뒤 뚜껑이 몸통에 붙어 같이 힘을 받음
LW = lambda n: (.42+.45*(np.asarray(n, float)-1))/.5      # 벽 n줄의 실제 두께 (겉 0.42 + 안 0.45 mm 씩: 3줄 = 1.32) 를 Grid 의 0.5 mm 단위로. 전에는 n x 0.5
def walls_v(q): w = walls(q); x = q[:, 0]; return LW(np.where((x > 200) & (x < 400), 3., w) if 'walls' in VAR else w)
def withhatch():
    import manifold3d as m3, trimesh, make_v3 as M; m_ = lambda v, f: m3.Manifold(m3.Mesh(np.asarray(v, np.float32), np.asarray(f, np.uint32))); t = trimesh.load(next(M.OUT.glob('10_뚜껑*'))); b = m_(*G['geo']['body_pads']); hs = [m_(c.vertices, c.faces) for c in t.split(only_watertight=False)]; hs = [x for x in hs if abs(x.volume()) > 1]; print('뚜껑', t.bounds.round(1).tolist(), [round(x.volume()) for x in hs]); r = b
    for x in hs:
        for d in ((0, 0, 0), (.4, 0, 0), (-.4, 0, 0), (0, .4, 0), (0, -.4, 0), (0, 0, -.3)): r = r+x.translate(d)      # 둘레 틈 0.4 를 메워 붙음
    q = r.to_mesh(); return np.asarray(q.vert_properties)[:, :3].astype(float), np.asarray(q.tri_verts)
def grid(h, geo='body_pads', box=None):
    g = Q.Grid(*(withhatch() if 'hatch' in VAR else G['geo'][geo]), h=h, walls=walls_v, rho=rho, solid=solid, tubes=TUBES, true=TRUE, name='몸통', lay=LAY)
    if 'hatch' in G['geo'] and 'nolid' not in VAR: hatch_ties(g, float(os.environ.get('FEA_LIDH') or min(h, 2.5)))
    return g
KS = (3e3, 3e3, 6e3)      # 나사 하나의 단단함 N/mm (옆, 옆, 당김): M3 + PLA 눌림, 추정
KL = tuple(float(v) for v in (os.environ.get('FEA_LIDK') or '3e3,3e3,6e3').split(','))      # 배터리 뚜껑 나사 하나의 단단함 (옆, 옆, 당김) N/mm: 0 = 뚜껑 없이 (같은 몸통, 견줌) / 완전 고정 1e5,1e5,1e5 / 무른 고정 430,430,1000 (추정: 구멍 틈 한쪽 0.2 mm 를 100 N 에서 다 쓴 값 1/(1/3000+0.2/100), 당김 = 인서트가 0.5~1 kN 에서 0.5~1 mm)
LSCR = [(x, s*y) for x, y in P['LID'].get('scr', ()) for s in ((1, -1) if y else (1,))] if 'LID' in P and isinstance(P['LID'], dict) and 'nolid' not in VAR and os.environ.get('FEA_LIDK') != '0' else []; HSCR = [(x, s*y) for x, y in P['HATCH']['scr'] for s in ((1, -1) if y else (1,))] if 'HATCH' in P else []; SCR = HSCR+LSCR; XL = 187.      # 배터리 뚜껑 (x 170 앞) 과 뒤 뚜껑 (x 205 뒤) 을 가르는 자리
top_ = lambda m, z: m & (z > z[m].max()-12) if m.any() else m      # 인서트 구멍은 위쪽 12 mm 안. 전에는 같은 (x, y) 의 아래 옆벽 (z 4~13) 까지 잡아 나사 힘의 일부가 배 쪽에 걸렸음 (x 247, 287 나사, 12-26)
def scr_patch(g, x, y, lid):      # 나사 자리 겉면 점 (뚜껑 = 접시·구멍 벽, 몸통 = 인서트 구멍 벽)
    H = P['LID'] if (x, y) in LSCR else P['HATCH']; r = np.hypot(g.P[:, 0]-x, g.P[:, 1]-y); return (r < H.get('head', (6.2,))[0]/2+.2) & (np.abs(g.N[:, 2]) < .9) if lid else top_((r < H['ins']/2+.35) & (np.abs(g.N[:, 2]) < .5), g.P[:, 2])
def hatch_ties(g, h):      # 뚜껑 = 몸통과 면이 안 붙은 다른 부품, 나사로만 이음 (면끼리 밀지도 않는다고 봄). 배터리 뚜껑은 meta LID 에 scr [(x, y>0)..], ins (인서트 구멍 지름), head (머리 지름, ) 가 있을 때만
    ps = [G['geo']['hatch']]+([G['geo']['lid']] if LSCR else []); o = np.cumsum([0]+[len(v) for v, _ in ps]); V = np.vstack([np.asarray(v, float) for v, _ in ps]); F = np.vstack([np.asarray(f)+k for (_, f), k in zip(ps, o)]); lay = (LAYL if not LSCR else (lambda q: np.where(q[:, 0] < XL, P['LID'].get('lay', 0), LAYL[0]), LAYL[1])) if LAYL else None
    if LSCR: assert np.asarray(ps[1][0])[:, 0].max() < XL < np.asarray(ps[0][0])[:, 0].min()
    L = Q.Grid(V, F, h=h, walls=float(LW(3)), rho=.15, name='뒤 뚜껑'+(' + 배터리 뚜껑' if LSCR else ''), lay=lay); g.mate = L; g.ties = []; g.scr = SCR
    for x, y in SCR: a, b = scr_patch(g, x, y, False), scr_patch(L, x, y, True); assert a.sum() > 20 and b.sum() > 20, (x, y, a.sum(), b.sum()); g.ties.append((g.P[a], g.W[a], L.P[b], L.W[b], KL if (x, y) in LSCR else KS))
    LSCR and print('배터리 뚜껑 나사', LSCR, '단단함 N/mm', KL, '점', [(len(t[0]), len(t[2])) for t in g.ties[len(HSCR):]], '무게중심에서 자리까지 mm', [np.round(np.average(t[0], 0, t[1])-np.average(t[2], 0, t[3]), 1).tolist() for t in g.ties[len(HSCR):]], flush=True)
def lidrep(g, t_, ul, k):      # 배터리 뚜껑: 나사 힘과 뚜껑 겉면 (나사 둘레 4.2 는 따로)
    L = g.mate; nL = tuple(int(P['LID'].get('lay', 0) == a) for a in range(3)); d_ = lambda x: np.min([np.hypot(x[:, 0]-a, x[:, 1]-b) for a, b in LSCR], 0); FS = SF.field(L, ul); f = lambda x: x[:, 0] < XL
    r = dict(나사=[[a[0], a[1], round(float(np.hypot(b[0], b[1])), 1), round(float(b[2]), 1)] for a, b in zip(SCR, t_) if a in LSCR], 겉면=SF.hot(L, ul, nL, lambda x: d_(x) < 4.2, f, FS=FS), 나사둘레=SF.hot(L, ul, nL, None, lambda x: f(x) & (d_(x) < 4.2), FS=FS)); print('배터리 뚜껑', k, '| 나사 [x, y, 옆 N, 당김 N]', r['나사'], '|', *[(n, {a: (v['안전율'], v['자리'], '의심' if v.get('의심') else '') for a, v in r[n].items()}) for n in ('겉면', '나사둘레')]); return r
def supports(g):
    q = g.P; r = np.hypot(q[:, 0]-X, q[:, 2]-Z); d = np.stack([q[:, 0]-X, 0*r, q[:, 2]-Z], 1)/r[:, None]; k = (np.abs(r-10.2) < .3) & ((d*g.N).sum(1) < -.7) & (np.abs(q[:, 1]) < 52.6); print('  스파 통 점', k.sum()); g.spring(q[k], 300*g.W[k], d[k]); g.spring(q[k], .5*g.W[k]); return k
def under(g, cp):      # 받침이 미는 점 -> 몸통의 아래 보는 겉면. 타공판에 닿는 점은 판을 거쳐 판이 앉은 홈 바닥 (z 약 9.7) 으로 (전에는 빈 곳 z 0 에 힘을 줬음)
    k = np.where((g.N[:, 2] < -.9) & (g.P[:, 2] < 14) & (np.abs(g.P[:, 1]) < 50))[0]; d, i = C.cKDTree(g.P[k][:, :2]).query(cp[:, :2]); q = g.P[k][i]; assert np.percentile(d, 95) < 4, np.percentile(d, 95); o['다리 누름 점'] = dict(배밑=int((q[:, 2] < 2).sum()), 홈바닥=int((q[:, 2] >= 2).sum())); return q
import plate_tie as PLT      # 타공판을 별도 부품으로 (FEA_PLATE=1)
SNAP = {}      # 순간 하중 (snap_land.bodycases)
def selfw(g, acc):
    vv = g.body(1., (1, 0, 0))[:, 0]; return sum((vv*((g.X[:, 0] >= lo) & (g.X[:, 0] < hi))*r_)[:, None]*np.asarray(a_, float)[None] for lo, hi, r_, a_ in acc)
def put(g, nm, f, F, M, o_, tolf=.01):      # 넣으려던 힘·모멘트 (점 o_ 둘레) 와 마디에 실제 들어간 것을 견줌: 1 % 넘으면 멈춤 (12-26: 구멍 누름이 바라던 방향과 다르게 들어가던 것이 안 드러났음)
    F = np.asarray(F, float); M = np.asarray(M, float); o_ = np.asarray(o_, float); Fg = f.sum(0); Mg = np.cross(g.X-o_, f).sum(0); a, b = np.linalg.norm(Fg-F), np.linalg.norm(Mg-M); sF, sM = np.linalg.norm(F), np.linalg.norm(M)+50*np.linalg.norm(F); q = PUT.setdefault('기록', {}); e = (a/max(sF, 1.), b/max(sM, 50.)); q[nm] = max(q.get(nm, (0, 0)), e); assert e[0] < tolf and e[1] < tolf, ('넣은 힘이 다름', nm, Fg, F, Mg, M); PUT['F'] = PUT['F']+Fg; PUT['M'] = PUT['M']+np.cross(o_, Fg)+Mg; return f
PUT = {'F': np.zeros(3), 'M': np.zeros(3)}
def loads(g, case, wt=None):
    PUT.update(F=np.zeros(3), M=np.zeros(3), 기록={})
    PLT.PLF.pop(case, None)
    c = D['cases'][case]; F = np.zeros((g.nn, 3)); key = D['key']; inv = {v: k for k, v in key.items()}; a0 = c['fn'] if 'fn' in c else lambda r: -(c['a']+np.cross(c['al'], np.asarray(r)-c['c'])); q, N = g.P, g.N; tail_F, tail_M = np.zeros(3), np.zeros(3); T0 = np.array([700., 0, ZT]); bat = [np.zeros(3), np.zeros(3)]; o_b = np.array([66., 0, 34.]); nose = [np.zeros(3), np.zeros(3)]; o_n = np.array([-21.25, 0, H]); un = 0
    if not hasattr(g, '_fl'): g._fl = np.where((N[:, 2] > .5) & (np.abs(q[:, 1]) < 40) & (q[:, 2] < 45))[0]; g._fq = q[g._fl]      # 바닥 점은 한 번만 고름 (경우 x 부품마다 온 겉면을 훑어 느렸음)
    floor = lambda x, w=13.: g._fl[(np.abs(g._fq[:, 0]-x) < w) & (g._fq[:, 2] < (14 if x < 375 else 45))]
    bp = sorted((float(r[0]), m, a0(r)) for (k, r, m), nm in zip(D['masses'], D['names']) if nm.startswith('출력 몸통 ') and '이음고리' not in nm); add_ = sum(m for (_, _, m), nm in zip(D['masses'], D['names']) if nm.startswith('출력 몸통 이음고리'))/len(bp)      # 12-25: 몸통 자기 무게를 조각마다 그 자리 가속도로 (전에는 0.3785 kg 전부에 x 235 마디 하나의 가속도 → 순간 하중에서 가짜 옆힘 최대 1280 N. 정적은 무게 0.38 → 0.48 kg 차이뿐)
    ed_ = [-1e9]+[(a[0]+b[0])/2 for a, b in zip(bp, bp[1:])]+[1e9]; vv = g.body(1., (1, 0, 0))[:, 0]; g.acc = [(lo, hi, (m+add_)/vv[(g.X[:, 0] >= lo) & (g.X[:, 0] < hi)].sum(), a_) for (_, m, a_), lo, hi in zip(bp, ed_, ed_[1:])]; F += selfw(g, g.acc)
    skip = {k: 0 for k in ()}
    its = {round(m, 7): 1 for k, r, m in D['masses']}
    for (k, r, m), nm in zip(D['masses'], D['names']):
        f = m*a0(r); r = np.array(r)
        if k[0] in 'tv' : tail_F += f; tail_M += np.cross(r-T0, f)
        elif k[0] == 'f':
            if nm.startswith('출력 몸통 ') : continue      # 자기 무게는 위에서
            if '배터리 6S' in nm: bat[0] += f; bat[1] += np.cross(r-o_b, f)
            elif r[0] < -20 and '배터리' not in nm: nose[0] += f; nose[1] += np.cross(r-o_n, f)
            else: F += put(g, '장비', g.patch(floor(np.clip(r[0], -5, 600)), f, (0, 0, 0), r), f, (0, 0, 0), r)
    for n, r, f, m in c['L']:
        k = inv[n]
        if k[0] in 'tv': tail_F += f; tail_M += np.cross(r-T0, f)+m
        elif k == ('f', -30): nose[0] += f; nose[1] += np.cross(r-o_n, f)+m
        elif k[0] == 'f' and case not in LAND: x0, x1 = P['LEG']['front' if r[0] < 200 else 'rear']['pad']; F += g.patch((N[:, 2] < -.9) & (q[:, 0] > x0) & (q[:, 0] < x1) & (np.abs(q[:, 1]) < P['HB']) & (q[:, 2] < 1), f, m, r)
    if case in LAND: F += legs(g, case)
    if case in SNAP:      # 순간 하중: 끌림 있는 틀 풀이와 없는 틀 풀이를 발마다의 실제 끌림 비로 섞음 (합힘·모멘트가 맞게)
        sc_ = {}
        for q_ in SNAP[case]['부분']:
            if max(map(abs, q_['Fz'])) > 1: SNAP[case].update(q_); F += legs(g, case); [sc_.setdefault(n_, {}).update({b_: sc_.get(n_, {}).get(b_, 0)+o[n_][b_] for b_ in o[n_]}) for n_ in list(o) if n_.startswith('다리 나사')]; [o.pop(n_) for n_ in list(o) if n_.startswith('다리 나사')]
        o.update(sc_)
        x0, x1 = 202.5, 0; p_ = (N[:, 2] < -.9) & (np.min([np.abs(q[:, 0]-np.mean(P['LEG'][fr_]['pad']))-np.diff(P['LEG'][fr_]['pad'])/2 for fr_ in ('front', 'rear')], 0) < 0) & (np.abs(q[:, 1]) < P['HB']) & (q[:, 2] < 1); R_ = SNAP[case]['나머지']; F += put(g, '나머지', g.patch(p_, R_[0], R_[1], (202.5, 0, 0)), R_[0], R_[1], (202.5, 0, 0)); o['나머지'] = [np.round(R_[0], 1).tolist(), np.round(np.array(R_[1])/1e3, 1).tolist()]      # 발마다 다른 힘 (좌우 차, 옆 끌림의 앞뒤 차) 을 틀 풀이로 못 나눈 나머지: 두 받침 자리에 넣어 온 기체 평형을 맞춤
    for k, r, m in c['extra']: f = m*a0(r); F += g.patch((N[:, 2] < -.9) & (np.abs(q[:, 0]-202) < 47) & (np.abs(q[:, 1]) < 33) & (q[:, 2] < 14), f, (0, 0, 0), r)      # 짐
    if 'side' in c:      # 날개 옆힘: 뿌리 판이 옆벽을 안으로, 클램프 받침이 바깥으로 (root_contact)
        for p_, n_ in zip(PT, c['side']):
            if n_ > .5: F += put(g, '뿌리·클램프 옆힘', RC.pforce(g, p_, n_), (0, p_[2]*n_, 0), (0, 0, 0), p_[4])
        o['뿌리 옆힘 N'] = {f'{p_[0]} {p_[1]:+d}': round(float(n_)) for p_, n_ in zip(PT, c['side']) if n_ > .5}
    e = (q[:, 0] > 672) & (N[:, 0] < .5); F += put(g, '꼬리관 끝', g.patch(e, tail_F, tail_M, T0), tail_F, tail_M, T0)
    for s_ in (BATF, 86.): w = (86-66)/(86-BATF) if s_ == BATF else (66-BATF)/(86-BATF); m_ = (N[:, 2] > .5) & (np.any([(q[:, 0] > a) & (q[:, 0] < b) for a, b in BATLEG[s_]], 0) & (np.abs(q[:, 1]) < 23) if BATLEG else (np.abs(q[:, 0]-s_) < 10) & (np.abs(q[:, 1]) < 26)) & (q[:, 2] < 14); F += put(g, '배터리', g.patch(m_, bat[0]*w, bat[1]*0, (s_, 0, 34.)), bat[0]*w, bat[1]*0, (s_, 0, 34.)); BATLEG and o.setdefault('배터리 발 mm2', []).append([round(float(g.W[m_ & (q[:, 0] > a) & (q[:, 0] < b)].sum())) for a, b in BATLEG[s_]])
    screws = (np.abs(q[:, 0]+21.25) < 5) & (np.minimum(np.hypot(q[:, 0]+21.25, q[:, 1]), np.hypot(q[:, 0]+21.25, q[:, 2]-H)) < 5); f_ = g.patch(screws, nose[0], nose[1], o_n); F += f_ if getattr(g, 'nonose', False) else put(g, '코', f_, nose[0], nose[1], o_n)
    for s in (1, -1):
        fp, mp = c['link'][('f', 266), ('pin', s)]; pin = np.array([P['CP']['x'], s*49, P['CP']['z']]); r = np.hypot(q[:, 0]-P['CP']['x'], q[:, 2]-P['CP']['z']); f, got = g.tubefit((0, 1., 0), pin, 5.15, *sorted((s*-2.6, s*3.6)), (fp[0], 0, fp[2]), (0, 0, 0), tol=.4); F += put(g, '클램프 핀', f, (fp[0], 0, fp[2]), (0, 0, 0), pin); o['핀힘N'] = max(o.get('핀힘N', 0), round(float(np.hypot(fp[0], fp[2])), 1))      # 12-26: bore → tubefit. 구멍 위쪽이 원이 아니라 bore 는 방향이 최대 3도 (6 %) 틀어졌음
    o['넣은 힘 오차 % (힘, 모멘트)'] = {a: (round(100*b[0], 2), round(100*b[1], 2)) for a, b in PUT['기록'].items()}
    o['꼬리관끝'] = [tail_F.round(1).tolist(), (tail_M/1e3).round(2).tolist()]; o['합힘N'] = F.sum(0).round(1).tolist(); o['코'] = [nose[0].round(1).tolist(), (nose[1]/1e3).round(2).tolist()]; return F
o = {}
REG = {'코 나사 자리': lambda x: x[..., 0] < 0, '배터리 뚜껑 구멍 둘레': lambda x: (x[..., 0] > 0) & (x[..., 0] < J12-14) | (x[..., 0] > J12+10) & (x[..., 0] < 160) & (x[..., 2] > 30), '몸통 1-2 이음 (고리)': lambda x: (x[..., 0] > J12-14) & (x[..., 0] < J12+10), '앞 다리 자리': lambda x: (x[..., 0] > 90) & (x[..., 0] < 160) & (x[..., 2] < 30), '뒤 다리 자리': lambda x: (x[..., 0] > 255) & (x[..., 0] < J23-9) & (x[..., 2] < 30), '스파 통': lambda x: (x[..., 0] > 160) & (x[..., 0] < 205), '클램프·핀 자리': lambda x: (x[..., 0] > 205) & (x[..., 0] < J23-9) & (x[..., 2] > 30), '몸통 2-3 이음': lambda x: (x[..., 0] > J23-9) & (x[..., 0] < J23+9), '몸통 3': lambda x: (x[..., 0] > J23+9) & (x[..., 0] < 461), '몸통 4 (꼬리관)': lambda x: x[..., 0] > 461}
BATF = 27. if os.environ.get('FEA_BATLEG') == '2' else 22.; BATLEG = {BATF: ((8.5, 14.), (43., 48.)) if BATF == 27 else ((3.9, 9.2), (37.7, 42.6)), 86.: ((66.8, 71.4), (103.1, 107.9))} if os.environ.get('FEA_BATLEG') in ('1', '2') else None      # 12-26: 배터리 힘을 끈 다리 2개의 발 네 줄 (접착 자리) 에만. 앞뒤 힘과 높이 34 의 모멘트는 두 발의 위아래 힘 차이가 됨. 예전에는 바닥 x 22±10, 86±10 (이음 1-2 를 덮음)
batx = lambda x: np.any([(x[:, 0] > a-1) & (x[:, 0] < b+1) for v in BATLEG.values() for a, b in v], 0) if BATLEG else (np.abs(x[:, 0]-22) < 11) | (np.abs(x[:, 0]-86) < 11)
def excl(x):      # 힘을 넣은 자리 바로 옆 (스파·핀 구멍 둘레 1.5 mm, 다리 막대 자리 밑면)
    return seatbox(x) | (np.hypot(x[:, 0]-X, x[:, 2]-Z) < 11.7) | (np.hypot(x[:, 0]-P['CP']['x'], x[:, 2]-P['CP']['z']) < 6.5) | ((np.abs(x[:, 0]+21.25) < 6) & (np.minimum(np.hypot(x[:, 0]+21.25, x[:, 1]), np.hypot(x[:, 0]+21.25, x[:, 2]-H)) < 6)) | (x[:, 0] > 628) | (np.abs(x[:, 1]) < 28) & (x[:, 2] < 14) & (x[:, 2] > 2.5) & batx(x) | (np.min([np.hypot(x[:, 0]-a, x[:, 1]-b) for a, b in SCR] or [np.full(len(x), 1e9)], 0) < 4.) & (x[:, 2] > 50)
RGS = {}
def joint(g, S, J, RG, box=None, u=None):      # 이음 접착 (1-2 = 고리, 2-3 = 조각 2 입술): 맞댄 면 (x = J) 과 고리·입술 바깥 면에 걸리는 힘 / 넓이 (반지름 3 mm 평균). RG = 고리 면 (점, 법선, 넓이)
    r = {}; GP = Q.GPU; key = ('_j', J, str(box))
    if GP:      # 점 고르기는 경우마다 같으니 한 번만, 반지름 평균은 GPU
        import fea_gpu as FU; S = FU.up(S)
        if key not in g.__dict__: m = (g.cov > .6) & (g.tb == 0) & (np.abs(g.cx[:, None, 0]+g.sub[None, :, 0]*g.h/2-J) < 24); c_, s_ = np.nonzero(m); g.__dict__[key] = [g.cx[c_]+g.sub[s_]*g.h/2, FU.T(m), None]
        Pq = g.__dict__[key][0]
    else: q = g.pts(); m = (g.cov > .6) & (g.tb == 0); Pq, Sq = q[m], S[m]; near = np.abs(Pq[:, 0]-J) < 24; Pq, Sq = Pq[near], Sq[near]; tr = C.cKDTree(Pq)
    def tract(pt, n):
        T = FU.ball(g, S, g.__dict__[key][1], pt, 3.)[0].cpu().numpy() if GP else np.array([Sq[a].mean(0) if len(a) else np.zeros(6) for a in tr.query_ball_point(pt, 3., workers=2)]); M = np.empty((len(T), 3, 3))
        for k, (a, b) in enumerate(C.VOI): M[:, a, b] = M[:, b, a] = T[:, k]
        t = np.einsum('kij,kj->ki', M, n); sn = (t*n).sum(1); tau = np.linalg.norm(t-sn[:, None]*n, axis=1); return sn, tau, sn/2+np.hypot(sn/2, tau)
    inb = __import__('read_range').inside(g.P, g.N, box, 5)[0] if box else (lambda x: np.ones(len(x), bool))
    if GP and g.__dict__[key][2] is not None: pt = g.__dict__[key][2]
    else:
        xs = np.unique(Pq[:, 0].round(3)); xj = xs[np.abs(xs-J).argmin()]; dR, iR = C.cKDTree(RG[3]).query(Pq); b = (np.abs(Pq[:, 0]-xj) < .01) & ((((Pq-RG[3][iR])*RG[4][iR]).sum(1) > .1) | (dR > 4)); pt = Pq[b & inb(Pq)][::3]
        if GP: g.__dict__[key][2] = pt
    sn, tau, e = tract(pt, np.tile([1., 0, 0], (len(pt), 1))); j = e.argmax(); r['맞댄 면'] = dict(MPa=round(float(e[j]), 2), 안전율=round(float(C.S_BOND/e[j]), 2), 자리=pt[j].round(1).tolist())
    kr = inb(RG[0]); RG = [a[kr] for a in RG[:3]]; sn, tau, e = tract(RG[0], RG[1]); j = e.argmax(); r['고리 면'] = dict(MPa=round(float(e[j]), 2), 안전율=round(float(C.S_BOND/e[j]), 2), 자리=RG[0][j].round(1).tolist(), 평균전단=round(float(np.average(tau, weights=RG[2])), 2))
    if J == J23 and u is not None:      # 맞춤 봉 하나가 넘기는 당김과 에폭시 전단 (짧은 쪽 길이로 고르게 나눈 값, 추정)
        T = rodpull(g, u); L = min(J-MV.J23['hx'][0], MV.J23['hx'][1]-J)-.5; r['맞춤 봉'] = dict(당김N=[round(t) for t in T], 전단MPa=round(max(map(abs, T))/(np.pi*4*L), 2))
    return r
def rodpull(g, u):
    out = []
    for k in (2, 3):
        c = np.where((g.tb == k).any(1))[0]; xs = g.cx[c][:, 0]; c = c[np.abs(xs-J23) < g.h/2+1e-6]; q = g.pts(c); i = np.abs(q[..., 0]-J23); on = (g.tb[c] == k) & (i < i.min()+.01)
        e = np.einsum('sai,ci->csa', Q._B(Q.shp(g.sub)[1]*2/g.h), u[g.con[c]].reshape(len(c), 60)); s = e@C.cf(0)[0]; out.append(float(s[on].sum()/on.sum()*np.pi*4))
    return out
def carbon(g, u):      # 카본관·봉이 자리 x 에서 받는 힘: 당김 N, 휨 (위아래 / 옆) N m. 격자 속 관이 실제로 넘긴 힘 (단면 배율 포함). 봉은 길이를 따라 12 mm 마다 (정착 길이를 보려고)
    out = {}
    for m, t in enumerate(g.tubes):
        cy, cz = t[1]; X_ = (470, 480, 490, 500) if m == 0 else (302, J23, 321) if m < 3 else np.r_[t[4]+1.5, np.arange(t[4]+6, t[5]-3, 12), t[5]-1.5]; o = []
        for x in X_:
            c = np.where((g.tb == m+1).any(1) & (np.abs(g.cx[:, 0]-x) <= g.h/2+1e-6))[0]
            if not len(c): continue
            q = g.pts(c); i = np.abs(q[..., 0]-x); on = (g.tb[c] == m+1) & (i < i[g.tb[c] == m+1].min()+.01); e = np.einsum('sai,ci->csa', Q._B(Q.shp(g.sub)[1]*2/g.h), u[g.con[c]].reshape(len(c), 60)); s = (e@C.cf(0)[0])[on]*g.d**2*g.tbs[m]; q = q[on]
            o.append([round(float(x), 1), round(float(s.sum()), 1), round(float((s*(q[:, 2]-cz)).sum()/1e3), 2), round(float((s*(q[:, 1]-cy)).sum()/1e3), 2), round(float(on.sum()*g.d**2*g.tbs[m]/(np.pi*(TRUE[m][1]**2-TRUE[m][0]**2))), 2)])      # 마지막 = 그 자리 넓이비 (배율 뒤)
        out[f'{m} {"꼬리관" if m == 0 else "이음 2-3 봉" if m < 3 else "바닥 봉"} y{cy:+.0f}'] = o
    return out
def boxmin(g, u, FS):      # 확대 상자 자리마다 온 몸통 겉면 최저 (3 mm 후보 견줌용. 좌우 다)
    f = lambda box: lambda q: np.all([(v > box[a][0]) & (v < box[a][1]) for a, v in enumerate((q[:, 0], np.abs(q[:, 1]) if box[1][0] > -5 else q[:, 1], q[:, 2]))], 0); return {n: SF.hot(g, u, (1, 0, 0), excl, only=f(b), FS=FS) for n, b in {**SUB, '창 둘레': ((195, 247), (40, 60), (62, 90))}.items()}
def ringpts(n, xmin):      # 접착 면 점: 고리 / 입술의 바깥 면. [0~2] = 성긴 점·법선·넓이, [3~4] = 모든 점 (안팎 가르기)
    P_, N_, W_ = Q.surf_samples(*G['geo'][n], 1.5); yz = P_[:, 1:]-[0, 43.]; k = (np.abs(N_[:, 0]) < .3) & ((N_[:, 1:]*yz).sum(1) > 0) & (P_[:, 0] > xmin); P_, N_, W_ = P_[k]+N_[k]*.07, N_[k], W_[k]; j = np.random.default_rng(0).random(len(P_)) < .3; return P_[j], N_[j], W_[j], P_, N_
def gapcheck(g):      # 떨어져 있어야 할 두 곳이 한 칸에 같이 들어가면 (칸 안에서 이어짐) 안 됨: 이음고리 1-2 뒤 끝 ↔ 바깥 나사 덩이 앞면
    a = J12+MV.RING12['b']; z = 4.4; b = MV.EARO['x'][0]-5.5-(MV.EARO['top']-2)+(z-2); i, j = [int(np.floor((v-g.lo[0])/g.h)) for v in (a-.2, b+.2)]; print(f'  틈 점검: 고리 끝 x {a:.1f} ↔ 덩이 x {b:.1f} (틈 {b-a:.1f} mm, z {z}), 칸 번호 {i} / {j}'); assert j > i
def legs(g, case):
    """착지 경우의 다리 힘: 틀 해석 (fea_local 다리) 의 누름·나사 힘을 몸통 자리에. 넣은 힘의 합·모멘트를 발 힘과 견줌 (어긋나면 멈춤)."""
    c = SNAP[case]['c'] if case in SNAP else LAND[case]; ng, mx, my, ft, sl, pay = c; LG = pickle.load(open(C.WORK/'legs.pkl', 'rb')); q, N = g.P, g.N; W0 = sum(m for *_, m in D['masses'])*C.G0; W = W0+pay*C.G0; ff = C.landfeet(c); Fz = ng*W/len(ff); F = np.zeros((g.nn, 3)); tot = np.zeros(3); mom = np.zeros(3); tm = np.zeros(3); tf = np.zeros(3); fl = case in SNAP and SNAP[case].get('거울', False); my = -my if fl else my      # 거울 = 옆 끌림이 반대인 틀
    def add(p_, f):
        nonlocal tot, mom; p_ = np.atleast_2d(p_); f = np.broadcast_to(np.atleast_2d(f), p_.shape); tot = tot+f.sum(0); mom = mom+np.cross(p_, f).sum(0); return g.fpoint(p_, f)
    for i, fr in enumerate(('front', 'rear')):
        if case in SNAP: Fz = SNAP[case]['Fz'][i]
        ss = [s for j, s in ff if j == i]
        if not ss or abs(Fz) < 1: continue
        m0 = mom; m_ = C.landmx(c, i); J = LG[fr, (m_, abs(my) if fl else my, len(ss), sl)]; J = dict(J, cp=J['cp']*[1, -1, 1], T={(a_[:-2]+a_[-1] if a_.endswith('-1') else a_[:-1]+'-1'): b_ for a_, b_ in J['T'].items()}) if fl else J; sc = Fz/W0; Lg = P['LEG'][fr]; x0, x1 = Lg['pad']; k = J['cf'] > 0; cf = J['cf'][k]*sc; q_u = under(g, J['cp'][k]); fv = np.stack([0*cf, 0*cf, cf], 1); on_ = (q_u[:, 2] >= 2) if PLT.ON else np.zeros(len(q_u), bool); fz = cf.sum()
        if (~on_).any(): F += add(q_u[~on_], fv[~on_])
        if on_.any(): PLT.PLF.setdefault(case, []).append((J['cp'][k][on_], fv[on_])); tot = tot+fv[on_].sum(0); mom = mom+np.cross(J['cp'][k][on_], fv[on_]).sum(0)      # 판 밑에 닿는 몫은 판으로
        for s in (1, -1):
            for bn, bx, by, z0 in ((f'바깥 나사 {s}', Lg['tb'], s*P['YB'], MV.EARO['ins']), (f'안쪽 나사 {s}', Lg['rows'][0], s*P['YS'], MV.EAR['ins'])):
                t = max(J['T'][bn], 0)*sc; fz -= t; k_ = (np.hypot(q[:, 0]-bx, q[:, 1]-by) < 2.4) & (q[:, 2] > z0-.1) & (q[:, 2] < z0+4.1) & (np.abs(N[:, 2]) < .5); assert k_.sum() > 6, bn
                if t: F += add(q[k_], np.array([[0, 0, -t]])*g.W[k_][:, None]/g.W[k_].sum())
        f = np.array([m_*Fz, my*Fz, Fz])*len(ss); m_ = (N[:, 2] < -.9) & (q[:, 0] > x0) & (q[:, 0] < x1) & (np.abs(q[:, 1]) < P['HB']) & (q[:, 2] < 1); res = np.array([f[0], f[1], f[2]-fz]); assert abs(res[2]) < .1*abs(f[2]), (case, fr, res, f); Pm, w_ = q[m_], g.W[m_]/g.W[m_].sum(); r_ = Pm-(Pm*w_[:, None]).sum(0); Mz = sum(np.cross([Lg['foot'], s*P['FY'], 0], [C.landmx(c, i)*Fz, my*Fz, 0])[2] for s in ss)-np.cross((Pm*w_[:, None]).sum(0), res)[2]; tw = Mz*w_[:, None]*np.stack([-r_[:, 1], r_[:, 0], 0*w_], 1)/(w_*(r_[:, 0]**2+r_[:, 1]**2)).sum(); F += add(Pm, res[None]*w_[:, None]+tw); o['다리 나사 '+fr] = {a: round(max(b, 0)*sc) for a, b in J['T'].items()}
        t0 = tm.copy()
        for s in ss: v = np.array([C.landmx(c, i)*Fz, my*Fz, Fz]); tf += v; tm += np.cross([Lg['foot'], s*P['FY'], (SNAP[case].get('ZG', -125.75) if case in SNAP else -125.75)+sl], v)
        dM = (tm-t0)-(mom-m0); cn_ = (Pm*w_[:, None]).sum(0); F += put(g, '다리 모멘트 채움', g.patch((N[:, 2] < -.9) & (q[:, 0] > x0) & (q[:, 0] < x1) & (np.abs(q[:, 1]) < P['HB']) & (q[:, 2] < 1), (0, 0, 0), dM, cn_), (0, 0, 0), dM, cn_); mom = mom+dM; o.setdefault('다리 모멘트 채움 Nm', []).append((dM/1e3).round(2).tolist())      # 12-26 (ad7b 6e2b112): 옆힘은 틀의 나사 높이에서 받는데 바닥면에 넣어 끌림 경우 발 모멘트의 4~5 % 가 빠졌음 -> 그 틀의 받침면에 짝힘으로
    m_ = (N[:, 2] < -.9) & (np.min([np.abs(q[:, 0]-np.mean(P['LEG'][fr_]['pad']))-np.diff(P['LEG'][fr_]['pad'])/2 for fr_ in ('front', 'rear')], 0) < 0) & (np.abs(q[:, 1]) < P['HB']) & (q[:, 2] < 1); dm0 = np.linalg.norm(tm-mom); assert np.linalg.norm(tot-tf) < .01*np.linalg.norm(tf) and dm0 < .01*np.linalg.norm(tm)+50, (tm, mom)
    if np.linalg.norm(tf) > 1: F += put(g, '다리 나머지 채움', g.patch(m_, tf-tot, tm-mom-np.cross([202.5, 0, 0], tf-tot), (202.5, 0, 0)), tf-tot, tm-mom-np.cross([202.5, 0, 0], tf-tot), (202.5, 0, 0)); tot, mom = tf.copy(), tm.copy()      # 12-26: 다리 틀 → 배 밑 자리 옮김에서 남은 모멘트 (최대 6 %) 를 두 받침 자리에 짝힘으로 채워 발 힘과 딱 맞춤
    o['다리 힘 점검'] = dict(발힘=tf.round(1).tolist(), 발모멘트Nm=(tm/1e3).round(1).tolist(), 채운모멘트Nm=round(dm0/1e3, 2)); return F
SUB = {'꼬리 쪽 윗면·꼬리관 받침': ((405, 480), (-60, 60), (38, 75)), '뒤 뚜껑 구멍 뒤 모서리': ((340, 405), (-60, 60), (25, 95)), '뒤 뚜껑 구멍 앞 모서리': ((186, 240), (-60, 60), (55, 95)), '몸통 2-3 이음·뒤 다리 자리': ((262, 335), (-2, 60), (-2, 30)), '배터리 구멍 앞 모서리·코 나사': ((-40, 20), (-60, 60), (40, 95)), '핀 구멍·클램프 벽': ((250, 283), (30, 60), (50, 95)), '옆벽 (뿌리 판·클램프 받침)': ((206, 306), (12, 60), (28, 95)), '앞 다리 자리': ((62, 150), (-2, 60), (-2, 30)), '이음 2-3 위쪽 (뚜껑 테두리)': ((288, 336), (-60, 60), (42, 95)), '클램프 앞 뚜껑 테두리': ((230, 264), (-60, 60), (60, 95)), '이음 1-2 위쪽': ((58, 102), (-60, 60), (50, 95)), '스파 통 바닥': ((180, 225), (-60, 60), (-3, 25)), '배터리 칸 옆·바닥': ((-5, 62), (-2, 60), (-3, 45)), '스파 앞 옆벽': ((96, 190), (20, 60), (28, 82))}      # 12-25 밤: 거친 칸 겉면 읽기에서 낮았는데 잔 칸 상자가 없던 두 곳
if '--맞은편' in sys.argv: SUB.update({k+' 맞은편': (x, (-b, -a), z) for k, (x, (a, b), z) in list(SUB.items()) if '다리 자리' in k})      # 옆 끌림은 한쪽으로만 끌므로 다리 자리는 -y 쪽도
EDGE = {}      # 자른 면에서 이만큼 안쪽부터만 읽음 (기본 5 mm)
_c = next((a.split('=')[1] for a in sys.argv if a.startswith('--덮개=')), os.environ.get('FEA_COVER'))
if _c:      # 몸통 전체를 x 로 빈틈없이 자른 토막: 간격,겹침 (예: 30,10). 단면은 안 자르고, 겹친 곳은 안쪽으로 든 토막의 값만 읽음
    _d, _e = map(float, _c.split(',')); _v = G['geo']['body_pads'][0]; _a, _b = float(_v[:, 0].min()), float(_v[:, 0].max()); _n = int(np.ceil((_b-_a)/_d)); SUB = {f'덮개 {i:02d}': ((_a+i*_d-(_e if i else 5+_e), _a+(i+1)*_d+(_e if i < _n-1 else 5+_e)), (-200, 200), (-200, 300)) for i in range(_n)}; EDGE = dict.fromkeys(SUB, _e)
if os.environ.get('FEA_BOX'): SUB = {q.split('=')[0]: tuple((float(v[2*i]), float(v[2*i+1])) for i in range(3)) for q in os.environ['FEA_BOX'].split(',') for v in [q.split('=')[1].split(':')]}      # 상자를 밖에서: 이름=x0:x1:y0:y1:z0:z1,... (끝 5 mm 는 안 읽음)
if any(a.startswith('--sub=') for a in sys.argv): _s = next(a[6:] for a in sys.argv if a.startswith('--sub=')).split(','); SUB = {k: v for k, v in SUB.items() if any(q in k for q in _s)}      # 고른 자리만 잔 칸으로 (예: --sub=클램프,1-2)
def cutgeo(box):
    import manifold3d as m3, trimesh; V, F = G['geo']['body_pads']; (a, b), (c, d), (e, f) = box; m = m3.Manifold(m3.Mesh(V.astype(np.float32), F.astype(np.uint32))) ^ m3.Manifold.cube([b-a, d-c, f-e]).translate([a, c, e]); q = m3.Manifold.batch_boolean([t for t in m.decompose() if t.volume() > 300], m3.OpType.Add).to_mesh(); return np.asarray(q.vert_properties)[:, :3].astype(float), np.asarray(q.tri_verts)
def savu(g, U, names, nm, h):      # 변위장은 항상 남김: 응력 읽는 법이 바뀌어도 다시 풀지 않게
    np.savez(C.WORK/f'u_{VAR or "body"}_{nm}_{h}.npz'.replace(' ', '_').replace('·', '_'), U=np.asarray(U), Um=0, X=g.X, con=g.con, names=np.array(names), lo=g.lo, h=g.h, cov=g.cov, skin=g.skin, tb=g.tb, Ee=g.Ee, cell=g.cell)
class CK:      # 12-25: 경우마다 이어 하기 저장 ($FEA_WORK/ck_<VAR>_<h>/). 입력 pkl·코드·채움 설정이 같으면 끝난 경우와 확대는 다시 안 풂
    def __init__(s, h):
        import hashlib; m = hashlib.sha256()
        for f in [C.WORK/(n+'.pkl') for n in ('geom', 'global', 'legs')]+[pathlib.Path(__file__).with_name(n+'.py') for n in ('fea_body', 'fea_grid', 'fea_core', 'root_contact', 'make_v3')]: m.update(f.read_bytes())
        m.update(repr((LAY, LAYL, os.environ.get('RIB'))).encode()); s.d = C.WORK/f'ck_{VAR}_{h}_{m.hexdigest()[:10]}'; s.d.mkdir(exist_ok=True); s.md = lambda *a: s.d/(hashlib.sha256('|'.join(map(str, a)).encode()).hexdigest()[:20]+'.pkl')
    def get(s, *a): f = s.md(*a); return pickle.load(open(f, 'rb')) if f.exists() else None
    def put(s, v, *a): f = s.md(*a); t = f.with_suffix('.tmp'); pickle.dump(v, open(t, 'wb')); t.replace(f)
def bondsurf(g, u, J, inb=None): return SF.bond(g, u, None, None, None, (np.abs(g.P[:, 0]-J) < .8) & (np.abs(g.N[:, 0]) < .3) & (inb(g.P) if inb else True), (1., 0, 0))      # 맞댄 면: 벽 두께 방향 막 + 휨, 이음선을 따라 1 mm 평균
def sub(g0, U, REC, names, R, hs=tuple(map(float, os.environ.get("FEA_HS", "2,1.5").split(","))), TF=None, ck=None):
    """거친 온 몸통 결과의 변위를 자른 면에 주고, 센 자리만 잔 칸으로 다시. 상자 안에 걸리는 바깥 힘 (다리 누름·볼트, 장비 무게, 자기 무게) 과 스파 받침 스프링도 그대로 넣음 (12-24 독립 검사: 전에는 빠져 있었음). (칸을 줄여도 값이 그대로면 진짜, 계속 커지면 모서리 특이점)."""
    out = {}
    for nm, box in SUB.items():
        V, F = cutgeo(box); out[nm] = {}
        for h in hs:
            mine = [k for k in names if nm in R[k]['고를']]; old = {k: ck and ck.get('확대', nm, h, k) for k in mine}; [out[nm].setdefault(k, {}).__setitem__(f'칸 {h}', v) for k, v in old.items() if v]
            if all(old.values()): continue
            old = dict.fromkeys(mine)      # 상자 하나는 늘 모든 경우를 같이 풂 (변위 파일이 한 벌로 남게)
            g = S = FS = UU = None; __import__('gc').collect()      # 앞 상자를 먼저 놓아줌 (메모리)
            g = Q.Grid(V, F, h=h, walls=walls_v, rho=rho, solid=solid, tubes=TUBES, true=TRUE, n=int(os.environ.get('FEA_NSUB', 12)), name=nm, lay=LAY); on = np.zeros(len(g.P), bool)
            for ax in range(3):
                for v in box[ax]: on |= (np.abs(g.P[:, ax]-v) < 1e-2) & (np.abs(g.N[:, ax]) > .99)
            pt, kw = g.P[on], 3e3*g.W[on]; i, s_ = g0.locate(pt); Nq = Q.shp(s_)[0]; g.spring(pt, kw); rs = np.hypot(g.P[:, 0]-X, g.P[:, 2]-Z); ds = np.stack([g.P[:, 0]-X, 0*rs, g.P[:, 2]-Z], 1)/np.maximum(rs, 1e-6)[:, None]; ks = ~on & (np.abs(rs-10.2) < .3) & ((ds*g.N).sum(1) < -.7) & (np.abs(g.P[:, 1]) < 52.6)
            if ks.any(): g.spring(g.P[ks], 300*g.W[ks], ds[ks]); g.spring(g.P[ks], .5*g.W[ks])
            g.solve_setup(); FF = []; dm = lambda x: np.min([np.abs(x[:, a]-v) for a in range(3) for v in box[a]], 0)
            for k, u in zip(names, U):
                if nm in R[k]['고를'] and not old[k]:
                    ub = np.einsum('ma,max->mx', Nq, u[g0.con[i]]); f = g.fpoint(pt, ub*kw[:, None]); pr, fr, ac = REC[k]; ins = np.all([(pr[:, a] > box[a][0]+1e-3) & (pr[:, a] < box[a][1]-1e-3) for a in range(3)], 0); f += selfw(g, ac)
                    if ins.any(): f += g.fpoint(pr[ins], fr[ins])
                    if TF is not None:      # 상자 속 뚜껑 나사 힘
                        for (sx, sy), fs in zip(SCR, TF[names.index(k)]):
                            if box[0][0]+4 < sx < box[0][1]-4 and box[1][0]+4 < sy < box[1][1]-4 and box[2][1] > 60: m_ = scr_patch(g, sx, sy, False); f += g.fpoint(g.P[m_], fs[None]*g.W[m_][:, None]/g.W[m_].sum())
                    FF.append((k, f))
            UU = g.solve(np.array([f for _, f in FF])); g.S.free(); savu(g, UU, [k for k, _ in FF], nm, h); in_ = __import__('read_range').inside(g.P, g.N, box, EDGE.get(nm, 5))[0]; __import__('read_range').note(g.P, g.N, g.W, box, in_, excl, f'{nm} {h}'); ex5 = lambda x: excl(x) | ~in_(x)
            if '--확대만' in sys.argv:      # 읽기는 저장한 변위로 fea_boxread 가 한 번만 함
                for k, _ in FF: out[nm].setdefault(k, {})[f'칸 {h}'] = r = {'변위만': True}; ck and ck.put(r, '확대', nm, h, k)
                print('   풂', nm, len(g.ck), '칸', flush=True); continue
            for (k, _), u in zip(FF, UU): S = g.stress(u, dev=True); FS = SF.field(g, u); r = Q.hot(g, S, (1, 0, 0), ex5); r['겉면'] = SF.hot(g, u, (1, 0, 0), ex5, FS=FS); r['못 읽은 벽'] = SF.read_check(g, ex5); out[nm].setdefault(k, {})[f'칸 {h}'] = r; jj = {n: joint(g, S, J, RGS[n], box) for n, J in (('이음12_접착', J12), ('이음23_접착', J23)) if box[0][0]+8 < J < box[0][1]-8}; r.update(jj); [r[n].__setitem__('겉면', bondsurf(g, u, J, lambda x: dm(x) > 5)) for n, J in (('이음12_접착', J12), ('이음23_접착', J23)) if n in jj]; print('     접착', jj) if jj else 0; print('  ', nm, h, k, {a: (b['MPa'], b['안전율'], b['자리'], b['한점꼭대기MPa']) for a, b in r.items() if 'MPa' in b}, '| 겉면', {a: (b['MPa'], b['안전율'], b['자리'], b['막MPa']) for a, b in r['겉면'].items()}); ck and ck.put(r, '확대', nm, h, k)
    return out
if __name__ == '__main__':
    h = float(sys.argv[1]) if len(sys.argv) > 1 else 3.; import fea_global as FG; D['names'] = FG.names(); assert len(D['names']) == len(D['masses']), (len(D['names']), len(D['masses']))
    g = grid(h); print('벽 g', round(float(((g.Ee > 1e3)*g.cov).sum()*g.d**3*.00124), 1)); gapcheck(g); RG12, RG23 = ringpts('col1', -1e9), ringpts('lip', J23+.3); RGS.update(이음12_접착=RG12, 이음23_접착=RG23); sup = supports(g); ck = CK(h); setup = [False]; (C.WORK/'snap.pkl').exists() and '--no-snap' not in sys.argv and __import__('snap_land').bodycases(D, FG.model()[0], sys.modules[__name__]); names = [k for k in D['cases'] if '--only-snap' not in sys.argv or '순간' in k and '참고' not in k]; names = [k for k in D['cases'] if '순간' in k] if '--snap-all' in sys.argv else names; FF = []; OO = {}
    REC = {}; only = next((a[7:].split(',') for a in sys.argv if a.startswith('--only=')), None); names = [k for k in names if any(all(w_ in k for w_ in q_.split('&')) for q_ in only)] if only else names
    import root_contact as RC; PT = RC.patches(g, G, P['CP'])
    def ready():
        if not setup[0]: g.solve_setup(); setup[0] = True
    AL_ = ck.get('무름')
    if AL_ is None: ready(); AL_ = RC.flex(g, PT); ck.put(AL_, '무름')
    bm = bm_a = RC.beam()
    VV = {k: {} for k in names}
    if '--바꿔보기' in sys.argv:      # 정적·참고 경우를 비움이 0.2 만 될 때 / 클램프가 단단할 때로도
        for t_, q_ in ((' [뒤 비움 0.2]', dict(rel=.2)), (' [클램프 3000]', dict(kj=3000.))):
            for k in [k for k in VV if '[' not in k and '순간' not in k and '네 발' in k or '참고 5 km' in k and '[' not in k and '순간' not in k]: D['cases'][k+t_] = dict(D['cases'][k]); VV[k+t_] = q_; k in LAND and LAND.__setitem__(k+t_, LAND[k])
        names = list(VV)
    for q_ in [a.split('=', 1)[1] for a in sys.argv if a.startswith('--비움=')]:      # 비움 견줌: --비움=266:.7,266:.2 → 경우마다 한 벌씩 더
        b0 = [k for k in VV if '[' not in k and '순간' not in k]
        for w_ in q_.split(','):
            xr_, rl_, kj_ = (*map(float, w_.split(':')), RC.KJ)[:3]
            for k in b0: t_ = f' [비움 {xr_:.0f} {rl_}'+(f' 클램프 {kj_:.0f}' if kj_ != RC.KJ else '')+']'; D['cases'][k+t_] = dict(D['cases'][k]); VV[k+t_] = dict(xr=xr_, rel=rl_, kj=kj_); k in LAND and LAND.__setitem__(k+t_, LAND[k]); k in SNAP and SNAP.__setitem__(k+t_, SNAP[k])
        names = list(VV)
    if os.environ.get('FEA_CASES'): names = [k for k in names if any(k.endswith(q_) for q_ in os.environ['FEA_CASES'].split('|'))]; print('고른 경우', names)      # 비움 짝까지 만든 뒤 끝 글자로 고름
    for q_ in [float(a.split('=')[1]) for a in sys.argv if a.startswith('--곱=')]:      # 네 발 착지를 g 를 바꿔서도 (닿음이 밀기만이라 답을 곱하지 않고 하중을 곱해 다시 품). 예: --곱=9.3 → ' [9.3 g]'
        for k in [k for k in names if k in C.LAND and '네 발' in k and k not in SNAP]:
            t_ = k+f' [{q_:g} g]'; w_ = q_/LAND[k][0]; c_ = D['cases'][k]; D['cases'][t_] = dict(c_, a=c_['a']*w_, al=c_['al']*w_, L=[(n_, r_, np.asarray(f_)*w_, np.asarray(m_)*w_) for n_, r_, f_, m_ in c_['L']], link={a_: tuple(np.asarray(v_)*w_ for v_ in b_) for a_, b_ in c_['link'].items()}); LAND[t_] = (q_, *LAND[k][1:]); VV[t_] = dict(VV[k]); names.append(t_)
    if '--두끝' in sys.argv:      # 스파가 날개에 붙음 (이름 그대로) / 속에서 미끄러짐 (' [미끄러짐]') 둘 다
        bm_s = RC.beam(True)
        for k in list(names): t_ = k+' [미끄러짐]'; D['cases'][t_] = dict(D['cases'][k]); VV[t_] = dict(VV[k]); names.append(t_); k in LAND and LAND.__setitem__(t_, LAND[k]); k in SNAP and SNAP.__setitem__(t_, SNAP[k])
    for k in names:
        L_ = RC.forces(D, k, SNAP.get(k)); bm = bm_s if '[미끄러짐]' in k else bm_a; lk, N_, re_ = RC.solve(bm, PT, AL_, L_, **VV[k]); c_ = D['cases'][k]; c_['link'] = {**c_['link'], **lk}; c_['side'] = N_; f_ = lambda **q_: (lambda n_: (lambda h_: [round(n_[h_-1]), round(n_[-1]), round(n_[:h_-1].sum()), round(n_[h_:-1].sum())])(len(n_)//2))(RC.solve(bm, PT, AL_, L_, **{**VV[k], **q_})[1])
        print('옆힘', k, '반력', round(re_, 2), '[클램프 +, -, 뿌리판 +, -]', f_(), '클램프 단단함 300/3000', f_(kj=300.), f_(kj=3000.), '틈 0.2', f_(gap=.2))
    if PLT.ON and os.environ.get('FEA_PLGAP'):      # 견줌: 뒤 끝을 안 채움 / 기둥이 안 닿음 (이름에 이 글자들이 다 든 경우만)
        for k in [k for k in names if all(w_ in k for w_ in os.environ['FEA_PLGAP'].split('&'))]:
            for m_ in PLT.MARKS: t_ = k+' '+m_; D['cases'][t_] = dict(D['cases'][k]); VV[t_] = dict(VV[k]); names.append(t_); k in LAND and LAND.__setitem__(t_, LAND[k]); k in SNAP and SNAP.__setitem__(t_, SNAP[k])
    for k in names: o.clear(); g.rec = []; FF.append(loads(g, k)); REC[k] = (*Q.pack(g.rec), g.acc); g.rec = None; OO[k] = dict(o); print(k, dict(o))
    sg_ = lambda k: (k, hash_(FF[names.index(k)])); hash_ = lambda f: __import__('hashlib').sha256(np.round(f, 4).tobytes()).hexdigest()[:16]; got = {k: ck.get('변위', *sg_(k)) for k in names}; todo = [k for k in names if got[k] is None]; print('이어 하기: 끝난 경우', len(names)-len(todo), '남은', len(todo))
    nb_ = 24 if Q.GPU else 4      # GPU 는 여럿을 한 번에 풀어도 시간이 거의 같음
    for a in range(0, len(todo), nb_):
        ks_ = todo[a:a+nb_]; ready(); U_ = g.solve(np.array([FF[names.index(k)] for k in ks_])); t1, t2 = getattr(g, 'tf', None), getattr(g, 'Um', None)
        for i, k in enumerate(ks_): got[k] = (U_[i], None if t1 is None else t1[i], None if t2 is None else t2[i]); ck.put(got[k], '변위', *sg_(k))
    if PLT.ON:
        setup[0] and Q.GPU and g.S.free(); pl_ = PLT.Plate(sys.modules[__name__], g); run_ = pl_.run; pl_.ready = lambda: (g.solve_setup(), setup.__setitem__(0, True)); setup[0] = False; got = run_(names, got, REC, VAR)
    setup[0] and Q.GPU and g.S.free(); setup[0] = False; U = [got[k][0] for k in names]; savu(g, U, names, '온몸통', h); R = {}; surf = g.P[::max(1, len(g.P)//60000)]; page = {}
    TF, UL = ([got[k][j] for k in names] if got[names[0]][j] is not None else None for j in (1, 2))
    ZO = '--확대만' in sys.argv      # 온 몸통 읽기는 건너뛰고 고른 상자마다 모든 경우를 잔 칸으로 (후보 견줌: 경우를 후보마다 다르게 고르지 않게)
    for ic, (k, u) in enumerate(zip(names, U)):
        if ZO: S = g.stress(u, dev=True); R[k] = {'하중': OO[k], '고를': list(SUB), '최대변위mm': round(float(np.linalg.norm(u, axis=1).max()), 2), '이음12_접착': joint(g, S, J12, RG12), '이음23_접착': joint(g, S, J23, RG23, u=u), '카본 [x, 당김 N, 휨 위아래 N m, 휨 옆 N m, 넓이비]': carbon(g, u)}; page[k] = u; print('온몸통', k, {a: b for a, b in R[k].items() if a not in ('하중', '고를')}, [round(t, 3) for t in g.tbs], flush=True); R[k].update({'배터리 뚜껑': lidrep(g, TF[ic], UL[ic], k)} if LSCR and TF is not None else {}); continue
        S = g.stress(u, dev=True); FS = SF.field(g, u); r = dict(하중=OO[k], 겉면={n: SF.hot(g, u, (1, 0, 0), excl, f, FS=FS) for n, f in REG.items()}, 부위={n: Q.hot(g, S, (1, 0, 0), excl, only=f) for n, f in REG.items()}, 이음12_접착=joint(g, S, J12, RG12), 이음23_접착=joint(g, S, J23, RG23, u=u), 최대변위mm=round(float(np.linalg.norm(u, axis=1).max()), 2)); r['못 읽은 벽'] = SF.read_check(g, excl); R[k] = r; r['카본 [x, 당김 N, 휨 위아래 N m, 휨 옆 N m, 넓이비]'] = cb_ = carbon(g, u); print('   카본 배율', [round(t, 3) for t in g.tbs], cb_)
        if '--no-sub' in sys.argv: r['상자별 겉면'] = bm_ = boxmin(g, u, FS); [print('상자 |', k, '|', n, '|', {a: (b['안전율'], b['자리']) for a, b in v.items()}) for n, v in bm_.items()]
        if TF is not None: t_ = TF[ic]; r['뚜껑 나사 힘 N'] = {f'{a[0]:.0f},{a[1]:.0f}': [round(float(np.hypot(b[0], b[1]))), round(float(b[2]))] for a, b in zip(SCR, t_)}; xs_ = lambda x: np.min([np.hypot(x[:, 0]-a, x[:, 1]-b) for a, b in SCR], 0) < 4.2; sl_ = g.mate.stress(UL[ic], dev=True); r['뚜껑'] = Q.hot(g.mate, sl_, (0, 1, 0), xs_, only=(lambda x: x[:, 0] > XL) if LSCR else None); r['배터리 뚜껑'] = Q.hot(g.mate, sl_, tuple(int(P['LID'].get('lay', 0) == k_) for k_ in range(3)), xs_, only=lambda x: x[:, 0] < XL) if LSCR else None; LSCR and print('  배터리 뚜껑 나사 [x, y, 옆 N, 당김 N]', [[round(a[0]), round(a[1]), round(float(np.hypot(b[0], b[1])), 1), round(float(b[2]), 1)] for a, b in zip(SCR, t_) if a in LSCR], '뚜껑', {a: (b['MPa'], b['안전율'], b['자리']) for a, b in r['배터리 뚜껑'].items()}, flush=True); print('  나사 최대 [옆, 당김]', np.hypot(t_[:, 0], t_[:, 1]).max().round(), t_[:, 2].max().round(), t_[:, 2].min().round(), '뚜껑', {a: (b['MPa'], b['안전율'], b['자리']) for a, b in r['뚜껑'].items()})
        r['이음12_접착']['겉면'], r['이음23_접착']['겉면'] = bondsurf(g, u, J12), bondsurf(g, u, J23); print('   겉면', {n: {a: (b['안전율'], b['자리']) for a, b in v.items()} for n, v in r['겉면'].items()}, r['이음12_접착']['겉면'], r['이음23_접착']['겉면'])
        print('\n'+k, r['최대변위mm']); [print('  ', n, {a: (b['MPa'], b['안전율'], b['자리'], b['한점꼭대기MPa']) for a, b in v.items()}) for n, v in r['부위'].items()]; print('  ', r['이음12_접착'], '\n  ', '2-3', r['이음23_접착'])
        if Q.GPU: import fea_gpu as FU; sk_ = FU.skin(g); q = sk_[4]; a, b = [v.cpu().numpy() for v in FU.measure(S.view(-1, 6)[sk_[3]], (1, 0, 0))]
        else: a, b = C.measure(S, (1, 0, 0)); m = g.skin & (g.cov > .6); q = g.pts()[m]; a, b = a[m], b[m]
        q32 = q.astype(np.float32) if ic == 0 else q32; sf = np.minimum(C.S_IN/np.maximum(a, .05), C.S_LAY/np.maximum(b, .05)); page[k] = (q32, sf.astype(np.float32), u)
    # 자리마다 가장 나쁜 경우 2개 + 하드 랜딩만 잔 칸으로
    for k in names: R[k].setdefault('고를', [])
    for nm, box in ({} if ZO else SUB).items():
        f = lambda x: np.all([(x[..., a] > box[a][0]+5) & (x[..., a] < box[a][1]-5) for a in range(3)], 0); w = {k: float(np.sort(page[k][1][f(page[k][0])])[:50].mean()) for k in names}
        jn = [n for n, J in (('이음12_접착', J12), ('이음23_접착', J23)) if box[0][0]+8 < J < box[0][1]-8]; zq = lambda k, fc: min([R[k][n][fc]['안전율'] for n in jn if all(box[a][0] < R[k][n][fc]['자리'][a] < box[a][1] for a in (1, 2))] or [99]); zb = lambda k: zq(k, '맞댄 면'); zr = lambda k: zq(k, '고리 면')
        for gp, n1, n2 in ((lambda k: '참고' not in k and '순간' not in k, 3, 2), (lambda k: '순간' in k and '참고' not in k, 2, 1), (lambda k: '참고' in k and '순간' not in k, 1, 1), (lambda k: '참고 순간' in k, 1, 0)):      # 정적 목표 / 순간 / 참고 를 따로 골라 서로 밀어내지 않게
            for k in set(sorted(filter(gp, w), key=w.get)[:n1]) | set(k for z_ in (zb, zr) for k in sorted(filter(gp, names), key=z_)[:n2] if z_(k) < 99): R[k]['고를'].append(nm)
    setup[0] and g.S.free(); SB = sub(g, U, REC, names, R, TF=TF, ck=ck) if '--no-sub' not in sys.argv else {}
    pickle.dump(dict(page=page, X=g.X, names=names), open(C.WORK/(f'var_{VAR}.pkl' if VAR else f'body_{h}.pkl'), 'wb')); f = C.ROOT/'results_2m/fea_body.json'; VAR and print('부피', g.mass, '벽 g', float(((g.Ee > 1e3)*g.cov).sum()*g.d**3*.00124)); J = json.loads(f.read_text(encoding='utf8')) if f.exists() else {}; J[f'칸 {h} mm'+(' 고침: '+VAR if VAR else '')] = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), git=P['git'], 뜻=__doc__, 마디=g.nn, 경우=R, 부분확대={**(J.get(f'칸 {h} mm'+(' 고침: '+VAR if VAR else ''), {}).get('부분확대', {}) if any(q.startswith('--sub=') for q in sys.argv) else {}), **SB}, 만든법='python '+' '.join(sys.argv), 입력=dict(geom=(C.WORK/'geom.pkl').stat().st_mtime, global_=(C.WORK/'global.pkl').stat().st_mtime, legs=(C.WORK/'legs.pkl').stat().st_mtime, J23=str(MV.J23), BCUT=str(MV.BCUT))); f.write_text(json.dumps(C.clean(J), ensure_ascii=False, indent=1), encoding='utf8')
