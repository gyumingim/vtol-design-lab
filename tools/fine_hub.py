"""붐 허브의 센 자리 하나를 0.5 mm 안팎 칸으로 따로 풀어 1.5 mm 칸 읽기가 맞는지 봄 (12-25 밤). 자른 면 = 1.5 mm 풀이 (fea_local hub 가 남긴 u_hub*.pkl) 의 변위.
python tools/fine_hub.py <pkl> <x0:x1:y0:y1:z0:z1> <칸> [경우 글자]  -> results_2m/fine_hub.json"""
import sys, json, pickle, types, datetime, numpy as np; fp, bx, h, *w = sys.argv[1:]; h = float(h); sys.argv = ['x', 'none']
import fea_core as C, fea_grid as Q, fea_surf as SF, manifold3d as m3; bx = [float(v) for v in bx.split(':')]; bx = [(bx[2*i], bx[2*i+1]) for i in range(3)]
G = pickle.load(open(C.WORK/'geom.pkl', 'rb')); P = G['meta']; p = P['p']; B = P['hub']; BZ = p['boomZ']; V, F = G['geo']['hub']; m = m3.Manifold(m3.Mesh(V.astype(np.float32), F.astype(np.uint32)))
m = m3.Manifold.batch_boolean([m, *[m3.Manifold.cylinder(BZ+9-(B['seat']-1), 1.8, 1.8, 48).translate([x, B['sy'], B['seat']-1]) for x in B['screws']]], m3.OpType.Add) ^ m3.Manifold.cube([b-a for a, b in bx]).translate([a for a, _ in bx]); q = m.to_mesh(); V, F = np.asarray(q.vert_properties)[:, :3].astype(float), np.asarray(q.tri_verts)
J = pickle.load(open(fp, 'rb')); gp = Q.Grid.__new__(Q.Grid); gp.__dict__.update(J['grid']); dS = lambda x: np.min([np.hypot(x[..., 0]-s, x[..., 1]-B['sy']) for s in B['screws']], 0); zin = lambda x: (x[..., 2] > B['seat']-1) & (x[..., 2] < BZ+9)
g = Q.Grid(V, F, h=h, walls=99, solid=lambda x: np.ones(len(x), bool), emod=lambda x, e, c: np.where((dS(x) < 1.8) & zin(x), 200e3*c, e), name='허브 잔 칸'); print('마디', g.nn, '분해 메모리 어림 GB', round(2.5e-8*(3*g.nn)**(4/3)*8/8, 1)); assert g.nn < 62000, '데스크톱에는 너무 큼'
on = np.zeros(len(g.P), bool)
for ax in range(3):
    for v in bx[ax]: on |= (np.abs(g.P[:, ax]-v) < 1e-2) & (np.abs(g.N[:, ax]) > .99)
pt, kw = g.P[on], 3e4*g.W[on]; i, s = gp.locate(pt); Nq = Q.shp(s)[0]; g.spring(pt, kw); g.solve_setup(); ns = [n for n in J['names'] if any(t in n for t in w)] if w else J['names'][:16]
UP = [J['U'][J['names'].index(n)].astype(float) for n in ns]; UU = g.solve(np.array([g.fpoint(pt, np.einsum('ma,max->mx', Nq, u[gp.con[i]])*kw[:, None]) for u in UP])); inn = lambda x: np.all([(x[:, a] > bx[a][0]+2) & (x[:, a] < bx[a][1]-2) for a in range(3)], 0); ex = lambda x: dS(x) < 4.5; R = {}
for n, u0, u in zip(ns, UP, UU):
    r = R[n] = {}
    for t, a, uu, fl in (('1.5 mm 칸 (전)', gp, u0, 0.), *[(f'1.5 mm 칸, 빈 칸 {f}', gp, u0, f) for f in (.1, .2, .35)], (f'{h} mm 칸 (전)', g, u, 0.), (f'{h} mm 칸, 빈 칸 0.2', g, u, .2)):
        SF.FILL = fl
        for RR in (1.,): r[f'{t}, 반지름 {RR:.0f}'] = {k: (v['안전율'], v['자리'], v['한점꼭대기MPa']) for k, v in SF.hot(a, uu, (0, 1, 0), ex, inn, R=RR).items()}
    print(n[:44], {k: (v['층 사이'], v['층 사이 (전단 11.4)'][0]) for k, v in r.items()}, flush=True)
json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻=__doc__, 상자=bx, 경우=R), open(C.ROOT/'results_2m/fine_hub.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
