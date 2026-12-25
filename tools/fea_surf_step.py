# 계단 판 시험 (12-25): 덧댐 끝 (두께 5.5 → 3) 과, 그 끝에서 0.5 mm 떨어져 다른 덩이가 선 '좁은 틈' (칸 1.5 보다 좁아 한 칸이 양쪽에 걸침: 클램프 받침 옆에서 0.33 이 나온 모양). 격자를 밀어 끝 칸의 채움을 바꿔 가며 겉면 값을 칸 0.5 정답과 비교. 자유 끝면 수직 응력은 0 이어야 함.  python tools/fea_surf_step.py FILL=0.2,0.35,0.5
import sys; sys.path.insert(0, 'tools'); import numpy as np, manifold3d as m3, contextlib, io, fea_grid as Q, fea_surf as SF
LX, W_, A, B, GAP = 15., 6., 5.5, 3., .5; EX = np.array([1., 0, 0]); FL = next(([float(q) for q in x[5:].split(',')] for x in sys.argv if x.startswith('FILL=')), [SF.FILL])
def solve(h, n, off, kind):
    c = lambda x, y, a: m3.Manifold.cube((x, y, W_)).translate((a, 0, 0)); m = c(LX, B, 0)+c(LX, A, -LX); m = m+c(LX-GAP, A, GAP) if kind == '틈' else m; q = m.to_mesh(); V = np.asarray(q.vert_properties)[:, :3].astype(float)
    with contextlib.redirect_stdout(io.StringIO()):
        g = Q.Grid(V, np.asarray(q.tri_verts), h=h, walls=99, solid=lambda x: np.ones(len(x), bool), n=n, name='t', org=V.min(0)-off); g.spring(g.P[::9], 1e-4*np.ones(len(g.P[::9]))); f = 0; F = 10*B*W_
        for s, x0, t in ((1, LX, A if kind == '틈' else B), (-1, -LX, A)):
            k = (g.N[:, 0]*s > .99) & (np.abs(g.P[:, 0]-x0) < .01); y = g.P[k][:, 1]-t/2; w = g.W[k]; M = F*(B/2-t/2) if kind != '휨' else 15*B*B*W_/6; f = f+g.fpoint(g.P[k], (s*(F*(kind != '휨')/w.sum()+M*y/(w*y*y).sum())*w)[:, None]*EX)
        g.solve_setup(); u = g.solve(f[None])[0]
        try: g.S.free()
        except Exception: pass
        return g, u
near = lambda p: (np.abs(p[:, 0]) > 6) | (np.abs(p[:, 2]-W_/2) > 2)
read = lambda g, u: {k: (v['MPa'], v['자리'], round(v['겉면힘MPa']/v['MPa'], 2)) for k, v in SF.hot(g, u, EX, near).items()}
bad = 0
for kind in ('당김', '휨', '틈'):
    g, u = solve(.5, 6, np.array([.0001]*3), kind); T = read(g, u); print(kind, '정답 (칸 0.5)', T, flush=True); O = {}
    for fx in (.1, .2, .34, .5, .8):
        for fy in (.15, .34, .67, .9):
            g, u = solve(1.5, 12, np.array([(fx*1.5-LX) % 1.5, (fy*1.5-A) % 1.5, .2]), kind)
            for fl in FL: SF.FILL = fl; R = read(g, u); k = (np.abs(g.P[:, 0]) < .01) & (g.N[:, 0] > .9) & (np.abs(g.P[:, 2]-W_/2) < 2); O.setdefault(fl, []).append((*[R[a][0]/T[a][0] for a in R], float(np.abs(SF.at(g, u, g.P[k]-g.N[k]*.02)[:, 0]).max()), fx, fy, R['층 사이'][1])); print('  ', kind, fl, fx, fy, *[f'{R[a][0]/T[a][0]:.2f}/{R[a][2]:.2f}' for a in R], R['층 사이'][1], flush=True)
    for fl, o in O.items(): a = np.array([x[:4] for x in o]); i = a[:, 1].argmax(); print(kind, 'FILL', fl, '값/정답 (작은~큰): 층 안 %.2f~%.2f | 층 사이 %.2f~%.2f | 전단 포함 %.2f~%.2f | 자유 끝면 수직응력 최대 %.1f'%(a[:, 0].min(), a[:, 0].max(), a[:, 1].min(), a[:, 1].max(), a[:, 2].min(), a[:, 2].max(), a[:, 3].max()), '| 층 사이 최대인 때 끝칸 참', o[i][4:6], '자리', o[i][6], flush=True)
