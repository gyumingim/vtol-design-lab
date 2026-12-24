"""칸보다 좁은 틈의 공정한 표준 문제 (12-25, gap_bridge_case.json 대신). python tools/fea_gap_test.py -> results_2m/fea_gap_test.json
판 두 장 (40 x 3 x 4 mm) 이 0.5 mm 틈을 두고 나란하고 x < 8 에서만 이어짐. 두 판 끝을 위아래로 1 N 씩 벌림. 도형은 모든 풀이에서 같음 (살을 빼거나 더하지 않음). 칸 크기 3단계 x 격자 옮김 4번.
답 = 외팔보 식 (휨 + 전단). 틈이 칸 안에서 붙으면 벌어짐과 응력이 작게 나옴."""
import fea_core as C, fea_grid as Q, numpy as np, manifold3d as m3, json, datetime
b, t, gp, L0, L = 3., 4., .5, 8., 40.; bx = lambda x0, x1, z0, z1: m3.Manifold.cube([x1-x0, b, z1-z0]).translate([x0, 0, z0]); m = bx(0, L, 0, t)+bx(0, L, t+gp, 2*t+gp)+bx(0, L0, 0, 2*t+gp); q = m.to_mesh(); V, F = np.asarray(q.vert_properties)[:, :3].astype(float), np.asarray(q.tri_verts)
E = C.E_PLA; l = L-L0; I = b*t**3/12; th = 2*(l**3/(3*E*I)+l/(5/6*E/(2*(1+C.NU))*b*t)); xs = L0+10.; sth = (L-xs)*t/2/I; R = {}
def run(h, sh):
    g = Q.Grid(V, F, h=h, walls=99, solid=lambda x: np.ones(len(x), bool), org=V.min(0)-np.array(sh)*h, name='틈'); k = (g.N[:, 0] < -.99) & (g.P[:, 0] < .01); g.spring(g.P[k], 1e4*g.W[k]); f = 0; e = (g.N[:, 0] > .99) & (g.P[:, 0] > L-.01); up = g.P[:, 2] > t+gp/2
    for s, w in ((1, e & up), (-1, e & ~up)): f = f+g.fpoint(g.P[w], np.array([[0, 0, s]])*g.W[w][:, None]/g.W[w].sum())
    g.solve_setup(); u = g.solve(f[None])[0]; S = g.stress(u); o = []
    for w in (e & up, e & ~up): i, s_ = g.locate(g.P[w]); o.append(float(np.einsum('ma,ma->m', Q.shp(s_)[0], u[g.con[i]][..., 2]).mean()))
    p = g.pts(); c = (np.abs(p[..., 0]-xs) < 2) & (g.cov > .9); X = np.abs(np.where(p[..., 2] > t+gp/2, p[..., 2]-(1.5*t+gp), p[..., 2]-t/2)); ex = np.where(p[..., 2] > t+gp/2, -1, 1)*(np.where(p[..., 2] > t+gp/2, p[..., 2]-(1.5*t+gp), p[..., 2]-t/2))*(L-p[..., 0])/I
    kk = float((S[..., 0][c]*ex[c]).sum()/(ex[c]**2).sum()); g.S.free(); return round((o[0]-o[1])/th, 3), round(abs(kk), 3)
for h in (3., 1.5, .75, .25):
    r = [run(h, s) for s in ((0, 0, 0), (.25, .25, .25), (.5, .5, .5), (.75, .75, .75))[:(4 if h > .3 else 1)]]; R[f'칸 {h} mm'] = dict(벌어짐_나누기_답=[a for a, _ in r], 휨응력_나누기_답=[a for _, a in r], 틈속_칸수=round(gp/h, 2)); print(h, R[f'칸 {h} mm'], flush=True)
json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻=__doc__, 답_벌어짐_mm=th, 결과=R), open(C.ROOT/'results_2m/fea_gap_test.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
