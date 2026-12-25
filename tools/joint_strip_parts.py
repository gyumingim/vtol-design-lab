"""12-25 (사) 날개 이음 PLA 띠 초안: 이음 1-2 (y 193.5) 와 2-3 (y 369.3) 의 윗면·아랫면에 덧붙이는 0.6 mm 계단 띠. 날개 겉선을 따라 잰 길이로 펴서 납작하게 뽑고, 붙일 때 휨.
판 바닥 면 (가장 넓은 겹) 이 날개에 붙는 면. 줄은 이음을 가로지름 (출력 자세에서 y 방향). python tools/joint_strip_parts.py -> results_2m/joint_strip/. 계산값, 시편 합격 전에는 날개에 안 붙임."""
import sys, json, pathlib, datetime, pickle; sys.path.insert(0, str(pathlib.Path(__file__).parent)); import fea_core as C, make_v3 as M, numpy as np, trimesh, manifold3d as m3
from shapely.geometry import box as sb
G = pickle.load(open(C.WORK/'geom.pkl', 'rb'))['geo']; W = trimesh.Trimesh(*[np.asarray(a) for a in G['wingR']], process=True); X0, X1 = 155., 349.5; JT = {'1-2': (193.5, (30, 22, 14)), '2-3': (369.3, (34, 24, 14))}; HUB = (149., 316.); X1L = 343.      # 2-3 아랫면은 x 343 에서 끊음 (통합 담당 12-25)
def outer(y):
    d = max(W.section([0, 1, 0], [0, y, 0]).discrete, key=lambda q: np.ptp(q[:, 0]))[:, [0, 2]]; d = d[:-1] if np.allclose(d[0], d[-1]) else d; a, b = d[:, 0].argmin(), d[:, 0].argmax(); lo, hi = sorted((a, b)); p, q = d[lo:hi+1], np.r_[d[hi:], d[:lo+1]]; o = [s if s[0, 0] < s[-1, 0] else s[::-1] for s in (p, q)]; m = [np.interp(250, s[:, 0], s[:, 1]) for s in o]; return {'윗면': o[int(np.argmax(m))], '아랫면': o[int(np.argmin(m))]}
def curve(s, a, b):      # 겉선 토막: 길이, 가장 작은 둥글기 (3 mm 간격으로 고른 점)
    t = np.r_[0, np.cumsum(np.linalg.norm(np.diff(s, axis=0), axis=1))]; ta, tb = np.interp([a, b], s[:, 0], t); u = np.linspace(ta, tb, max(4, int((tb-ta)/3)+1)); q = np.c_[np.interp(u, t, s[:, 0]), np.interp(u, t, s[:, 1])]; v = np.diff(q, axis=0); th = np.unwrap(np.arctan2(v[:, 1], v[:, 0])); k = np.abs(np.diff(th))/(u[1]-u[0]); i = int(k.argmax()); return float(tb-ta), 1/max(k.max(), 1e-6), float(q[i+1, 0]), float(1/max(np.sort(k)[-4], 1e-6))
def strip(L, w):
    g = [M._pr(sb(-L/2, -b/2, L/2, b/2).buffer(-2).buffer(2, quad_segs=12), .2*i, .2*(i+1)+(.01 if i < 2 else 0)) for i, b in enumerate(w)]; return g[0]+g[1]+g[2]
if __name__ == '__main__':
    dst = pathlib.Path(__file__).resolve().parent.parent/'results_2m'/'joint_strip'; dst.mkdir(exist_ok=True); R = {'만든때': datetime.datetime.now().isoformat(timespec='seconds'), '띠': {}}; tot = 0
    for j, (y, w) in JT.items():
        base = outer(y-1.); far = max(float(np.abs(np.interp(xs, outer(y+d)[f][:, 0], outer(y+d)[f][:, 1])-np.interp(xs, base[f][:, 0], base[f][:, 1])).max()) for d in (-w[0]/2, w[0]/2) for f in base for xs in [np.arange(HUB[1] if j == '2-3' and f == '아랫면' else X0, X1, 2.)]); print(j, '띠 자리 안에서 날개 겉선 차이 mm (허브 자리 뺌)', round(far, 2)); assert far < .1
        for f, s in base.items():
            a = HUB[1] if j == '2-3' and f == '아랫면' else X0; b_ = X1L if j == '2-3' and f == '아랫면' else X1; L, r, xr, r4 = curve(s, a, b_); m = strip(L, w); t = M.tm(m); assert t.is_watertight; n = f'52_날개띠_{j}_{f}_2장_초안.stl'; t.export(dst/n); g = m.volume()*1.24e-3; tot += 2*g
            R['띠'][f'{j} {f}'] = {'x': [round(a, 1), b_], '길이': round(L, 1), '폭 (겹마다)': w, '장당 g': round(g, 2), '가장 작은 둥글기 mm': round(r, 1), '그 자리 x': round(xr, 1), '겉 변형 % (0.6/2R)': round(30/r, 2), '넷째로 작은 둥글기': round(r4, 1), '붙는 넓이 mm2': round(L*w[0])}
    A = sum(2*v['붙는 넓이 mm2'] for v in R['띠'].values()); R['띠 8장 g'] = round(tot, 1); R['에폭시 g (0.1 mm)'] = round(A*.1*1.15e-3, 1); R['모두 g'] = round(tot+A*.1*1.15e-3, 1); (dst/'joint_strip_parts.json').write_text(json.dumps(R, ensure_ascii=False, indent=1), encoding='utf8'); print(json.dumps(R, ensure_ascii=False, indent=1))
