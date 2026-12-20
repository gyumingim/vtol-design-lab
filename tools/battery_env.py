"""12-20 6S 배터리 칸: 실제로 들어가고 뒤 뚜껑으로 넣을 수 있는 가장 큰 상자 찾기. python tools/battery_env.py [결과 json]
153x45x34 (페이지 값) 는 755 g 6S 로는 너무 작음 (부피 234 cm3 -> 3.2 g/cm3. 실제 6S 5000~5200 은 약 2.0~2.3 g/cm3, 예: 155x48x49).
장애물 = 몸통 조각 (make_v3.fuselage, 비행기 자리) + 코 플러그 + 스파 + 닫힌 클램프 + 뿌리 커넥터 (꽂이·암). 폰·전장은 배터리 뒤에 넣는다고 봄 (자리는 임시).
길 찾기 = check_v3 의 way() 와 같은 방법 (옆모습 격자 2 mm, 4도, 위로 빼기)."""
import sys, json, pathlib, math, datetime, itertools
from collections import deque
import numpy as np, trimesh, manifold3d as m3, shapely
from shapely.geometry import Polygon
from shapely.affinity import rotate
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M, v3_params, rootconn as RC
NOSE_GAP = 5.0       # 코 플러그 뒤 끝 ~ 배터리 앞 끝 (CG 보고서 8 절 ①: 약 5 mm)
LIFT = 3.0           # 배터리 밑을 바닥에서 띄움 (같은 곳)
def obstacles(p):
    FP, COL, plug, seat = M.fuselage(p, M.SRC); BD = M.add(*FP); X, Z = p['sparX'], p['sparZ']
    SP = M.cyl((X, -p['sparEnd'], Z), (X, p['sparEnd'], Z), p['sparD']); PL = plug.translate([p['plugDX'], 0, 0])
    cl = M.add(*M.clamp()); RCN = M.add(RC.holder_body(), RC.female()); ob = M.add(BD, SP, cl, M.mir(cl), RCN, M.mir(RCN))
    return ob, PL, BD
def way(ob, L_, W_, H_, x0, z0):
    g = None; pr = (ob ^ m3.Manifold.cube([530, W_+1, 130]).translate([-65, -(W_+1)/2, -10])).rotate([90, 0, 0]).project()
    for q in pr.to_polygons(): k = Polygon(q).buffer(0); g = k if g is None else g.symmetric_difference(k)
    if g.bounds[1] < -50: g = shapely.affinity.scale(g, 1, -1, origin=(0, 0))
    shapely.prepare(g); gx, gz, ga = np.arange(-20, 340, 2.), np.arange(10, 190, 2.), np.arange(-80, 81, 4.); fr = np.zeros((len(gx), len(gz), len(ga)), bool); xx, zz = np.meshgrid(gx, gz, indexing='ij')
    for k, a_ in enumerate(ga): r = np.array(rotate(shapely.box(-L_/2, -H_/2, L_/2, H_/2), a_).exterior.coords); fr[:, :, k] = ~shapely.intersects(g, shapely.polygons(r[None]+np.stack([xx.ravel(), zz.ravel()], 1)[:, None])).reshape(xx.shape)
    st = [(i, j, int(np.abs(ga).argmin())) for i in np.argsort(np.abs(gx-x0-L_/2))[:2] for j in np.argsort(np.abs(gz-z0-H_/2))[:2]]; st = [t_ for t_ in st if fr[t_]]
    if not st: return None
    i0 = tuple(int(v) for v in st[0]); seen = {i0: None}; dq = deque([i0]); hit = None
    while dq:
        s_ = dq.popleft()
        if gz[s_[1]] > 180: hit = s_; break
        for d_ in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)):
            n_ = tuple(int(v) for v in np.add(s_, d_))
            if all(0 <= n_[i] < fr.shape[i] for i in range(3)) and n_ not in seen and fr[n_]: seen[n_] = s_; dq.append(n_)
    if hit is None: return None
    path = []; s_ = hit
    while s_: path.append([float(gx[s_[0]]), float(gz[s_[1]]), float(ga[s_[2]])]); s_ = seen[s_]
    return path[::-1]
def fits(ob, x0, z0, L_, W_, H_):
    b = m3.Manifold.cube([L_, W_, H_]).translate([x0, -W_/2, z0]); return (b ^ ob).volume() < 1e-3
def main():
    p = v3_params.read(); ob, PL, BD = obstacles(p); ob2 = ob+PL; x0 = PL.bounding_box()[3]+NOSE_GAP
    z0 = p['batZ0']+LIFT       # 페이지 배터리 밑면 (바닥 홈 위) + 3
    res = []
    for L_, W_ in itertools.product((150, 155, 160, 165, 170), (45, 48, 50, 52, 55)):
        for H_ in (34, 40, 44, 46, 48, 50, 52):      # 높이를 올리다 처음 안 되는 곳에서 멈춤 (더 높으면 더 안 됨)
            xs = next((x for x in np.arange(x0, x0+30.1, 1.0) if fits(ob2, x, z0, L_, W_, H_)), None)      # 코 쪽 가장 앞 자리 (1 mm 씩)
            pa = way(ob2, L_, W_, H_, xs, z0) if xs is not None else None
            res.append(dict(L=L_, W=W_, H=H_, 부피cm3=round(L_*W_*H_/1000, 1), 앞끝x=None if xs is None else float(xs), 길=bool(pa))); print(res[-1], flush=True)
            if not pa: break
    good = [r for r in res if r['길']]; best = max(good, key=lambda r: r['부피cm3']) if good else None
    out = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), x0=round(x0, 2), z0=round(z0, 2), 코플러그끝=round(PL.bounding_box()[3], 2), 결과=res, 가장큰것=best)
    print('가장 큰 것', best, 'x0', round(x0, 1), 'z0', round(z0, 1))
    if len(sys.argv) > 1: json.dump(out, open(sys.argv[1], 'w', encoding='utf8'), ensure_ascii=False, indent=1)
if __name__ == '__main__': main()
