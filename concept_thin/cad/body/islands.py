"""허공에서 시작하는 섬 찾기: 인쇄 자세로 0.2 층마다 잘라 아래 층에서 0.35 넘게 떨어진 조각을 찾음. python islands.py [부품 ...] -> out/islands.json"""
from body_lib import *; import slice_all as SA
f = OUT/'islands.json'; J = json.load(open(f, encoding='utf8')) if f.exists() else {}
for n in sys.argv[1:] or [p for q in SA.PLATES.values() for p in q if '_' not in p]:
    m = SA.posed(n); T = np.vstack([SA.posem(n), [0, 0, 0, 1]]); b = m.bounding_box(); m = m.translate((0, 0, -b[2])); H = b[5]-b[2]; prev = None; o = []
    for z in np.arange(.1, H, .2):
        c = m.slice(float(z)); P_ = c.decompose()
        if prev is not None and len(P_) > 0:
            for d in P_:
                if d.area() > .02 and (d^prev.offset(.35, m3.JoinType.Round, 2., 16)).area() < 1e-3: x0, y0, x1, y1 = d.bounds(); q = np.linalg.inv(T)@[(x0+x1)/2, (y0+y1)/2, z+b[2], 1]; o.append(dict(z=round(float(z), 1), mm2=round(d.area(), 2), size=[round(x1-x0, 1), round(y1-y0, 1)], at=np.round(q[:3], 1).tolist()))
        prev = c
    J[n] = o; print(n, len(o), o, flush=True); f.write_text(json.dumps(J, ensure_ascii=False, indent=0), encoding='utf8')
