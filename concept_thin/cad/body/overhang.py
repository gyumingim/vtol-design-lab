"""인쇄 자세에서 허공에 떠서 시작하는 자리 찾기: 0.5 mm 마다 자른 면이 아래 면을 0.65 (52도) 넓힌 것 밖으로 나온 조각. python overhang.py [이름..] -> out/overhang.json"""
from slice_all import *
_f = OUT/'overhang.json'; R = json.load(open(_f, encoding='utf8')) if _f.exists() and len(sys.argv) > 1 else {}
for n in sys.argv[1:] or [k for p in PLATES.values() for k in p if '_' not in k]:
    q = posed(n); b = q.bounding_box(); z0, z1 = b[2], b[5]; prev = q.slice(z0+.15); bad = []; R0 = np.linalg.inv(np.vstack([posem(n), [0, 0, 0, 1]]))
    for z in np.arange(z0+.65, z1, .5):
        s = q.slice(z); d = s-prev.offset(.65, m3.JoinType.Round, 2., 24)
        for c in d.decompose():
            a = c.area(); w = c.offset(-.4, m3.JoinType.Round, 2., 16).area()
            if a > 4 and w > .5: x = c.bounds(); p = np.array([(x[0]+x[2])/2, (x[1]+x[3])/2, z, 1]); bad.append((round(a, 1), round(float(z-z0), 1), np.round((R0@p)[:3], 0).tolist(), [round(x[2]-x[0], 1), round(x[3]-x[1], 1)]))
        prev = s
    bad.sort(reverse=True); R[n] = bad[:12]; print(n, len(bad), bad[:7], flush=True)
json.dump(R, open(OUT/'overhang.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
