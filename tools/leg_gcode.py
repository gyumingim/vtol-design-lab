"""다리 3mf G-code 에서 레일이 들어갈 자리가 비었는지, 레일을 넣는 길이 막히지 않는지. python tools/leg_gcode.py <PLA_4 3mf> <다리·레일 STL 폴더> [결과 json]
G-code 의 다리 선 (서포트 뺌) 을 폭 0.42 mm 띠로 보고 비행기 자리로 옮긴 뒤, 레일 단면 (걸쇠 팔 뺌) 과 겹친 넓이를 층마다 더함. 레일 틈이 0.3 이라 띠가 겹치면 진짜 막힘."""
import sys, re, json, zipfile, pathlib, datetime, numpy as np, trimesh, shapely, shapely.affinity
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M, legs_place as L
from shapely.ops import unary_union
def layers(f, pl):
    X = Y = 0.; Z = 0.; t = ''; E = {}
    for l in zipfile.ZipFile(f).read(f'Metadata/plate_{pl}.gcode').decode('utf8', 'ignore').splitlines():
        if l.startswith('; FEATURE:'): t = l[10:].strip()
        elif l.startswith('; Z_HEIGHT:'): Z = round(float(l.split(':')[1]), 3)
        elif l[:3] in ('G1 ', 'G2 ', 'G3 '):
            q = dict(re.findall(r'([XYE])(-?[\d.]+)', l)); x, y = float(q.get('X', X)), float(q.get('Y', Y))
            if float(q.get('E', 0)) > 0 and ('X' in q or 'Y' in q) and 'upport' not in t and t not in ('Skirt', 'Brim', 'Custom', 'Prime tower'): E.setdefault(Z, []).append(((X, Y), (x, y)))
            X, Y = x, y
    return E
def main():
    f, src = sys.argv[1:3]; M.OUT = pathlib.Path(src); d = L.page(); P = dict(L.placed(d=d)); out = {}
    for pl, k, key, s in ((2, '07_', 'front', '앞'), (3, '08_', 'rear', '뒤')):
        E = layers(f, pl); m = trimesh.load(next(M.OUT.glob(k+'*.stl'))); a = np.concatenate([np.array(v).reshape(-1, 2) for z, v in E.items()]); o = (a.min(0)+a.max(0))/2-m.bounds[:, :2].mean(0)
        T, _ = L.kabsch(*d[key]); rail = P[f'다리 레일 {s}']; rc = rail.split(only_watertight=False); arm = min(range(len(rc)), key=lambda i: rc[i].volume); r = {}
        for z in sorted(E):
            if z > 11: break
            q = np.array(E[z])-o; w = np.c_[q.reshape(-1, 2), np.full(2*len(q), z-.1), np.ones(2*len(q))]@T.T; za = w[0, 2]; lines = shapely.linestrings(w[:, :2].reshape(-1, 2, 2)); tr = shapely.STRtree(lines)
            G = []
            for i, c in enumerate(rc):
                g = L.loops(c, za)
                if g: G.append((i, g[0].difference(unary_union(g[1:])) if len(g) > 1 else g[0]))
            for nm, dx, use in [('제자리', 0., G)]+[(f'앞으로 {v:.0f}', v, [q_ for q_ in G if q_[0] != arm]) for v in (3, 6, 9, d['slide'])]:
                if not use: continue
                R = shapely.affinity.translate(unary_union([q_[1] for q_ in use]), dx, 0)      # 다리를 앞으로 (-x) = 레일을 뒤로
                h = tr.query(R, 'intersects'); ar = unary_union(shapely.buffer(lines[h], .21, cap_style='flat')).intersection(R).area if len(h) else 0.; r[nm] = r.get(nm, 0.)+ar*.2
        # 내리기: 앞으로 다 민 자리에서 다리가 아래로 = 레일이 위로. 다리 층 z 는 그보다 낮던 레일 단면을 모두 만남
        cs = [(zz, [x[0].difference(unary_union(x[1:])) if len(x) > 1 else x[0] for i, c in enumerate(rc) if i != arm for x in [L.loops(c, zz)] if x]) for zz in np.arange(rail.bounds[0][2]+.1, rail.bounds[1][2], .5)]; up = 0.
        for z in sorted(E):
            if z > 11: break
            q = np.array(E[z])-o; w = np.c_[q.reshape(-1, 2), np.full(2*len(q), z-.1), np.ones(2*len(q))]@T.T; G = [g for zz, k_ in cs if zz <= w[0, 2]+.01 for g in k_]
            if G:
                R = shapely.affinity.translate(unary_union(G), d['slide'], 0); lines = shapely.linestrings(w[:, :2].reshape(-1, 2, 2)); h = shapely.STRtree(lines).query(R, 'intersects')
                if len(h): up += unary_union(shapely.buffer(lines[h], .21, cap_style='flat')).intersection(R).area*.2
        r['내리기'] = up; out[f'다리 {s} 한 벌'] = {a_: round(b_, 2) for a_, b_ in r.items()}
    print(json.dumps(out, ensure_ascii=False, indent=1)); len(sys.argv) > 3 and pathlib.Path(sys.argv[3]).write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 방법=__doc__, 겹침_mm3=out), ensure_ascii=False, indent=1), encoding='utf8')
if __name__ == '__main__': main()
