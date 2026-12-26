"""맞댄 면의 진짜 단면 계수 Z (만든 그물을 자름): 겉벽에서 t mm 안쪽까지의 띠만, 구멍은 뺌, 무게중심 둘레 -> out/sections.json. python sections.py
한 면의 두 조각, 왼쪽과 오른쪽 가운데 작은 쪽을 씀. y 411 은 띠 옆의 꽉 찬 패드 (pad411) 를 안 셈 (허브 쪽에 짝이 생기면 이보다 나음)."""
import json, datetime, numpy as np, walls; from seat_ring import cut, trimesh, shapely, HERE, D, W
wide = walls.wide
def Z(n, y, t):
    v, f = D[n]; v = np.asarray(v, float)[:, [1, 0, 2]]; s = -1 if v[:, 0].mean() < 0 else 1; S = cut(trimesh.Trimesh(v, f, process=False), s*y); S = S if S.geom_type == 'Polygon' else max(S.geoms, key=lambda q: q.area)
    B = S.difference(shapely.Polygon(S.exterior).buffer(-t)); h = .05; x0, z0, x1, z1 = B.bounds; zs = np.arange(z0+h/2, z1, h); w = np.array([B.intersection(shapely.LineString([(x0-1, q), (x1+1, q)])).length for q in zs]); A = w.sum()*h; zc = (w*zs).sum()*h/A; I = (w*(zs-zc)**2).sum()*h
    return dict(part=n, y=y, t=round(t, 2), A=round(A, 1), I=round(I), Z=round(I/max(z1-zc, zc-z0)), z_max=round(max(z1-zc, zc-z0), 2))
def main():
    r5, r2 = wide(W['rims']['645']), wide(W['rims']['820'])
    R = [Z(n+s, y, t) for n, y, ts in (('W1_', 411.5, (.5, 1.85, 3., W['band411'])), ('W1_', 644.5, (.5, r5)), ('W2_', 645.5, (.5, r5)), ('W2_', 819.5, (.5, r2)), ('W3_', 820.5, (.5, r2))) for t in ts for s in 'RL']
    [print(r) for r in R]; (HERE/'out/sections.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), air=walls.air_hash(), rows=R), ensure_ascii=False, indent=1), encoding='utf8')
if __name__ == '__main__': main()
