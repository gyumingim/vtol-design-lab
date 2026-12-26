"""안쪽 스파 (Ø20/16) 구멍의 살과 무름을 진짜 단면에서 풂 -> out/spar_ring.json, 그 값으로 보를 다시 풀어 구멍마다 안전율. python spar_ring.py fe | beam
fe: 저장된 STEP 을 y 로 잘라 평면 응력 (hub_ring_fe.fe). 살 = 그 y 의 꽉 찬 고리 (RD) 안 + 겉껍질. 1 N/mm 를 위 / 아래로 눌렀을 때 최대 응력 s1 (MPa) 과 처짐 c1 (mm)."""
import sys; from hub_ring_fe import *
SX, SZ = 207., 73.5; ST = [('C1F_R', 118., 25.4), ('C1F_R', 135., 22.3), ('C1F_R', 153., 25.4), ('C2_R', 157.5, 25.4), ('C2_R', 180., 22.3), ('C2_R', 180., 23.8), ('C2_R', 230., 22.3), ('C2_R', 230., 23.8), ('C2_R', 280., 22.3), ('C2_R', 303., 24.6), ('C2_R', 317., 24.6), ('C2_R', 335., 22.3), ('C2_R', 350., 24.6), ('C3I_R', 384., 26.8), ('C3I_R', 389., 26.8), ('C3O_R', 393., 26.8), ('C3O_R', 400., 26.8), ('C3O_R', 407., 26.8)]
def run():
    o = []; P = {}
    for n, y, RD in ST:
        if n not in P: m = load(n); P = {n: trimesh.Trimesh(m.vertices[:, [1, 0, 2]], m.faces, process=False)}
        S = cut(P[n], y); S = S if S.geom_type == 'Polygon' else max(S.geoms, key=lambda q: q.area); S = S.intersection((shapely.box(SX-20, 58, SX+20, 200) if n[:2] == 'C3' else shapely.box(SX-45, 0, SX+45, 200)))
        for s in (1, -1): S = S if S.geom_type == 'Polygon' else max(S.geoms, key=lambda q: q.area); a, at, p9 = fe(S, s, RD, h=.2, c0=(SX, SZ), r0_=10.2, sh=.8, rmax=16.); o.append(dict(part=n, y=y, RD=RD, dir=s, s1=round(a, 3), p995=p9, c1=fe.comp, at=at)); print(*o[-1].values(), flush=True)
    (HERE/'out/spar_ring.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), rows=o), ensure_ascii=False, indent=1), encoding='utf8')
if __name__ == '__main__': run()
