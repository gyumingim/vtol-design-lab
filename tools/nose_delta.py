"""12-21 추력선 내림 (대칭 코): 바뀐 출력물의 순무게·x 차이 (같은 G-code 자로 전/후). python tools/nose_delta.py <전 3mf 폴더> <새 3mf 폴더> <전 STL 폴더> <새 STL 폴더> [결과 json]
무게 = gcode_net 순무게 (서포트·브림 뺌), x = 출력 STL 의 겉면 무게중심 (출력 자세 축 -> 비행기 x, 양 끝 x 가 전/후 같다고 봄: 조각 경계는 안 바뀜)."""
import sys, json, pathlib, numpy as np, trimesh
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import gcode_net as G
# 이름 -> (cg 표 이름 앞부분, 3mf 파일, 3mf 부품 이름 앞부분, STL 이름 앞부분, 출력 Z 가 비행기 +x 인가 (UP_X) / -x 인가 (DN_X))
PARTS = [('출력 몸통 1', 'PLA_1_몸통', '01_몸통조각_1of4', '01_몸통조각_1of4', -1), ('출력 몸통 2', 'PLA_1_몸통', '01_몸통조각_2of4', '01_몸통조각_2of4', 1),
         ('출력 몸통 이음고리 1-2', 'PLA_1_몸통', '01_몸통_이음고리_조각1-2', '01_몸통_이음고리_조각1-2', 1), ('출력 코 모터 받침 플러그', 'PETG_1_나머지', '19_', '19_', 1)]
def grams(d, f, k): return sum(float(v['g']) for q in G.run(pathlib.Path(d)/f'{f}.3mf') for n, v in q['parts'].items() if n.startswith(k))
def cz(d, k): t = trimesh.load(next(pathlib.Path(d).glob(k+'*.stl'))); return float((t.triangles_center[:, 2]*t.area_faces).sum()/t.area)
def main():
    a3, b3, aS, bS = sys.argv[1:5]; out = {}
    for n, f, k, s, sg in PARTS:
        g0, g1 = grams(a3, f, k), grams(b3, f, k); out[n] = dict(g_전=round(g0, 1), g_새=round(g1, 1), dg=round(g1-g0, 1), dx=round(sg*(cz(bS, s)-cz(aS, s)), 1))
    print(json.dumps(out, ensure_ascii=False, indent=1))
    if len(sys.argv) > 5: pathlib.Path(sys.argv[5]).write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding='utf8')
if __name__ == '__main__': main()
