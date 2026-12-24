"""STL 껍질 결함 찾기: 겹치거나 뒤집힌 껍질 (슬라이서가 채우거나 버리는 곳). python tools/shell_scan.py <STL 폴더 ...> [결과 json]
출력 z 로 1 mm 마다 자른 선 (바깥 법선으로 방향을 줌) 을 조각 면으로 나누고, 조각마다 감김 수 w 를 셈. 정상 = 0 (빔) / 1 (참). w < 0 = 빈 자리끼리 겹침·뒤집힘 → 슬라이서가 채움 (위험). w > 1 = 참끼리 겹침 → 슬라이서가 합침 (모양 그대로)."""
import sys, json, pathlib, datetime, numpy as np, trimesh, shapely
from concurrent.futures import ProcessPoolExecutor
DZ, AMIN = 1.0, .5
def scan(f):
    t = trimesh.load(f); r = dict(파일=pathlib.Path(f).name, 닫힘=bool(t.is_watertight), 부피=round(float(t.volume), 1), 뒤집힌덩어리=[], 채워짐_mm3=0., 겹친참_mm3=0., z채워짐=[])
    c = t.split(only_watertight=False); r['덩어리'] = len(c); r['뒤집힌덩어리'] = [round(float(q.volume), 2) for q in c if q.volume < -.5]; lo, hi = t.bounds[:, 2]
    for z in np.arange(lo+min(.3, (hi-lo)/3)+.0137, hi, DZ):
        s, fi = trimesh.intersections.mesh_plane(t, [0, 0, 1], [0, 0, z], return_faces=True)
        if not len(s): continue
        s = s[:, :, :2]; n = t.face_normals[fi][:, :2]; d = s[:, 1]-s[:, 0]; k = d[:, 0]*n[:, 1]-d[:, 1]*n[:, 0] > 0; s[k] = s[k][:, ::-1]; L = np.hypot(*(s[:, 1]-s[:, 0]).T) > 1e-6; s = np.round(s[L], 4)      # 참이 왼쪽
        g = shapely.get_parts(shapely.polygonize([shapely.unary_union(shapely.linestrings(s))]))
        for q in g:
            if q.area < AMIN or q.buffer(-.03).is_empty: continue      # 얇은 실 (숫자 오차) 은 뺌
            p = np.array(q.buffer(-.03).representative_point().coords[0]); a, b = s[:, 0]-p, s[:, 1]-p; w = round(float(np.arctan2(a[:, 0]*b[:, 1]-a[:, 1]*b[:, 0], (a*b).sum(1)).sum()/(2*np.pi)))
            if w < 0: r['채워짐_mm3'] += q.area*DZ; r['z채워짐'].append(round(float(z-lo), 1))
            elif w > 1: r['겹친참_mm3'] += q.area*DZ
    z_ = r['z채워짐']; r['z채워짐'] = [min(z_), max(z_)] if z_ else []; r['채워짐_mm3'] = round(r['채워짐_mm3'], 1); r['겹친참_mm3'] = round(r['겹친참_mm3'], 1); return r
def main():
    A = sys.argv[1:]; out = A.pop() if A[-1].endswith('.json') else None; F = [str(f) for d in A for f in sorted(pathlib.Path(d).glob('*.stl'))]
    with ProcessPoolExecutor(10) as ex: R = list(ex.map(scan, F))
    bad = [r for r in R if r['채워짐_mm3'] > 0 or r['뒤집힌덩어리'] or not r['닫힘']]; print('파일', len(R), '위험', len(bad))
    for r in R:
        if r in bad or r['겹친참_mm3'] > 0: print('위험' if r in bad else '겹친 참 (모양 그대로)', json.dumps(r, ensure_ascii=False))
    if out: pathlib.Path(out).write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 폴더=[pathlib.Path(a).name for a in A], 방법=__doc__, 결과=R), ensure_ascii=False, indent=1), encoding='utf8')
if __name__ == '__main__': main()
