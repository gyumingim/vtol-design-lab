"""12-25 부품마다 G-code 에 실제로 놓인 꽉 찬 껍질 두께 (0.5 mm 칸, 겉면에서 안쪽으로 꽉 참이 이어지는 거리) 를 재서 해석 입력과 견줌.
python tools/shell_tw.py <3mf> <STL 폴더> [무늬] -> json 한 줄씩. 옆면 = 층과 나란하지 않은 면, 위아래 = 층과 나란한 면. 두께는 겉면 넓이 기준 10/50/90 % 값, 6 = 6 mm 넘게 참."""
import sys, zipfile, json, pathlib, re, numpy as np, trimesh, xml.etree.ElementTree as ET
from scipy.ndimage import uniform_filter as uf, map_coordinates as mc, binary_dilation
import gcode_fill as G
def shell(P, N, S, s, lo, d=.5):      # 점마다 꽉 찬 두께. S = 벽·껍질·꽉 채움, s = 성긴 채움 선 (100 % 채움이면 꽉 참으로 침)
    S = np.minimum(S+np.where(binary_dilation(uf(S+s, 5) > .85, iterations=2), s, 0), 1); z = np.arange(.25, 6.01, .125); t = np.full(len(P), 6.); live = np.ones(len(P), bool)
    for a in z: v = mc(S, ((P-N*a-lo)/d-.5).T, order=1, mode='constant'); k = live & (v < .5); t[k] = max(a-.0625, 0.); live &= ~k
    return t
def wq(t, q=(.1, .5, .9)): return [round(float(x), 2) for x in np.quantile(t, q)] if len(t) else None
if __name__ == '__main__':
    f, src = sys.argv[1], pathlib.Path(sys.argv[2]); pat = sys.argv[3] if len(sys.argv) > 3 else '.'; z = zipfile.ZipFile(f); r = ET.fromstring(z.read('Metadata/model_settings.config')); nm = {o.get('id'): next(q.get('value') for q in o.findall('metadata') if q.get('key') == 'name') for o in r.findall('object')}; done = set()
    for p in r.findall('plate'):
        pl = p.find('metadata').get('value'); I = {}
        for i in p.findall('model_instance'): q = {a.get('key'): a.get('value') for a in i.findall('metadata')}; I[int(q['identify_id'])] = nm[q['object_id']]
        if not any(re.search(pat, n) and n not in done for n in I.values()): continue
        M = G.moves(f, int(pl))
        for ob, v in M.items():
            n = I.get(ob) or (list(I.values())[0] if len(I) == 1 else None)
            if n is None or n in done or not re.search(pat, n): continue
            c = list(src.rglob(n+'.stl')) or list(src.rglob(n+'*.stl'))
            if not c: print(json.dumps(dict(부품=n, 문제='STL 없음'), ensure_ascii=False)); continue
            done.add(n); m = trimesh.load(c[0])
            try:
                w_ = v; v, sc = G.place(w_, m)
                for a_ in (1, -1):      # 뽑는 방향이 STL 과 다른 부품 (뒤 뚜껑: 옆으로 세움)
                    if sc[0] > 2: m.apply_transform(trimesh.transformations.rotation_matrix(a_*np.pi/2*(1 if a_ > 0 else 2), [1, 0, 0])); v, sc = G.place(w_, m)
            except Exception as e: print(json.dumps(dict(부품=n, 문제=str(e)[:80]), ensure_ascii=False)); continue
            lo = np.floor(m.bounds[0])-1.; D = np.ceil((m.bounds[1]+1-lo)/.5).astype(int); so = v[:, 6] == 0; A = [G.voxel(v[k], lambda x: x, lo, D)[0] if k.any() else np.zeros(D, np.float32) for k in (so, ~so)]
            P, fi = trimesh.sample.sample_surface(m, 40000, seed=1); N = m.face_normals[fi]; t = shell(P, N, *A, lo); a = np.abs(N[:, 2]) > .9; b = np.abs(N[:, 2]) < .5
            print(json.dumps(dict(파일=pathlib.Path(f).name, 부품=n, 맞춤=round(float(sc[0]), 2), 옆면=wq(t[b]), 위아래=wq(t[a]), 위아래넓이몫=round(float(a.mean()), 2), 옆면분포={k: round(float(((t[b] >= x) & (t[b] < y)).mean()), 2) for k, x, y in (('<0.3', 0, .3), ('0.3~0.75', .3, .75), ('0.75~1.25', .75, 1.25), ('1.25~2', 1.25, 2), ('2~3', 2, 3), ('>3', 3, 9))} if b.any() else None), ensure_ascii=False), flush=True)
