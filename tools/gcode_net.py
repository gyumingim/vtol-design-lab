"""3mf 안 G-code 에서 부품별 순무게 (서포트·브림·와이프 뺌). 쓰는 법: python tools/gcode_net.py <3mf> [...]
판 무게 (slice_info 의 weight) 를 판의 전체 E 길이로 나눈 g/mm 로 환산. 압출 중심 (출력 좌표) 도 냄."""
import sys, re, zipfile, json
import numpy as np
SKIP = ('Support', 'Brim', 'Skirt', 'Prime tower', 'Wipe', 'Custom')
def plate(z, i, w, only=None):      # only = 판에 부품이 하나뿐이면 그 번호 (그때는 G-code 에 부품 표시가 없음)
    g = z.read(f'Metadata/plate_{i}.gcode').decode('utf8', 'replace').splitlines()
    obj, feat, x, y, zz = only, '', 0., 0., 0.; E = {}; tot = 0.; M = {}
    for L in g:
        if L.startswith('; start printing object'): obj = int(L.rsplit(':', 1)[1]); continue
        if L.startswith('; stop printing object'): obj = only; continue
        if L.startswith('; FEATURE:'): feat = L[10:].strip(); continue
        if L.startswith('G1') or L.startswith('G0') or L.startswith('G2') or L.startswith('G3'):
            e = 0.
            for t in L.split(';')[0].split()[1:]:
                k, v = t[0], t[1:]
                try: v = float(v)
                except ValueError: continue
                if k == 'X': x = v
                elif k == 'Y': y = v
                elif k == 'Z': zz = v
                elif k == 'E': e = v
            if e > 0:
                tot += e
                if obj is not None and not any(s in feat for s in SKIP):
                    a = E.setdefault(obj, np.zeros(4)); a += [e, e*x, e*y, e*zz]
    k = w/tot
    return {o: dict(g=round(a[0]*k, 2), c=[round(a[1]/a[0], 1), round(a[2]/a[0], 1), round(a[3]/a[0], 1)]) for o, a in E.items()}, round(tot*k, 2)
def run(f):
    z = zipfile.ZipFile(f); s = z.read('Metadata/slice_info.config').decode()
    out = []
    for m in re.finditer(r'<plate>(.*?)</plate>', s, re.S):
        b = m.group(1); i = int(re.search(r'key="index" value="(\d+)"', b).group(1)); w = float(re.search(r'key="weight" value="([\d.]+)"', b).group(1))
        names = dict((int(a), n) for a, n in re.findall(r'<object identify_id="(\d+)" name="([^"]*)"', b))
        per, tw = plate(z, i, w, next(iter(names)) if len(names) == 1 else None)
        out.append(dict(plate=i, weight=w, net=round(sum(v['g'] for v in per.values()), 2), parts={names.get(o, str(o)): v for o, v in per.items()}))
    return out
if __name__ == '__main__':
    for f in sys.argv[1:]:
        r = run(f); print(f)
        for p in r: print(' 판', p['plate'], '판무게', p['weight'], '순무게', p['net'], {k: v['g'] for k, v in p['parts'].items()})
