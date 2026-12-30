"""3mf 속 G-code 에서 진짜 나온 플라스틱을 정육면체 칸의 채움 비율로 바꿈 (0 = 빈 곳, 1 = 꽉 참). 입체 풀이가 속이 빈 부품을 꽉 찬 것으로 보지 않게 하려고 씀.
vox(판 이름, 부품 이름, 칸) -> (비율 배열, 낮은 구석, 칸). 자리는 인쇄 자세 (slice_all.posed) 의 좌표"""
from body_lib import *; import zipfile, re
A = np.pi*1.75**2/4
def lines(f, only=None):      # 나온 줄 [x0, y0, x1, y1, z, 부피 mm3]
    z = zipfile.ZipFile(f); g = z.read(next(n for n in z.namelist() if n.endswith('.gcode'))).decode('utf8', 'ignore'); X = Y = Z = 0.; o = []; ft = ''
    for l in g.splitlines():
        if l.startswith('; Z_HEIGHT:'): Z = float(l.split(':')[1])
        elif l.startswith('; FEATURE:'): ft = l[10:].strip()
        elif l[:3] in ('G0 ', 'G1 ', 'G2 ', 'G3 '):
            m = dict(re.findall(r'([XYE])(-?[\d.]+)', l)); x, y, e = float(m.get('X', X)), float(m.get('Y', Y)), float(m.get('E', 0))
            if e > 0 and (x != X or y != Y) and ft != 'Brim' and (only is None or only(ft)): o.append((X, Y, x, y, Z, e*A))
            X, Y = x, y
    return np.array(o)
def place(f, n):      # 판 위의 자리: 돌림과 옮김 (3mf 의 build item)
    z = zipfile.ZipFile(f); c = z.read('Metadata/model_settings.config').decode('utf8'); ids = re.findall(r'<object id="(\d+)">\s*<metadata key="name" value="([^"]+)"', c); i = next(a for a, b in ids if b == n); t = z.read('3D/3dmodel.model').decode('utf8'); m = next(q for q in re.findall(r'<item [^>]*>', t) if f'objectid="{i}"' in q); v = np.array(re.search(r'transform="([^"]+)"', m)[1].split(), float).reshape(4, 3); e = json.loads(z.read('Metadata/project_settings.config')).get('extruder_offset') or ['0x0']; ex, ey = map(float, (e[0] if isinstance(e, list) else e).split('x')); return v[:3].T, np.array([v[3][0]-ex, v[3][1]-ey, 0.])      # G-code 는 노즐 어긋남 (P1S 0x2) 만큼 옮겨져 있음
def vox(plate, n, h, only=None):
    import slice_all as SA; f = next(p for p in (HERE/f'3mf/{plate}.3mf', HERE/f'test/{plate}.3mf') if p.exists()); R, t = place(f, n); b = np.array(SA.posed(n).bounding_box()); off = np.array([(b[0]+b[3])/2, (b[1]+b[4])/2, b[2]]); L = lines(f, only); P = lambda q: (q-t)@R+off      # 판 -> 인쇄 자세
    m = np.c_[(L[:, 0]+L[:, 2])/2, (L[:, 1]+L[:, 3])/2, L[:, 4]]; q = P(m); L = L[((q > b[:3]-.6) & (q < b[3:]+.6)).all(1)]; lo = b[:3]-h; N = np.ceil((b[3:]+h-lo)/h).astype(int); D = np.zeros(N); a, c = L[:, :2], L[:, 2:4]; ln = np.linalg.norm(c-a, axis=1); w = L[:, 5]/np.maximum(ln, 1e-6)/.2; w = np.clip(w, .2, 1.); d = (c-a)/ln[:, None]; nr = np.c_[-d[:, 1], d[:, 0]]; k = np.maximum(1, np.ceil(ln/(h/3))).astype(int)
    r = np.repeat(np.arange(len(L)), k); s = (np.arange(len(r))-np.repeat(np.cumsum(k)-k, k)+.5)/k[r]
    for o in (-.375, -.125, .125, .375):
        p = a[r]+(c-a)[r]*s[:, None]+nr[r]*(o*w[r])[:, None]; j = np.floor((P(np.c_[p, L[r, 4]-.1])-lo)/h).astype(int); ok = ((j >= 0) & (j < N)).all(1); np.add.at(D, tuple(j[ok].T), (L[r, 5]/k[r]/4)[ok])
    return D/h**3, lo, h
if __name__ == '__main__':
    for p, n in (('8_안장', 'B7F'), ('8_안장', 'B7R'), ('9_꺾쇠', 'B9F')):
        D, lo, h = vox(p, n, .6); print(n, 'g', round(D.sum()*h**3*RHO, 1), '꽉 찬 칸 비율', round((D > .8).sum()/(D > .02).sum(), 2), '가장 큰 값', round(D.max(), 2), flush=True)
