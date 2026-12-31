"""3mf 속 G-code 에서 진짜 나온 플라스틱을 정육면체 칸의 채움 비율로 바꿈 (0 = 빈 곳, 1 = 꽉 참). 입체 풀이가 속이 빈 부품을 꽉 찬 것으로 보지 않게 하려고 씀.
vox(판 이름, 부품 이름, 칸) -> (비율 배열, 낮은 구석, 칸). 자리는 인쇄 자세 (slice_all.posed) 의 좌표"""
from body_lib import *; import zipfile, re, sys
sys.path.insert(0, str(HERE.parents[2]/'tools')); from gcode_read import lines      # 공용: 둥근 줄 (G2/G3) 을 원호 그대로 (2026-12-31 까지는 여기서 곧게 이어 틀렸음)
def place(f, n):      # 판 위의 자리: 돌림과 옮김 (3mf 의 build item)
    z = zipfile.ZipFile(f); c = z.read('Metadata/model_settings.config').decode('utf8'); ids = re.findall(r'<object id="(\d+)">\s*<metadata key="name" value="([^"]+)"', c); i = next(a for a, b in ids if b == n); t = z.read('3D/3dmodel.model').decode('utf8'); m = next(q for q in re.findall(r'<item [^>]*>', t) if f'objectid="{i}"' in q); v = np.array(re.search(r'transform="([^"]+)"', m)[1].split(), float).reshape(4, 3); e = json.loads(z.read('Metadata/project_settings.config')).get('extruder_offset') or ['0x0']; ex, ey = map(float, (e[0] if isinstance(e, list) else e).split('x')); return v[:3].T, np.array([v[3][0]-ex, v[3][1]-ey, 0.])      # G-code 는 노즐 어긋남 (P1S 0x2) 만큼 옮겨져 있음
def seat(f, n, R, t, off):      # 자리 점검: 바깥 벽 줄과 부품 단면 사이 거리의 가운데 값 (층 몇 개). 줄 반폭 0.25 쯤. 구멍 벽은 0.35 (슬라이서가 구멍을 0.1 넓힘: xy_hole_compensation)
    import slice_all as SA; from scipy.spatial import cKDTree; m = SA.posed(n); b = np.array(m.bounding_box()); L = lines(f, lambda q: q == 'Outer wall', frame='gcode'); q = (np.c_[(L[:, 0]+L[:, 2])/2, (L[:, 1]+L[:, 3])/2, L[:, 4]-.1]-t)@R+off; q = q[((q > b[:3]-.6) & (q < b[3:]+.6)).all(1)]; Z = np.unique(q[:, 2].round(2)); o = []
    for z in Z[(np.array([.2, .4, .6, .8])*len(Z)).astype(int)]:
        P = [np.array(p) for p in m.slice(float(z)).to_polygons()]; e = np.vstack([a+(c-a)*np.linspace(0, 1, max(2, int(np.linalg.norm(c-a)/.05)+1))[:, None] for p in P for a, c in zip(p, np.roll(p, -1, 0))]); o.append(cKDTree(e).query(q[np.abs(q[:, 2]-z) < .02, :2])[0])
    d = float(np.median(np.concatenate(o))); print('자리 점검', n, '바깥 벽 줄에서 단면까지 가운데 값', round(d, 3), 'mm', flush=True); assert .12 < d < .37, d; return d
def vox(plate, n, h, only=None):
    import slice_all as SA; f = next(p for p in (HERE/f'3mf/{plate}.3mf', HERE/f'test/{plate}.3mf') if p.exists()); R, t = place(f, n); b = np.array(SA.posed(n).bounding_box()); off = np.array([(b[0]+b[3])/2, (b[1]+b[4])/2, b[2]]); seat(f, n, R, t, off); L = lines(f, only, frame='gcode'); P = lambda q: (q-t)@R+off      # 판 -> 인쇄 자세
    m = np.c_[(L[:, 0]+L[:, 2])/2, (L[:, 1]+L[:, 3])/2, L[:, 4]]; q = P(m); L = L[((q > b[:3]-.6) & (q < b[3:]+.6)).all(1)]; lo = b[:3]-h; N = np.ceil((b[3:]+h-lo)/h).astype(int); D = np.zeros(N); a, c = L[:, :2], L[:, 2:4]; ln = np.linalg.norm(c-a, axis=1); w = L[:, 5]/np.maximum(ln, 1e-6)/.2; w = np.clip(w, .2, 1.); d = (c-a)/ln[:, None]; nr = np.c_[-d[:, 1], d[:, 0]]; k = np.maximum(1, np.ceil(ln/(h/3))).astype(int)
    r = np.repeat(np.arange(len(L)), k); s = (np.arange(len(r))-np.repeat(np.cumsum(k)-k, k)+.5)/k[r]
    for o in (-.375, -.125, .125, .375):
        p = a[r]+(c-a)[r]*s[:, None]+nr[r]*(o*w[r])[:, None]; j = np.floor((P(np.c_[p, L[r, 4]-.1])-lo)/h).astype(int); ok = ((j >= 0) & (j < N)).all(1); np.add.at(D, tuple(j[ok].T), (L[r, 5]/k[r]/4)[ok])
    return D/h**3, lo, h
if __name__ == '__main__':
    for p, n in (('8_안장', 'B7F'), ('8_안장', 'B7R'), ('9_꺾쇠', 'B9F')):
        D, lo, h = vox(p, n, .6); print(n, 'g', round(D.sum()*h**3*RHO, 1), '꽉 찬 칸 비율', round((D > .8).sum()/(D > .02).sum(), 2), '가장 큰 값', round(D.max(), 2), flush=True)
