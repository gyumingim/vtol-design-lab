"""슬라이스한 3mf 의 G-code 가 수정 상자 안을 정말 채웠나. python tools/gcode_fill.py <STL 폴더> <3mf 폴더> [작업 이름 일부] -> results_2m/gcode_fill.json
상자마다: 뿌린 부피 / 상자 안 재료 부피, 그리고 2 mm 칸으로 나눠 '재료가 90 % 넘게 있는데 60 % 도 안 뿌린' 칸의 부피. 꽉 채움 (100 %) 상자에 빈 칸이 1 % 넘거나 0.90 보다 덜 차면 실패 (창·구멍 가장자리 칸 때문에 다 차도 0.92~1.01 로 나옴)."""
import sys, os, re, json, pathlib, zipfile, datetime, math, numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
def raster(m, x, lo, hi, h):      # x 로 세워 돌린 (z' = x) 덩어리의 단면 (y, z) 에서 칸 가운데가 속에 있나 (줄마다 변을 건널 때 뒤집음)
    ny, nz = int((hi[1]-lo[1])/h), int((hi[2]-lo[2])/h); T = np.zeros((nz, ny+1), np.int32)
    for q in m.slice(float(x)).to_polygons():
        q = np.asarray(q, float); z, y = -q[:, 0], q[:, 1]; z2, y2 = np.roll(z, -1), np.roll(y, -1); u = (np.stack([z, z2])-lo[2])/h-.5+1e-7; r0 = np.ceil(u.min(0)).astype(int); r1 = np.ceil(u.max(0)).astype(int); n = r1-r0; e = np.repeat(np.arange(len(z)), n); r = r0[e]+np.arange(n.sum())-np.repeat(np.cumsum(n)-n, n)
        t = (r-u[0][e])/(u[1][e]-u[0][e]); yc = y[e]+t*(y2[e]-y[e]); np.add.at(T, (r, np.clip(np.ceil((yc-lo[1])/h-.5).astype(int), 0, ny)), 1)
    return np.cumsum(T, 1)[:, :ny] % 2 == 1

SKIP = ('Support', 'Brim', 'Skirt', 'Prime tower', 'Wipe', 'Custom'); FA = math.pi*1.75**2/4
def paths(z, i, ident, n):      # 부품 ident 의 압출을 0.3 mm 토막으로: (x, y, z 가운데, mm3)
    obj, feat, x, y, zz, lh = ident if n == 1 else None, '', 0., 0., 0., .2; O = []
    for L in z.read(f'Metadata/plate_{i}.gcode').decode('utf8', 'replace').splitlines():
        if L.startswith('; start printing object'): obj = int(L.rsplit(':', 1)[1]); continue
        if L.startswith('; stop printing object'): obj = ident if n == 1 else None; continue
        if L.startswith('; FEATURE:'): feat = L[10:].strip(); continue
        if L.startswith('; LAYER_HEIGHT:'): lh = float(L[15:]); continue
        if L[:3] not in ('G0 ', 'G1 ', 'G2 ', 'G3 '): continue
        d = {}
        for t in L.split(';')[0].split()[1:]:
            try: d[t[0]] = float(t[1:])
            except ValueError: pass
        x0, y0 = x, y; x, y, zz = d.get('X', x), d.get('Y', y), d.get('Z', zz); e = d.get('E', 0.)
        if e <= 0 or obj != ident or any(s in feat for s in SKIP) or (x == x0 and y == y0): continue
        if L[1] in '23':
            cx, cy = x0+d.get('I', 0.), y0+d.get('J', 0.); r = math.hypot(x0-cx, y0-cy); a0 = math.atan2(y0-cy, x0-cx); a1 = math.atan2(y-cy, x-cx); da = (a1-a0) % (2*math.pi); da = da-2*math.pi if L[1] == '2' else da; k = max(1, int(abs(da)*r/.3)); a = a0+da*(np.arange(k)+.5)/k; X, Y = cx+r*np.cos(a), cy+r*np.sin(a)
        else: k = max(1, int(math.hypot(x-x0, y-y0)/.3)); t = (np.arange(k)+.5)/k; X, Y = x0+(x-x0)*t, y0+(y-y0)*t
        O.append(np.stack([X, Y, np.full(k, zz-lh/2), np.full(k, e*FA/k)], 1))
    return np.concatenate(O)
def material(t, h=.5):      # 부품 (바닥 z = 0) 의 재료 칸
    import make_v3 as M; lo = t.bounds[0]-1; hi = t.bounds[1]+1; m = M.man(t).rotate([0, -90, 0])      # x -> z', (y, z) 단면
    return lo, np.stack([raster(m, x, lo, hi, h) for x in np.arange(lo[0]+h/2, hi[0], h)]).transpose(0, 2, 1)      # [x, y, z]
def main():
    import make_3mf as K; src, d = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]); pat = sys.argv[3] if len(sys.argv) > 3 else '몸통'; R = {}; bad = 0; h = .5; sys.stdout.reconfigure(encoding='utf-8')
    for name, (_, plates) in K.JOBS.items():
        if pat not in name or not (d/f'{name}.3mf').exists(): continue
        z = zipfile.ZipFile(d/f'{name}.3mf'); info = z.read('Metadata/slice_info.config').decode(); PL = re.findall(r'<plate>(.*?)</plate>', info, re.S)
        for j, (pn, parts) in enumerate(plates):
            if not any(p['mods'] or p['rng'] for p in parts): continue
            S = [(*K.solid(src, p), p) for p in parts]; pos = K.layout(S); ids = dict((n, int(a)) for a, n in re.findall(r'<object identify_id="(\d+)" name="([^"]*)"', PL[j]))
            for i, (nm, t, p) in enumerate(S):
                ML = K.modmesh(src, p, t); RG = [(f'높이 {a}~{b}', None, c, (a, b)) for a, b, c in p['rng']]
                if not ML and not RG: continue
                Q = paths(z, j+1, ids[nm], len(ids)); cx, cy, r = pos[i]; q = Q[:, :3]-[cx, cy, 0]; q = np.stack([q[:, 1], -q[:, 0], q[:, 2]], 1) if r else q
                q[:, :2] += t.bounds.mean(0)[:2]-(q[:, :2].min(0)+q[:, :2].max(0))/2      # 슬라이서가 판에서 1~2 mm 옮겨 놓음 -> 범위 가운데를 맞춤
                lo, V = material(t, h); g = 4; sh = [s//g for s in V.shape]; V = V[:sh[0]*g, :sh[1]*g, :sh[2]*g]; mv = V.reshape(sh[0], g, sh[1], g, sh[2], g).sum((1, 3, 5))*h**3; k = np.floor((q-lo)/(g*h)).astype(int); ok = np.all((k >= 0) & (k < sh), 1); dv = np.zeros(sh); np.add.at(dv, tuple(k[ok].T), Q[ok, 3])
                print(nm, '뿌린 부피 / STL 부피', round(Q[:, 3].sum()), round(t.volume), '범위', q.min(0).round(1), q.max(0).round(1), 'STL', t.bounds.round(1).tolist()); C = lo+(np.stack(np.meshgrid(*[np.arange(s) for s in sh], indexing='ij'), -1)+.5)*g*h; o = {}
                for n, m, c, zr in [(n, m, c, None) for n, m, c, _ in ML]+RG:
                    if m is not None and len(m.vertices) != 8: continue
                    b = m.bounds if m is not None else np.array([[-999, -999, zr[0]], [999, 999, zr[1]]]); s = np.all((C > b[0]+1) & (C < b[1]-1), -1)
                    if mv[s].sum() < 20: continue
                    lowk = s & (mv > .9*(g*h)**3) & (dv < .6*mv); f = float(dv[s].sum()/mv[s].sum()); full = c.get('sparse_infill_density') == '100%'; o[n] = dict(설정=f"벽 {c.get('wall_loops', '-')} 채움 {c.get('sparse_infill_density', '-')}", 재료mm3=round(float(mv[s].sum())), 찬비율=round(f, 3), 빈칸mm3=round(float(mv[lowk].sum()))); fail = full and (f < .9 or mv[lowk].sum() > .01*mv[s].sum()); bad += fail; print('  ', 'X' if fail else ' ', n, o[n])
                R[nm] = o
    json.dump(dict(만든시각=datetime.datetime.now().isoformat(timespec='minutes'), 입력=[str(src.name), str(d.name)], 결과=R), open('results_2m/gcode_fill.json', 'w', encoding='utf-8'), ensure_ascii=False, indent=1); sys.exit(bool(bad))
if __name__ == '__main__': main()
