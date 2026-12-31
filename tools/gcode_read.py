"""3mf 속 G-code 를 줄로 읽는 공용 코드. 굽은 줄 (G2/G3) 을 원호 그대로 짧은 토막으로 나눔 (양 끝을 곧은 줄로 이으면 플라스틱 자리가 틀림).
segs(f) -> 배열, 한 줄 = x0 y0 x1 y1 z 부피(mm3) 부품번호 종류번호 줄너비, 그리고 {종류번호: 이름}, {부품번호: 이름}
z = 그 층의 윗면. 부품번호 = 3mf 의 identify_id (판에 부품이 하나면 그 번호, 부품 밖이면 -1)
frame 은 꼭 적음 (기본값 없음). G-code 는 판 자리에서 노즐 어긋남 (P1S 0x2 = y 2 mm) 만큼 옮겨져 있음:
  frame='plate' : 어긋남을 여기서 더함 = 3mf 의 부품 자리 그대로. 쓰는 쪽에서 또 더하지 말 것
  frame='gcode' : 날것. 쓰는 쪽이 스스로 어긋남을 다룰 때만 (cad/body/gcode_vox.py 의 place 가 그렇게 함)
edge(f) = 겉벽 줄과 CAD 단면의 거리 (부품마다 가운데값, 줄 너비 절반인 0.25 쯤이 맞음). 0.4 넘거나 단면이 0.4 넘게 밀려 있으면 멈춤. segs(..., frame='plate', check=True) 가 이것을 부름
점검: python tools/gcode_read.py 판.3mf ...   (1) 아는 원 (2) 나온 필라멘트 길이 = 슬라이서가 적은 길이 (3) 원호를 곧게 읽으면 틀리는 몫 (4) 겉벽과 CAD"""
import sys, re, io, json, zipfile, numpy as np
A = np.pi*1.75**2/4; TOK = re.compile(r'([XYIJE])(-?\d*\.?\d+)'); SKIP = ('Brim', 'Skirt', 'Custom', 'Prime tower')
def arc(x, y, a, b, i, j, cw, tol=.01, step=.5):      # 시작 (x, y), 끝 (a, b), 중심 = 시작 + (i, j). 끝 = 시작이면 한 바퀴. 토막은 원에서 tol 안, 길이 step 아래
    cx, cy = x+i, y+j; r = np.hypot(i, j); t0, t1 = np.arctan2(y-cy, x-cx), np.arctan2(b-cy, a-cx); d = (t0-t1 if cw else t1-t0) % (2*np.pi)
    if d < 1e-9 or (a, b) == (x, y): d = 2*np.pi
    m = max(1, int(np.ceil(d/min(2*np.arccos(max(1-tol/max(r, 1e-9), -1)), step/max(r, 1e-9))))); t = t0+(-d if cw else d)*np.arange(m+1)/m; q = np.c_[cx+r*np.cos(t), cy+r*np.sin(t)]; q[0], q[-1] = (x, y), (a, b); return q
def offset(f):      # 노즐 어긋남 (x, y): 판 자리 = G-code 자리 + 이것
    e = json.loads(zipfile.ZipFile(f).read('Metadata/project_settings.config'))['extruder_offset']; e = e if isinstance(e, list) else [e]; assert len(set(e)) == 1, e; return np.array([float(q) for q in e[0].split('x')])
def segs(f, plate=1, skip=SKIP, straight=False, text=None, stat=None, *, frame, check=False):
    assert frame in ('plate', 'gcode'), frame; assert frame == 'plate' or not check, 'check 는 판 좌표에서만'
    if text is None: z = zipfile.ZipFile(f); ids = {int(p): q for p, q in re.findall(r'identify_id="(\d+)" name="([^"]*)"', re.findall(r'<plate>.*?</plate>', z.read('Metadata/slice_info.config').decode(), re.S)[plate-1])}; T = io.TextIOWrapper(z.open(f'Metadata/plate_{plate}.gcode'), 'utf8', errors='replace')
    else: ids, T = {}, text.splitlines()
    one = next(iter(ids)) if len(ids) == 1 else -1; ob = one; X = Y = Z = 0.; ft = ''; w = 0.; K = {}; O = []; st = stat if stat is not None else {}; st.update(E=0., net=0., arc=0, circle=0)
    for l in T:
        c = l[:3]
        if c in ('G0 ', 'G1 ', 'G2 ', 'G3 '):
            d = {k: float(v) for k, v in TOK.findall(l.split(';')[0])}; x, y, e = d.get('X', X), d.get('Y', Y), d.get('E', 0.); st['net'] += e; rnd = c[1] in '23' and ('I' in d or 'J' in d)
            if e > 0 and ((x, y) != (X, Y) or rnd):
                st['E'] += e
                if ft not in skip:
                    k = K.setdefault(ft, len(K))
                    if rnd: st['arc'] += 1; st['circle'] += (x, y) == (X, Y)
                    if rnd and not straight:
                        q = arc(X, Y, x, y, d.get('I', 0.), d.get('J', 0.), c[1] == '2'); n = len(q)-1; O += [(*q[s], *q[s+1], Z, e*A/n, ob, k, w) for s in range(n)]
                    else: O.append((X, Y, x, y, Z, e*A, ob, k, w))
            X, Y = x, y
        elif l[:1] == ';':
            if l.startswith('; FEATURE:'): ft = l[10:].strip()
            elif l.startswith('; Z_HEIGHT:'): Z = float(l.split(':')[1])
            elif l.startswith('; LINE_WIDTH:'): w = float(l.split(':')[1])
            elif l.startswith('; start printing object'): ob = int(l.rsplit(':', 1)[1])
            elif l.startswith('; stop printing object'): ob = one
        elif l.startswith('G92') and 'E' in l: pass      # 상대 압출 (M83) 만 씀
        elif l.startswith('M82'): raise SystemExit('절대 압출 G-code 는 못 읽음')
    O = np.array(O, float).reshape(-1, 9)
    if frame == 'plate' and text is None: O[:, :4] += np.tile(offset(f), 2)
    r = O, {v: k for k, v in K.items()}, ids
    if check: edge(f, r, plate)
    return r
def lines(f, only=None, *, frame):      # 나온 줄 [x0, y0, x1, y1, z, 부피 mm3], 브림 뺌. only = 종류 이름을 받아 참인 것만
    s, k, _ = segs(f, skip=SKIP[:1], frame=frame); return s[:, :6] if only is None else s[np.isin(s[:, 7], [a for a, n in k.items() if only(n)]), :6]
def solids(f, plate=1):      # 부품 이름 -> 판 좌표의 (점, 면): 물체의 첫 보통 조각에 제 옮김과 판 자리를 곱함 (수정자는 뺌)
    import xml.etree.ElementTree as ET; assert plate == 1, '첫 판만 됨'
    z = zipfile.ZipFile(f); tag = lambda e: e.tag.split('}')[-1]; at = lambda e, k: next((v for a, v in e.attrib.items() if a.split('}')[-1] == k), None); T = lambda t: np.array((t or '1 0 0 0 1 0 0 0 1 0 0 0').split(), float).reshape(4, 3); F = {}
    ms = ET.fromstring(z.read('Metadata/model_settings.config')); nm = {}; body = {}
    for o in ms.findall('object'): nm[o.get('id')] = next(m.get('value') for m in o.findall('metadata') if m.get('key') == 'name'); body[o.get('id')] = [p.get('id') for p in o.findall('part') if p.get('subtype') == 'normal_part']
    here = {next(m.get('value') for m in i.findall('metadata') if m.get('key') == 'object_id') for i in ms.findall('plate')[plate-1].findall('model_instance')}
    def meshes(p):
        if p not in F: F[p] = {o.get('id'): o for o in ET.fromstring(z.read(p.lstrip('/'))).iter() if tag(o) == 'object'}
        return F[p]
    top = meshes('3D/3dmodel.model'); R = {}
    for it in ET.fromstring(z.read('3D/3dmodel.model')).iter():
        if tag(it) != 'item' or it.get('objectid') not in here: continue
        i = it.get('objectid'); c = next(c for c in top[i].iter() if tag(c) == 'component' and c.get('objectid') in body[i]); m = meshes(at(c, 'path') or '3D/3dmodel.model')[c.get('objectid')]
        v = np.array([[float(e.get(k)) for k in 'xyz'] for e in m.iter() if tag(e) == 'vertex']); t = np.array([[int(e.get(k)) for k in ('v1', 'v2', 'v3')] for e in m.iter() if tag(e) == 'triangle']); M, B = T(c.get('transform')), T(it.get('transform')); R[nm[i]] = ((v@M[:3]+M[3])@B[:3]+B[3], t)
    return R
def edge(f, r=None, plate=1, lim=.4, solid=None):      # -> {부품: [가운데 거리, 밀림 x, 밀림 y]}. solid = {이름: (점, 면)} 판 좌표 (없으면 3mf 의 것)
    import manifold3d as m3; from scipy.spatial import cKDTree; s, k, ids = r or segs(f, plate, frame='plate'); solid = solid or solids(f, plate); ow = [a for a, n in k.items() if n == 'Outer wall']; out = {}; assert set(ids.values()) <= set(solid), (ids, list(solid))
    for i, n in ids.items():
        a = s[(s[:, 6] == i) & np.isin(s[:, 7], ow)]; v, t = solid[n]; M = m3.Manifold(m3.Mesh(np.asarray(v, np.float32), np.asarray(t, np.uint32))); zs = np.unique(a[:, 4]); D, S = [], []
        for zq in zs[np.unique((len(zs)*np.linspace(.1, .9, 9)).astype(int))]:
            P = [np.asarray(p) for p in M.slice(float(zq-.1)).to_polygons()]
            if not P: continue
            c = np.vstack([u+(w-u)*np.linspace(0, 1, max(2, int(np.hypot(*(w-u))/.05)+1))[:, None] for p in P for u, w in zip(p, np.roll(p, -1, 0))]); q = a[a[:, 4] == zq]; D.append(cKDTree(c).query((q[:, :2]+q[:, 2:4])/2)[0]); e = np.vstack([q[:, :2], q[:, 2:4]]); S.append((e.min(0)+e.max(0)-c.min(0)-c.max(0))/2)
        assert D, f'{n}: 단면이 없음'; g = [round(float(np.median(np.concatenate(D))), 3), *np.median(S, 0).round(3).tolist()]; out[n] = g
        if g[0] > lim or max(abs(g[1]), abs(g[2])) > lim: raise SystemExit(f'자리 틀림: {n} 겉벽과 CAD 거리 {g[0]} mm (0.25 쯤이 맞음), 밀림 {g[1:]} mm. 노즐 어긋남을 빠뜨렸거나 두 번 더했음')
    return out
def circle():      # 반지름 10 원 둘 (한 바퀴 하나, 반 바퀴 둘) + 1/4 바퀴 넷이 만든 원. 가운데 (50, 40)
    g = '; FEATURE: Outer wall\n; Z_HEIGHT: 0.2\nG1 X60 Y40\nG3 X60 Y40 I-10 J0 E1\nG2 X40 Y40 I-10 J0 E.5\nG2 X60 Y40 I10 J0 E.5\nG3 X50 Y50 I-10 E.25\nG3 X40 Y40 J-10 E.25\nG3 X50 Y30 I10 E.25\nG3 X60 Y40 J10 E.25\n'
    s = segs(None, text=g, frame='gcode')[0]; L = np.hypot(s[:, 2]-s[:, 0], s[:, 3]-s[:, 1]).sum(); r = np.hypot((s[:, 0]+s[:, 2])/2-50, (s[:, 1]+s[:, 3])/2-40); hs = segs(None, text='\n'.join(g.split('\n')[:3]+['G2 X40 Y40 I-10 J0 E1']), frame='gcode')[0]
    ok = abs(L/(60*np.pi)-1) < 1e-3 and r.min() > 9.985 and r.max() < 10.001 and abs(s[:, 5].sum()-3*A) < 1e-9 and hs[:, 3].min() < 30.01 and hs[:, 3].max() < 40.01      # G2 = 시계 방향: (60, 40) 에서 아래로 돎
    print('아는 원: 길이', round(L, 3), '/', round(60*np.pi, 3), '토막 가운데의 반지름', r.min().round(4), '~', r.max().round(4), 'G2 가 아래로', hs[:, 3].min().round(2), '맞음' if ok else '틀림'); return ok
if __name__ == '__main__':
    ok = circle()
    for f in sys.argv[1:]:
        z = zipfile.ZipFile(f); si = z.read('Metadata/slice_info.config').decode()
        for i, p in enumerate(re.findall(r'<plate>.*?</plate>', si, re.S), 1):
            st = {}; s = segs(f, i, stat=st, frame='plate'); r, s = s, s[0]; um = sum(float(q) for q in re.findall(r'<filament [^>]*used_m="([\d.]+)"', p)); h = re.search(r'total filament length \[mm\]\s*:\s*([\d.]+)', z.read(f'Metadata/plate_{i}.gcode')[:20000].decode('utf8', 'replace')); um2 = float(h[1])/1e3 if h else um; q = segs(f, i, straight=True, frame='plate')[0]
            L = lambda a: np.hypot(a[:, 2]-a[:, 0], a[:, 3]-a[:, 1]).sum()/1e3; good = abs(st['E']/1e3/um2-1) < .005 and abs(s[:, 5].sum()/q[:, 5].sum()-1) < 1e-9; ok &= good
            print(f.replace('\\', '/').split('/')[-1], '필라멘트 m', round(st['E']/1e3, 3), '/ 슬라이서', um, um2, '차 %', round(100*(st['E']/1e3/um2-1), 2), '원호 줄', st['arc'], '한 바퀴', st['circle'], '줄 길이 m', round(L(s), 1), '(곧게 읽으면', round(L(q), 1), ')', '겉벽과 CAD', edge(f, r, i) if i == 1 else '(첫 판만 봄)', '맞음' if good else '틀림', flush=True)
    sys.exit(0 if ok else 1)
