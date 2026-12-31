"""3mf 속 G-code 를 줄로 읽는 공용 코드. 굽은 줄 (G2/G3) 을 원호 그대로 짧은 토막으로 나눔 (양 끝을 곧은 줄로 이으면 플라스틱 자리가 틀림).
segs(f) -> 배열, 한 줄 = x0 y0 x1 y1 z 부피(mm3) 부품번호 종류번호 줄너비, 그리고 {종류번호: 이름}, {부품번호: 이름}
z = 그 층의 윗면. 부품번호 = 3mf 의 identify_id (판에 부품이 하나면 그 번호, 부품 밖이면 -1). 자리는 G-code 좌표 (P1S 는 판 자리와 2 mm 어긋남)
점검: python tools/gcode_read.py 판.3mf ...   (1) 아는 원 (2) 나온 필라멘트 길이 = 슬라이서가 적은 길이 (3) 원호를 곧게 읽으면 틀리는 몫"""
import sys, re, io, zipfile, numpy as np
A = np.pi*1.75**2/4; TOK = re.compile(r'([XYIJE])(-?\d*\.?\d+)'); SKIP = ('Brim', 'Skirt', 'Custom', 'Prime tower')
def arc(x, y, a, b, i, j, cw, tol=.01, step=.5):      # 시작 (x, y), 끝 (a, b), 중심 = 시작 + (i, j). 끝 = 시작이면 한 바퀴. 토막은 원에서 tol 안, 길이 step 아래
    cx, cy = x+i, y+j; r = np.hypot(i, j); t0, t1 = np.arctan2(y-cy, x-cx), np.arctan2(b-cy, a-cx); d = (t0-t1 if cw else t1-t0) % (2*np.pi)
    if d < 1e-9 or (a, b) == (x, y): d = 2*np.pi
    m = max(1, int(np.ceil(d/min(2*np.arccos(max(1-tol/max(r, 1e-9), -1)), step/max(r, 1e-9))))); t = t0+(-d if cw else d)*np.arange(m+1)/m; q = np.c_[cx+r*np.cos(t), cy+r*np.sin(t)]; q[0], q[-1] = (x, y), (a, b); return q
def segs(f, plate=1, skip=SKIP, straight=False, text=None, stat=None):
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
    return np.array(O, float).reshape(-1, 9), {v: k for k, v in K.items()}, ids
def lines(f, only=None):      # 나온 줄 [x0, y0, x1, y1, z, 부피 mm3], 브림 뺌. only = 종류 이름을 받아 참인 것만
    s, k, _ = segs(f, skip=SKIP[:1]); return s[:, :6] if only is None else s[np.isin(s[:, 7], [a for a, n in k.items() if only(n)]), :6]
def circle():      # 반지름 10 원 둘 (한 바퀴 하나, 반 바퀴 둘) + 1/4 바퀴 넷이 만든 원. 가운데 (50, 40)
    g = '; FEATURE: Outer wall\n; Z_HEIGHT: 0.2\nG1 X60 Y40\nG3 X60 Y40 I-10 J0 E1\nG2 X40 Y40 I-10 J0 E.5\nG2 X60 Y40 I10 J0 E.5\nG3 X50 Y50 I-10 E.25\nG3 X40 Y40 J-10 E.25\nG3 X50 Y30 I10 E.25\nG3 X60 Y40 J10 E.25\n'
    s = segs(None, text=g)[0]; L = np.hypot(s[:, 2]-s[:, 0], s[:, 3]-s[:, 1]).sum(); r = np.hypot((s[:, 0]+s[:, 2])/2-50, (s[:, 1]+s[:, 3])/2-40); hs = segs(None, text='\n'.join(g.split('\n')[:3]+['G2 X40 Y40 I-10 J0 E1']))[0]
    ok = abs(L/(60*np.pi)-1) < 1e-3 and r.min() > 9.985 and r.max() < 10.001 and abs(s[:, 5].sum()-3*A) < 1e-9 and hs[:, 3].min() < 30.01 and hs[:, 3].max() < 40.01      # G2 = 시계 방향: (60, 40) 에서 아래로 돎
    print('아는 원: 길이', round(L, 3), '/', round(60*np.pi, 3), '토막 가운데의 반지름', r.min().round(4), '~', r.max().round(4), 'G2 가 아래로', hs[:, 3].min().round(2), '맞음' if ok else '틀림'); return ok
if __name__ == '__main__':
    ok = circle()
    for f in sys.argv[1:]:
        z = zipfile.ZipFile(f); si = z.read('Metadata/slice_info.config').decode()
        for i, p in enumerate(re.findall(r'<plate>.*?</plate>', si, re.S), 1):
            st = {}; s = segs(f, i, stat=st)[0]; um = sum(float(q) for q in re.findall(r'<filament [^>]*used_m="([\d.]+)"', p)); h = re.search(r'total filament length \[mm\]\s*:\s*([\d.]+)', z.read(f'Metadata/plate_{i}.gcode')[:20000].decode('utf8', 'replace')); um2 = float(h[1])/1e3 if h else um; q = segs(f, i, straight=True)[0]
            L = lambda a: np.hypot(a[:, 2]-a[:, 0], a[:, 3]-a[:, 1]).sum()/1e3; good = abs(st['E']/1e3/um2-1) < .005 and abs(s[:, 5].sum()/q[:, 5].sum()-1) < 1e-9; ok &= good
            print(f.replace('\\', '/').split('/')[-1], '필라멘트 m', round(st['E']/1e3, 3), '/ 슬라이서', um, um2, '차 %', round(100*(st['E']/1e3/um2-1), 2), '원호 줄', st['arc'], '한 바퀴', st['circle'], '줄 길이 m', round(L(s), 1), '(곧게 읽으면', round(L(q), 1), ')', '맞음' if good else '틀림', flush=True)
    sys.exit(0 if ok else 1)
