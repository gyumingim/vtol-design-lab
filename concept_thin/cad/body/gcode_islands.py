"""3mf 속 G-code 에서 허공에 뜬 채 시작하는 줄 찾기: 층마다 나온 줄을 0.25 칸에 그리고, 아래 층 줄에서 0.5 넘게 떨어진 덩어리를 찾음. python gcode_islands.py [판 이름 일부] -> out/gcode_islands.json"""
import zipfile, re, json, pathlib, sys, numpy as np; from scipy.ndimage import label, binary_dilation, find_objects
H = pathlib.Path(__file__).resolve().parent; q = .25; N = 1056; f = H/'out/gcode_islands.json'; J = json.load(open(f, encoding='utf8')) if f.exists() else {}
D = np.hypot(*np.mgrid[-3:4, -3:4])*q <= .75      # 줄 반폭 0.25 + 떨어진 거리 0.5
for p in sorted((H/'3mf').glob('*.3mf'))+sorted((H/'test').glob('*.3mf')):
    if not any(s in p.name for s in (sys.argv[1] if len(sys.argv) > 1 else '').split('|')): continue
    z = zipfile.ZipFile(p); g = z.read(next(n for n in z.namelist() if n.endswith('.gcode'))).decode('utf8', 'ignore'); prev = None; cur = np.zeros((N, N), bool); X = Y = Z = 0.; o = []; feat = ''
    def close():
        global prev, cur
        if prev is not None and Z > .3 and cur.any():
            L, n = label(cur, np.ones((3, 3))); hit = np.unique(L[prev & cur]); S = find_objects(L)
            for i in range(1, n+1):
                if i not in hit: s = S[i-1]; o.append(dict(z=round(Z, 2), x=round((s[0].start+s[0].stop)/2*q, 1), y=round((s[1].start+s[1].stop)/2*q, 1), size=[round((s[0].stop-s[0].start)*q, 1), round((s[1].stop-s[1].start)*q, 1)]))
        if cur.any(): prev = binary_dilation(cur, D)
        cur = np.zeros((N, N), bool)
    for l in g.splitlines():
        if l.startswith('; Z_HEIGHT:'): close(); Z = float(l.split(':')[1])
        elif l[:3] in ('G0 ', 'G1 ', 'G2 ', 'G3 '):
            m = dict(re.findall(r'([XYE])(-?[\d.]+)', l)); x, y = float(m.get('X', X)), float(m.get('Y', Y))
            if float(m.get('E', 0)) > 0 and (x != X or y != Y): k = int(max(abs(x-X), abs(y-Y))/.2)+2; i, j = (np.linspace(X, x, k)/q).astype(int), (np.linspace(Y, y, k)/q).astype(int); w = (i >= 0) & (i < N) & (j >= 0) & (j < N); cur[i[w], j[w]] = True
            X, Y = x, y
    close(); J[p.stem] = o; print(p.stem, len(o), o[:12], flush=True); f.write_text(json.dumps(J, ensure_ascii=False, indent=0), encoding='utf8')
