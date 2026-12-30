"""바깥 스파 구멍의 겉벽 줄을 G-code 에서 읽음: 층마다 지름 (줄 가운데 + 줄 너비 반), 이음 자리의 방향 (기체 기준), 빠르기, 층 시간, 팬. python c3_mouth_gcode.py 판.3mf 부품(.pkl) [구멍 가운데 자리들 판 위 x,y ...]"""
import sys, re, zipfile, pickle, json, numpy as np
def loops(f):
    z = zipfile.ZipFile(f); G = z.read([n for n in z.namelist() if n.endswith('.gcode')][0]).decode('utf8', 'replace').splitlines(); X = Y = Z = 0.; F = 0.; ft = ''; w = .5; fan = 0; cur = None; O = []; T = {}
    for l in G:
        if l[0:1] == ';':
            if l.startswith('; FEATURE:'): ft = l[10:].strip(); cur = None
            elif l.startswith('; Z_HEIGHT:'): Z = float(l.split(':')[1]); cur = None
            elif l.startswith('; LINE_WIDTH:'): w = float(l.split(':')[1])
            continue
        if l.startswith('M106 S') or l.startswith('M106 P1'): m = re.search(r'S([\d.]+)', l); fan = float(m.group(1)) if m else fan
        if l[:3] in ('G0 ', 'G1 ', 'G2 ', 'G3 '):
            d = {k: float(v) for k, v in re.findall(r'([XYEFIJ])(-?[\d.]+)', l.split(';')[0])}; F = d.get('F', F); a, b = d.get('X', X), d.get('Y', Y); L = np.hypot(a-X, b-Y); arc = None
            if l[1] in '23' and 'I' in d:
                cx, cy = X+d['I'], Y+d.get('J', 0.); r = np.hypot(X-cx, Y-cy); t0, t1 = np.arctan2(Y-cy, X-cx), np.arctan2(b-cy, a-cx); s = 1 if l[1] == '3' else -1; dt = (s*(t1-t0)) % (2*np.pi) or 2*np.pi; t = t0+s*np.linspace(0, dt, max(2, int(dt*r/.2))); arc = np.c_[cx+r*np.cos(t), cy+r*np.sin(t)]; L = dt*r
            if F: T[Z] = T.get(Z, 0.)+L/(F/60)
            if d.get('E', 0) > 0 and L > 0:
                if ft in ('Outer wall', 'Overhang wall'):
                    if cur is None: cur = dict(z=Z, p=[np.array([[X, Y]])], w=w, F=F/60, fan=fan); O.append(cur)
                    cur['p'].append(arc if arc is not None else np.array([[a, b]]))
            elif L > .05: cur = None
            X, Y = a, b
    for o in O: o['p'] = np.vstack(o['p'])
    return O, T
def axis(part): pk = pickle.load(open(f'out/{part}.pkl', 'rb')); R, off = np.array(pk['R'], float), np.array(pk['off'], float); return R, off
if __name__ == '__main__':
    f, part = sys.argv[1:3]; O, T = loops(f); R, off = axis(part); s = -1 if part.endswith('_L') else 1
    ax = lambda zz, y: R@np.array([230+52*(y-301)/603, s*y, 74-1.7*(y-301)/603])+off
    cs = [tuple(map(float, a.split(','))) for a in sys.argv[3:]] or [(128., 128.)]; Zs = sorted(T); out = {}
    for cx, cy in cs:
        rows = []
        for zz in Zs:
            y = 391+zz-.1 if abs(ax(0, 391)[2]) < 1 else None; c0 = ax(0, y); c = np.array([cx-c0[1], cy+c0[0]])
            for o in O:
                if o['z'] != zz or len(o['p']) < 12: continue
                p = o['p']; c = np.linalg.lstsq(np.c_[2*p, np.ones(len(p))], (p**2).sum(1), rcond=None)[0][:2]; r = np.linalg.norm(p-c, axis=1)      # 원 맞추기
                if np.hypot(*(c-[cx-c0[1], cy+c0[0]])) > 4 or r.max() > 9.2 or r.min() < 7 or r.max()-r.min() > .8 or np.ptp(p, 0).min() < 12: continue
                D = []
                for name, v in (('위아래', (0, 0, 1)), ('앞위-뒤아래', (-.707, 0, .707)), ('뒤위-앞아래', (.707, 0, .707)), ('앞뒤', (1, 0, 0))):
                    q = R@np.array(v, float); q = np.array([-q[1], q[0]]); q /= np.linalg.norm(q); u = o['p']-c; e = [np.interp(0, *zip(*sorted(((np.arctan2(a@np.array([-g[1], g[0]]), a@g)), np.linalg.norm(a)) for a in u if abs(np.arctan2(a@np.array([-g[1], g[0]]), a@g)) < .5))) if any(abs(np.arctan2(a@np.array([-g[1], g[0]]), a@g)) < .5 for a in u) else np.nan for g in (q, -q)]; D.append(sum(e)-o['w'])
                g = o['p'][0]-c; pr = np.array([g[1], -g[0], 0.]); air = R.T@pr; rows.append(dict(z=zz, D=[round(float(v), 3) for v in D], seam_deg=round(float(np.degrees(np.arctan2(air[2], air[0])))), v=round(o['F'], 1), fan=o['fan'], w=o['w'], t=round(T[zz], 1), n=len(o['p'])))
        out[f'{cx},{cy}'] = rows; print(part, (cx, cy), '이음 방향: 0 = 뒤, 90 = 위, 180 = 앞; 층', len(rows))
        for q in rows:
            if round(q['z']*5) % 10 == 0 or q['z'] > 18.9: print(q)
