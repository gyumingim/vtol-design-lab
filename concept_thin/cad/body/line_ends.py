"""허공에서 시작하는 줄 찾기: python line_ends.py 파일.3mf ...  -> out/line_ends.json (3mf 의 sha256 별), png/line_ends_<판>.png
G-code 를 층마다 읽어 바로 아래 층에서 1.2 mm 넘게 떨어진 줄을 봄. 양 끝이 아래 층에 물린 곧은 줄 = 다리 (통과). 한쪽 끝 이상이 허공이거나 허공에서 꺾이면 실패. 성긴 속채움 줄과 그 위에 얹는 층 (on foam) 은 세기만 하고 실패로 보지 않음.
걸린 자리마다 size_ok = 감사의 크기 규칙 (2026-12-30): 바로 아래 층에서 2.0 mm 이하 그리고 1.0 mm 아래 층에서 3.0 mm 이하, 또는 3 mm 이하 실 (trim: 다듬기).
크기가 맞아도 저절로 통과시키지 않음: 끼우는 면·붙이는 면·나사 자리가 아닌지, 5 mm 안의 세기가 기준의 1.15 배 이상인지는 사람 (감사) 이 보고 line_ends_ok.json 에 적음.
make_package.py 는 통과했거나 거기 적힌 파일만 냄"""
import sys, re, json, zipfile, hashlib, pathlib, datetime, numpy as np
from scipy.ndimage import distance_transform_edt as edt, maximum_filter as mxf
H = pathlib.Path(__file__).resolve().parent; REC = H/'out/line_ends.json'; q = .1; REACH, HELD, BEND, LONG, FOAM, TOUCH = 1.2, .45, .6, 25., 9., .7
ACC = H/'line_ends_ok.json'      # 감사가 이름을 걸고 받아들인 파일: {3mf sha256: {file, who, places, note}}. 파일이 바뀌면 (새 해시) 무효
def layers(G):
    L, X, Y, Z, p, ft = {}, 0., 0., 0., None, ''
    for l in G.splitlines():
        if l.startswith('; Z_HEIGHT:'): Z = float(l.split(':')[1]); p = None
        elif l.startswith('; FEATURE:'): ft = l[10:].strip()
        elif l[:3] in ('G0 ', 'G1 ', 'G2 ', 'G3 '):
            m = dict(re.findall(r' ([XYEIJ])(-?[\d.]+)', l)); x, y, e = float(m.get('X', X)), float(m.get('Y', Y)), float(m.get('E', 0))
            if e > 0 and (x != X or y != Y) and ft not in ('Brim', 'Custom', 'Prime tower'):
                if p is None: p = [(X, Y, ft)]; L.setdefault(Z, []).append(p)
                if l[1] in '23' and 'I' in m:
                    c = np.array([X+float(m['I']), Y+float(m.get('J', 0))]); a0, a1 = np.arctan2(Y-c[1], X-c[0]), np.arctan2(y-c[1], x-c[0]); d = (a1-a0) % (2*np.pi) if l[1] == '3' else -((a0-a1) % (2*np.pi)); r = np.hypot(X-c[0], Y-c[1]); k = max(2, int(abs(d)*r/.2)); p += [(*(c+r*np.array([np.cos(a), np.sin(a)])), ft) for a in a0+d*np.arange(1, k)/k]
                p.append((x, y, ft))
            elif x != X or y != Y: p = None
            X, Y = x, y
    return L
def dens(p):
    a = np.array([k[:2] for k in p], float); n = [max(1, int(np.ceil(np.linalg.norm(v-u)/.08))) for u, v in zip(a[:-1], a[1:])]
    return np.concatenate([a[:1]]+[u+(v-u)*np.linspace(0, 1, k+1)[1:, None] for u, v, k in zip(a[:-1], a[1:], n)]), np.array([p[0][2]]+[q_[2] for q_, k in zip(p[1:], n) for _ in range(k)])
def check(f, pics=True):
    f = pathlib.Path(f); z = zipfile.ZipFile(f); gs = [k for k in z.namelist() if k.endswith('.gcode')]; assert len(gs) == 1, gs; L = layers(z.read(gs[0]).decode('utf8', 'ignore')); Zs = sorted(L); assert len(Zs) > 3
    A = np.array([k[:2] for Z in Zs for p in L[Z] for k in p]); lo = A.min(0)-2; N = np.ceil((A.max(0)+2-lo)/q).astype(int); ix = lambda s: tuple(((s-lo)/q).astype(int).T); prev, o, old = None, [], []
    for j, Z in enumerate(Zs):
        S = [dens(p) for p in L[Z]]; cur, sp = np.zeros(N, bool), np.zeros(N, bool)
        for s, t_ in S: cur[ix(s)] = 1; sp[ix(s[t_ == 'Sparse infill'])] = 1
        if prev is not None and (cur & ~mxf(prev, 2*int(.8/q)+1)).any():
            d = edt(~prev)*q; d5 = None
            foam = edt(edt(~psp)*q < FOAM)*q > FOAM-1.2 if psp.any() else psp      # 성긴 속채움으로 채운 곳 (줄 사이를 메움)
            for s, t_ in S:
                g = d[ix(s)]
                if g.max() < REACH: continue
                un = g > HELD; cl = np.linalg.norm(s[0]-s[-1]) < .6 and len(s) > 40
                if cl and not un.all(): i = int(np.argmin(un)); s, g, un, t_ = np.roll(s, -i, 0), np.roll(g, -i), np.roll(un, -i), np.roll(t_, -i)      # 닫힌 고리는 물린 곳에서 시작
                e = np.flatnonzero(np.diff(np.r_[0, un.astype(int), 0]))
                for a, c in zip(e[::2], e[1::2]):
                    if g[a:c].max() < REACH: continue
                    if (t_[a:c] == 'Sparse infill').mean() > .5: continue
                    if d5 is None: d5 = edt(~old[0])*q      # 1.0 mm (5층) 아래, 바닥 가까이는 첫 층
                    ft = str(max(set(t_[a:c]), key=list(t_[a:c]).count)); w = s[a:c]; h0, h1 = a > 0 or g[a] < TOUCH, c < len(s) or g[c-1] < TOUCH or (cl and not un.all()); st = np.linalg.norm(np.diff(w, axis=0), axis=1); ln = st[st < 1].sum(); t = w[-1]-w[0]; dv = np.abs(t[0]*(w-w[0])[:, 1]-t[1]*(w-w[0])[:, 0]).max()/np.linalg.norm(t) if np.linalg.norm(t) > .2 else 9.
                    k = 'on foam' if foam[ix(w)].mean() > .9 else 'free' if not (h0 or h1) else 'one end' if not (h0 and h1) else 'turns' if dv > BEND else 'long' if ln > LONG else 'bridge'; r = dict(z=Z, xy=(w[g[a:c].argmax()]).round(1).tolist(), kind=k, mm=round(float(ln), 1), reach=round(float(g[a:c].max()), 1), reach5=round(float(d5[ix(w)].max()), 1), ft=ft); o.append(r)
                    
        prev, psp = cur, sp; old = (old+[cur])[-5:]
    n = f.stem; T = []
    for r in sorted((r for r in o if r['kind'] not in ('bridge', 'on foam')), key=lambda r: -r['reach']):      # 가까운 줄끼리 한 자리로
        t = next((t for t in T if np.hypot(t['xy'][0]-r['xy'][0], t['xy'][1]-r['xy'][1]) < 10 and abs(t['z']-r['z']) < 1.5), None)
        if t is None: t = dict(xy=r['xy'], z=r['z'], reach=r['reach'], reach5=0., mm={}, ft=[]); T.append(t)
        t['reach5'] = max(t['reach5'], r['reach5']); t['mm'][r['kind']] = round(t['mm'].get(r['kind'], 0)+r['mm'], 1); t['ft'] = sorted({*t['ft'], r['ft']})
    for t in T: t['size_ok'] = 'trim' if sum(t['mm'].values()) <= 3. else bool(t['reach'] <= 2. and t['reach5'] <= 3.)
    B = [r for r in o if r['kind'] == 'bridge']; R = dict(file=f.name, ok=not T, bad=T, bridges=len(B), on_foam_mm=round(sum(r['mm'] for r in o if r['kind'] == 'on foam')), longest_bridge=max([r['mm'] for r in B], default=0), layers=len(Zs), made=datetime.datetime.now().isoformat(timespec='seconds'))
    if T and pics:
        import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; fig, ax = plt.subplots(3, 4, figsize=(20, 15))
        for a, t in zip(ax.flat, T):
            j = Zs.index(t['z']); [a.plot(*np.array([k[:2] for k in p]).T, color='.75', lw=7) for p in L[Zs[j-1]]]
            for p in L[t['z']]: m, u = dens(p); [a.plot(*np.where((u == f_)[:, None], m, np.nan).T, lw=1.4, color={'Bridge': 'r', 'Overhang wall': 'm', 'Outer wall': 'b', 'Inner wall': 'c'}.get(f_, 'g')) for f_ in set(u)]
            c = t['xy']; a.set_xlim(c[0]-13, c[0]+13); a.set_ylim(c[1]-13, c[1]+13); a.set_aspect('equal'); a.set_title(f"z {t['z']} {t['xy']} {t['reach']} mm {t['mm']}", fontsize=10)
        fig.savefig(H/f'png/line_ends_{n}.png', dpi=60); plt.close(fig)
    return hashlib.sha256(f.read_bytes()).hexdigest(), R
def passed(f):
    h = hashlib.sha256(pathlib.Path(f).read_bytes()).hexdigest(); J = json.loads(REC.read_text(encoding='utf8')) if REC.exists() else {}; A = json.loads(ACC.read_text(encoding='utf8')) if ACC.exists() else {}; return h in J and (bool(J[h]['ok']) or (h in A and not A[h].get('open')))      # open = 아직 판정 안 난 자리: 있으면 안 냄
if __name__ == '__main__':
    for f in sys.argv[1:]:
        h, R = check(f); J = json.loads(REC.read_text(encoding='utf8')) if REC.exists() else {}; J[h] = R; REC.write_text(json.dumps(J, ensure_ascii=False, indent=1), encoding='utf8'); print(R['file'], h[:8], 'PASS' if R['ok'] else 'FAIL', 'bridges', R['bridges'], 'longest', R['longest_bridge'], 'walls over foam infill mm', R['on_foam_mm'], flush=True)
        for t in R['bad']: print('   ', t, flush=True)
