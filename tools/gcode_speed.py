"""3mf 속 G-code 에서 부품별 바깥벽·안벽 속도, 층 시간, 팬, 온도. python tools/gcode_speed.py <3mf> <판 번호> [z0 z1] [물체 이름 일부]
지시 속도 = F 값 (길이 가중 평균). 실제 속도 = 가속 한계 (M204, 꺾이는 곳 9 mm/s) 를 넣어 계산한 것 (계산, 프린터에서 잰 것 아님). 층 시간도 같은 계산."""
import sys, re, math, zipfile, collections, json, numpy as np
JV = 9.0
def names(z, i):      # 물체 번호 -> 이름 (판의 slice_info)
    s = z.read('Metadata/slice_info.config').decode('utf8'); p = [q for q in s.split('<plate>')[1:] if f'key="index" value="{i}"' in q][0]
    return {int(a): b for a, b in re.findall(r'<object identify_id="(\d+)" name="([^"]*)"', p)}
def moves(t):
    x = y = z = 0.; F = 3000.; acc = 1000.; feat = ''; o = None; fan = 0; T = 0; lay = 0; w = 0
    for l in t:
        c = l[:4]
        if l[0:1] == ';':
            if l.startswith('; FEATURE:'): feat = l[10:].strip()
            elif l.startswith('; Z_HEIGHT:'): lay = float(l.split(':')[1])
            elif l.startswith('; LINE_WIDTH:'): w = float(l.split(':')[1])
            elif l.startswith('; start printing object'): o = int(l.rsplit(':', 1)[1])
            elif l.startswith('; stop printing object'): o = None
        elif c == 'M204' and (g := re.search(r'[SP]([\d.]+)', l)): acc = float(g[1])
        elif c == 'M106' and re.match(r'M106 (P1 )?S', l): fan = float(re.search(r'S([\d.]+)', l)[1])/2.55
        elif c in ('M104', 'M109') and 'S' in l: T = float(re.search(r'S([\d.]+)', l)[1])
        elif l[:3] == 'G4 ':
            k = re.search(r'([PS])([\d.]+)', l); yield dict(lay=lay, d=0, t=float(k[2])/(1000 if k[1] == 'P' else 1), ex=False, feat='멈춤', o=o, fan=fan, T=T, u=(0, 0, 0), F=0, acc=1, w=0, xy=(x, y))
        elif l[:3] in ('G1 ', 'G0 ', 'G2 ', 'G3 '):
            k = {a[0]: float(a[1:]) for a in l.split(';')[0].split()[1:] if re.match(r'[XYZEFIJ]-?[\d.]', a)}; F = k.get('F', F); n = (k.get('X', x), k.get('Y', y), k.get('Z', z)); d = math.dist((x, y, z), n); e = k.get('E', 0)
            if d > 1e-6: yield dict(lay=lay, d=d, ex=e > 0 and math.hypot(n[0]-x, n[1]-y) > 1e-6, feat=feat, o=o, fan=fan, T=T, u=((n[0]-x)/d, (n[1]-y)/d, (n[2]-z)/d), F=F/60, acc=acc, w=w, xy=((x+n[0])/2, (y+n[1])/2))
            elif e: yield dict(lay=lay, d=0, t=abs(e)/(F/60), ex=False, feat='되감기', o=o, fan=fan, T=T, u=(0, 0, 0), F=0, acc=1, w=0, xy=(x, y))
            x, y, z = n
def times(q):      # 앞뒤로 한 번씩 훑는 가속 계산
    n = len(q); v = [0.]*(n+1)
    for i in range(1, n):
        a, b = q[i-1], q[i]
        if a['d'] and b['d'] and a['ex'] == b['ex']: c = sum(p*r for p, r in zip(a['u'], b['u'])); s = math.sqrt(max(2-2*c, 1e-12)); v[i] = min(a['F'], b['F'], JV/s if s > .02 else 1e9)
    for i in range(n): v[i+1] = min(v[i+1], math.sqrt(v[i]**2+2*q[i]['acc']*q[i]['d'])) if q[i]['d'] else 0.
    for i in range(n-1, -1, -1): v[i] = min(v[i], math.sqrt(v[i+1]**2+2*q[i]['acc']*q[i]['d'])) if q[i]['d'] else 0.
    for i, m in enumerate(q):
        if not m['d']: continue
        a, b, A, d = v[i], v[i+1], m['acc'], m['d']; p = min(m['F'], math.sqrt((2*A*d+a*a+b*b)/2)); m['t'] = (p-a)/A+(p-b)/A+max(0, d-(2*p*p-a*a-b*b)/2/A)/max(p, 1e-6)
    return q
def table(f, i, z0=1, z1=1e9, who=''):
    z = zipfile.ZipFile(f); t = z.read(f'Metadata/plate_{i}.gcode').decode('utf8', 'replace').splitlines(); N = names(z, i); q = times(list(moves(t))); one = len(N) == 1; ids = {k for k, v in N.items() if who in v}
    L = collections.Counter(); S = collections.defaultdict(lambda: [0, 0, 0]); fan = []; T = collections.Counter(); W = collections.defaultdict(collections.Counter); see = set()
    for m in q:
        if not z0 <= m['lay'] <= z1: continue
        L[m['lay']] += m['t']
        if m['ex'] and (one or m['o'] in ids):      # 물체가 하나뿐인 판에는 물체 표시가 없음
            see.add(m['lay']); s = S[m['feat']]; s[0] += m['d']; s[1] += m['d']*m['F']; s[2] += m['t']; W[m['feat']][round(m['w'], 2)] += m['d']; fan.append((m['fan'], m['d'])); T[m['T']] += m['d']
    a = np.array([v for k, v in L.items() if k in see]); fa = np.array(fan)
    return dict(물체=sorted({N[k] for k in ids}), 층=len(a), 층시간_s=[round(float(np.percentile(a, p)), 1) for p in (5, 50, 95)], 팬=[round(float(b)) for b in (fa[:, 0].min(), np.average(fa[:, 0], weights=fa[:, 1]), fa[:, 0].max())], 노즐=[k for k, _ in T.most_common(3)],
                속도={k: dict(지시=round(s[1]/s[0]), 실제=round(s[0]/s[2]), 길이_mm=round(s[0]), 줄폭=[a for a, _ in W[k].most_common(2)]) for k, s in sorted(S.items(), key=lambda a: -a[1][0]) if s[0] > 20})
def line(n, r):
    f = lambda k: f"{r['속도'][k]['지시']}/{r['속도'][k]['실제']}" if k in r['속도'] else '-'
    return f"{n:<28} 층 {r['층']:>4}  층시간 {r['층시간_s']}  팬 {r['팬']}  노즐 {r['노즐']}  바깥벽 {f('Outer wall')}  안벽 {f('Inner wall')}  속 {f('Internal solid infill')}  (지시/실제 mm/s) 줄폭 {r['속도'].get('Outer wall', {}).get('줄폭')} {r['속도'].get('Inner wall', {}).get('줄폭')}"
if __name__ == '__main__':
    a = sys.argv; print(line(a[5] if len(a) > 5 else '전체', table(a[1], int(a[2]), *([float(b) for b in a[3:5]] or [1, 1e9]), *a[5:6])))
