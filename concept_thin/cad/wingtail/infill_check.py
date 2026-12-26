"""지금 층 파일에서 껍질 받침 간격을 재고 (판 이름 일부) 껍질 접힘을 판정 (judge) -> out/infill.json. python infill_check.py [판 이름 일부 | judge]
판마다: 껍질에 속이 닿는 자리 사이 빈 곳, 위 덮개 바로 아래 층의 빈 곳. 다른 채움을 시험하려면 INF=4 python slice_all.py -> out/slice4."""
import sys, io, json, re, zipfile, collections, numpy as np
import ctypes; ctypes.windll.kernel32.SetPriorityClass(ctypes.c_void_p(-1), 0x40)
import pathlib; from scipy.spatial import cKDTree
HERE = pathlib.Path(__file__).resolve().parent; F = HERE/'out/infill.json'; J = json.load(open(F, encoding='utf8')) if F.exists() else {}; pat = sys.argv[1] if len(sys.argv) > 1 else ''
PL = ['1_날개안쪽', '2_날개가운데', '3_날개끝', '4_에일러론', '5_V판', '6_러더베이터']
def arc(x, y, a, b, i, j, cw):
    cx, cy = x+i, y+j; r = np.hypot(i, j); t0, t1 = np.arctan2(y-cy, x-cx), np.arctan2(b-cy, a-cx); d = (t0-t1) % (2*np.pi) if cw else (t1-t0) % (2*np.pi); n = max(2, int(d*r/.5)); t = t0+(-1 if cw else 1)*np.linspace(0, d, n+1); return np.c_[cx+r*np.cos(t), cy+r*np.sin(t)]
def layers(path):      # (부품, z) 마다 {종류: 점들}, 한 층씩
    x = y = z = 0.; feat, ob = '', 0; cur = collections.defaultdict(list)
    for l in io.TextIOWrapper(zipfile.ZipFile(path).open('Metadata/plate_1.gcode'), 'utf8', errors='replace'):
        if l.startswith('; FEATURE:'): feat = l[10:].strip()
        elif l.startswith('; Z_HEIGHT:'):
            if cur: yield z, cur
            cur = collections.defaultdict(list); z = float(l.split(':')[1])
        elif l.startswith('; start printing object'): ob = int(l.rsplit(':', 1)[1])
        elif l[:3] in ('G1 ', 'G0 ', 'G2 ', 'G3 '):
            d = {t[0]: float(t[1:]) for t in l.split(';')[0].split()[1:] if re.fullmatch(r'[XYIJE]-?[\d.]+', t)}; a, b = d.get('X', x), d.get('Y', y)
            if d.get('E', 0) > 0 and ((a, b) != (x, y) or 'I' in d):
                q = arc(x, y, a, b, d.get('I', 0), d.get('J', 0), l[1] == '2') if l[1] in '23' else np.array([[x, y], [a, b]]); n = np.linalg.norm(np.diff(q, axis=0), axis=1); cur[ob, feat].append(np.vstack([u+(w-u)*np.linspace(0, 1, max(2, int(k/.4)+1))[:, None] for u, w, k in zip(q[:-1], q[1:], n)]).astype(np.float32))
            x, y = a, b
    if cur: yield z, cur
def cells(q, d):      # 높이 10 mm x 시위 5 % 칸마다 가장 큰 빈 곳
    a = np.c_[(q[:, 2]//10).astype(int), np.clip((q[:, 4]*20).astype(int), 0, 19)]; o = {}
    for (i, j), g in zip(a.tolist(), d.tolist()): o[i, j] = max(o.get((i, j), 0), g)
    return [[i, j, round(g, 1)] for (i, j), g in sorted(o.items())]
def scan(path):
    P = collections.defaultdict(lambda: ([], [])); top = collections.defaultdict(list); prev = {}
    for n, (z, cur) in enumerate(layers(path)):
        now = {}
        for ob in {k[0] for k in cur}:
            g = {f: np.vstack(v) for (o, f), v in cur.items() if o == ob}; al = np.vstack([v for f, v in g.items() if f not in ('Brim', 'Custom')] or [np.zeros((0, 2))]); now[ob] = al
            br = [v for f, v in g.items() if f in ('Bridge', 'Internal Bridge', 'Internal bridge', 'Internal solid infill', 'Top surface')]
            if br and ob in prev and len(prev[ob]) and z > .7:
                d = cKDTree(prev[ob]).query(np.vstack(br))[0]; top[ob].append((float(d.max()), z))
            if n % 3 or 'Outer wall' not in g: continue
            w = g['Outer wall'][::2]; c = [v for f, v in g.items() if 'infill' in f or f in ('Inner wall', 'Bridge', 'Floating vertical shell')]; h = cKDTree(np.vstack(c)).query(w)[0] < .9 if c else np.zeros(len(w), bool); ax = int(np.argmax(np.ptp(w, axis=0))); b = np.floor(w[:, ax]-w[:, ax].min()).astype(int); lo, hi = np.full(b.max()+1, 1e9), np.full(b.max()+1, -1e9); np.minimum.at(lo, b, w[:, 1-ax]); np.maximum.at(hi, b, w[:, 1-ax]); sd = w[:, 1-ax] > (lo+hi)[b]/2      # 윗면·아랫면 따로 (맞은편 껍질에 닿은 자리를 세지 않게)
            u = (w[:, ax]-w[:, ax].min())/np.ptp(w[:, ax]); H_ = hi-lo; n_ = len(H_); u = 1-u if H_[int(n_*.1)] < H_[int(n_*.9)] else u; P[ob][0].append(np.c_[w, np.full(len(w), z, np.float32), 1e4*sd, u, (H_[b] < 6) | (b < 3) | (b > n_-5)])      # u: 두꺼운 끝 (앞전) 에서 0
            P[ob][1].append(h)
        prev = now
    R = {}
    for ob, (q, h) in P.items():      # 닿는 자리까지 3차원 거리. 위·아래 판 (z) 도 빈 곳의 두 배 = 지름
        q, h = np.vstack(q), np.concatenate(h); d = 2*cKDTree(q[h][:, :4]).query(q[:, :4])[0]; e = q[:, 5] > 0; d[e] = 2*cKDTree(q[h][:, :3]).query(q[e][:, :3])[0]      # 앞뒤 끝과 6 mm 보다 얇은 곳은 양면이 이어져 있어 함께 봄; k = int(np.argmax(d)); zmax = max(z for _, z in top[ob]) if top[ob] else 0
        t = sorted(top[ob], reverse=True); k = int(np.argmax(d)); R[ob] = dict(gap_max=round(float(d.max()), 1), gap_p99=round(float(np.percentile(d, 99)), 1), gap_mean=round(float(d.mean()), 1), at=q[k][:3].round(1).tolist(), touch=round(float(h.mean()), 3), top_span_max=round(2*t[0][0], 1) if t else 0, top_at_z=t[0][1] if t else 0, zmax=float(q[:, 2].max()), cells=cells(q, d))
    return R
def judge():      # 껍질 접힘. 칸마다: 잰 빈 곳 폭의 네모 판 (둘레 받침만) 또는 굽은 껍질 (0.18 E t/R) 가운데 큰 값
    import walls; walls.measure = lambda: json.load(open(HERE/'strength.json', encoding='utf8'))['walls_measured']
    import strength as S; K, G, W, T = S.K, S.G, S.W, S.T; E, t, D = 1800., .5, np.pi**2/12/(1-.35**2); need = 1.5; O = {}      # E = 층 가로 낮은 쪽
    def Rc(up):      # 겉면 점들의 굽은 반지름 (시위 비 마다)
        x, z = up[:, 0], up[:, 1]; dx, dz = np.gradient(x), np.gradient(z); k = np.abs(dx*np.gradient(dz)-dz*np.gradient(dx))/np.maximum((dx*dx+dz*dz)**1.5, 1e-9); return lambda u: 1/max(np.interp(u, (x-x.min())/np.ptp(x), k), 1e-6)
    def sect(y):      # 날개 y: 굽힘 응력, 전단 (3 g, 100 km/h 에서 에일러론 위·아래 끝까지 가운데 굽힘·비틀림·전단 각각 가장 큰 값)
        A, c, _ = S.shell(y); u, l = G.foil(y, G.at(y)[2]); z = (u-l)/2*c; Is = 2*np.trapezoid(z*z, G.U*c)*t; h = 2*z.max(); Ic = np.pi/64*((16**4-14**4 if y < 904 else 0)+(20**4-18**4 if y < 449 else 0)); Ei, Ec = 2700*Is, 55e3*Ic; Q = [S.wing(y, 3., k) for k in (1, 0, -1)]; q = [max(abs(v[i]) for v in Q) for i in range(3)]; return q[1]*1e3*Ei/(Ei+Ec)*z.max()/Is, abs(q[0])*1e3/(2*A*t)+abs(q[2])/(2*h*t), Rc(np.c_[G.U*c, u*c]), lambda u: 1.
    def vsect(w):
        c = K.tle(w)[1]; A = .685*.1*c*c*.88; z = K.thalf(K.UT, c); Is = 2*np.trapezoid(z*z, K.UT*c)*t; h = 2*z.max(); Ec = 55e3*np.pi/64*(1e4-8**4)*(w < 239); q = max((S.vt(w, .8, k) for k in (1, -1)), key=lambda q: q[0]); Ei = 2700*Is; return q[1]*1e3*Ei/(Ei+Ec)*z.max()/Is, q[0]*1e3/(2*A*t)+q[2]/(2*h*t), Rc(np.c_[K.UT*c, z]), lambda u: 1.
    def csect(nm, c1, R, L):      # 조종면: 마디 사이 (L) 가운데에 막대 힘, 고른 힘. 앞코 반원 + 쐐기
        U = S.SURF[nm]; Is = 2*t*c1*(R*R+R*.5+.25)/3+np.pi*R**3*t/2; M = U['pushrod_N']*L/4+U['N']*L/8*.3; A = .5*c1*2*R; x = np.linspace(0, 1, 201); return lambda y: (M*R/Is, U['hinge_Nm']*1e3/(2*A*t)+U['pushrod_N']/(4*R*t), lambda u: R if u*(c1+R) < R else 1e6, lambda u: min(1, max(1-(u*(c1+R)-R)/c1, 0)+.5/R))      # 응력은 높이 따라 줄어듦
    a_ = csect('에일러론', float(np.mean([G.at(560)[1], G.at(960)[1]]))*.25, 4.5, 92.); r_ = csect('러더베이터', K.tle(204)[1]*.3, 3.6, 84.)
    # V1 은 서보 칸 천장 (z 63) 이 있는 것
    F_ = {'1_날개안쪽': lambda i, r: (min(411+10*i+5, 644), .75 if 560 < 411+10*i < 960 else 1, sect), '2_날개가운데': lambda i, r: (min(645+10*i+5, 819), .75, sect), '3_날개끝': lambda i, r: (min(1000-10*i-5, 990), .75 if 1000-10*i < 960 else 1, sect), '4_에일러론': lambda i, r: (0, 1, a_), '5_V판': lambda i, r: (min((48 if r['top_at_z'] > 50 else 204)+10*i+5, 350), .7, vsect), '6_러더베이터': lambda i, r: (0, 1, r_)}
    for p, f in F_.items():
        for k in ('지금',):
            b = []; mem = {}
            for r in J[p][k]:
                for i, j, g in ((i, j, max(g, 1.)) for i, j, g in r['cells']):
                    y, us, fn = f(i, r); s_, v, R, pr = mem.setdefault(y, None) or mem.__setitem__(y, fn(y)) or mem[y]; s_ *= pr((j+.5)/20*us); c_ = max((E*.18*t/max(R((j+.5)/20*us), 1)), 4*D*E*(t/g)**2); tc = max(E*.18*t/max(R((j+.5)/20*us), 1), 5.34*D*E*(t/g)**2); b.append((s_/c_+(v/tc)**2, y, round((j+.5)/20*us, 2), g, round(float(s_), 2), round(float(v), 2), round(float(c_), 2)))
            b.sort(reverse=True); w = b[0]; O[p] = dict(sf=round(1/w[0], 2), at_y=w[1], x_c=w[2], gap=w[3], s=w[4], t=w[5], s_cr=w[6], below=sum(1/q[0] < need for q in b), cells=len(b))
    st = {}      # 비틀림 강성: 껍질 통 + 속. 속의 G = 0.95 GPa x 밀도^2 (휨만) ~ E x 밀도/6 (당김만, 위쪽 끝)
    for y in (450, 700, 900):
        A, c, _ = S.shell(y); u, l = G.foil(y, G.at(y)[2]); x = G.U*c; H_ = (u-l)*c; per = 2.05*c; tube = 950*4*A*A*t/per; Jc = np.trapezoid(H_**3, x)/3; g_ = lambda r: (950*r*r, 2700*r/6); st[y] = {f'{a}': round(float(100*((tube+Jc*g_(.04)[i])/(tube+Jc*g_(.05)[i])-1)), 2) for i, a in enumerate(('적게', '많게'))}
    J['판정'] = dict(need=need, buckling=O, GJ_change_pct=st); F.write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding='utf8'); [print('ok' if v['sf'] >= need else '!!', k, v) for k, v in O.items()]; print('비틀림 강성 변화 %', st)
if __name__ == '__main__' and pat == 'judge': judge()
elif __name__ == '__main__':
    for p in PL:
        if pat not in p: continue
        J[p] = {k: list(scan(HERE/f'out/{d}/{p}.3mf').values()) for k, d in (('지금', 'slice'),)}; F.write_text(json.dumps(J, ensure_ascii=False, indent=1), encoding='utf8'); [print(p, k, [(r['gap_max'], r['gap_p99'], r['gap_mean'], r['touch'], r['top_span_max'], r['top_at_z']) for r in v], flush=True) for k, v in J[p].items()]
