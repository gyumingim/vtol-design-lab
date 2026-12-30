"""카본 옆판과 덧판의 재단 도면 (DXF, mm, R12). 모양은 ../iface.json keel 그대로. python keel.py -> dxf/"""
from body_lib import *; C_ = CrossSection
K = IF['keel']; O_ = HERE/'dxf'; O_.mkdir(exist_ok=True); HOLD = K.get('provisional', '')
def cs(p): p = np.array(p, float); s = np.sum(p[:,0]*np.roll(p[:,1], -1)-np.roll(p[:,0], -1)*p[:,1]); return C_([p if s > 0 else p[::-1]])
def rect(x, z, r=0): c = cs([(x[0]+r, z[0]+r), (x[1]-r, z[0]+r), (x[1]-r, z[1]-r), (x[0]+r, z[1]-r)]); return c.offset(r, m3.JoinType.Round, 2., 64) if r else c
def circ(h): return C_.circle(h['d']/2, 64).translate((h['x'], h['z']))
def write(n, shape, holes, marks=(), notes=()):
    """층 CUT = 자를 선, DRILL = 붙인 뒤 세 장을 한 번에 뚫을 구멍 (미리 자르지 않음), TAPER = 손으로 비스듬히 갈 자리의 안쪽 끝, NOTE = 글"""
    E = []; a = lambda *v: E.extend(map(str, v)); a(0, 'SECTION', 2, 'HEADER', 9, '$INSUNITS', 70, 4, 0, 'ENDSEC', 0, 'SECTION', 2, 'ENTITIES')
    def poly(c, ly):
        for q in c.to_polygons(): a(0, 'POLYLINE', 8, ly, 66, 1, 70, 1); [a(0, 'VERTEX', 8, ly, 10, f'{x:.3f}', 20, f'{y:.3f}', 30, 0) for x, y in q]; a(0, 'SEQEND')
    poly(shape, 'CUT'); [poly(c, 'TAPER') for c in marks]; b = shape.bounds()
    for i, t in enumerate((['PROVISIONAL - DO NOT ORDER / DO NOT CUT'] if HOLD else [])+list(notes)): a(0, 'TEXT', 8, 'NOTE', 10, round(b[0], 1), 20, round(b[3]+6+7*i, 1), 30, 0, 40, 5 if i == 0 else 3.5, 1, t)      # 주문하지 말 것 (확정되면 iface 의 keel.provisional 을 지우고 다시 만듦)
    [a(0, 'CIRCLE', 8, 'DRILL' if h['k'] == '뿌리 핀' else 'CUT', 10, h['x'], 20, h['z'], 30, 0, 40, h['d']/2) for h in holes]; a(0, 'ENDSEC', 0, 'EOF'); (O_/f'{n}.dxf').write_text('\n'.join(E)+'\n')
BASE = cs(K['outline'])
if OLD_IF:      # 발이 들어갈 자리: 옆판 밑변을 조금 올림
    for x0, x1, d in KC['lift']: BASE = BASE-(rect((x0, x1), (40, 66))-BASE.translate((0, d)))
IN = lambda c, h: (c^circ(h)).area() > .5*np.pi*h['d']**2/4
J_ = m3.JoinType.Round; YS = {q['k'].split(' (')[0]: q['y'] for q in K['stack']}      # 겹마다 안팎 면 y (풀 두께까지, 배치 담당 표)
def shapes():
    """이름 -> (겉선, 구멍, 두께, 장 수, 안쪽 면 y). 겉선은 배치 담당 것 그대로"""
    R = {}; b = BASE; W = [rect(w['x'], w['z'], w['r']) for w in K['windows']]
    for w in W: b = b-w
    R['옆판_2.0'] = (b, K['holes'], K['t'], 2, YS['옆판 2.0'][0]); T_ = K['tail_doubler']; q = cs(T_['outline']); q = (q.offset(2., J_, 2., 64).offset(-2., J_, 2., 64)^BASE)      # 안쪽 모서리만 R2 로 채움
    for w in W: q = q-w
    R['덧판_안_2.0'] = (q, [h for h in K['holes'] if IN(q, h)], T_['t'], 2, YS['안쪽 덧판 2.0'][0]); d = C_()
    for w in K['doubler']: d = d+rect(w['x'], w['z'])
    d = d^BASE
    for w in W: d = d-w
    n_ = K['outer_notch']; d = d.offset(-2., J_).offset(2., J_, 2., 64)-circ(n_); H = [h for h in K['holes'] if IN(d, h)]; bad = [h for h in K['holes'] if h not in H and (d^circ(h)).area() > .1]; assert not bad, bad
    R['덧판_앞밖_2.5'] = (d, H, 2.5, 2, YS['앞 바깥 덧판 2.5'][0]); P = K['pin_doubler']; q = cs(P['outline']); HL = K['holes']+([dict(k='뒷다리 덧판 끝 M3', x=P['hole']['x'], z=P['hole']['z'], d=P['hole']['d'])] if 'hole' in P and not OLD_IF else [])
    if OLD_IF: q = q-cs([(314, 40), (342.5, 40), (342.5, 67.1), (334, 66.6), (328, 66.2), (314, 65.1)])
    R['덧판_뒤밖_2.5'] = (q, [h for h in HL if IN(q, h)], P['t'], 2, YS['뒤 바깥 핀 덧판 2.5'][0]); S = K['pin_stop']; R['띠_앞핀_1.0'] = (rect(S['x'], S['z']), [dict(k='띠 M3', x=x, z=z, d=d_) for x, z, d_ in S['holes']], 1., 2, S['y'][0])
    r = next(h for h in K['holes'] if h['k'].startswith('C45 뒤 핀')); R['원판_뒤핀_1.0'] = (C_.circle(7., 96).translate((r['x'], r['z'])), [], 1., 2, YS['뒤 핀 끝 원판 Ø14 × 1'][0]); return R
TAPER = {'덧판_앞밖_2.5': ('GRIND OUTER FACE: x 222-232 only, 2.5 -> 0.3 mm at the rear edge',), '덧판_뒤밖_2.5': ('GRIND OUTER FACE: 10 mm along front end and top/bottom edge, 2.5 -> 0.3 mm at the edge', 'x 276-298 full, fade out to x 308, nothing behind x 308')}
def taper(n, c):      # 갈 자리의 안쪽 끝 선 (그 바깥 가장자리까지 0.3 으로)
    if n == '덧판_앞밖_2.5': return [c^rect((222, 240), (40, 110))]
    if n == '덧판_뒤밖_2.5': i = c.offset(-10., J_)+rect((308, 342), (40, 110)); return [(c-i)^rect((270, 298), (40, 110))]
    return []
def solids():      # 비행기 자리의 입체 (검사·그림용, 오른쪽). 덧판은 갈기 전 두께 (더 두꺼운 쪽)
    o = {}
    for n, (c, H, th, _, y0) in shapes().items():
        for h in H: c = c-circ(h)
        o[n] = c.extrude(th).transform(np.array([[1, 0, 0, 0], [0, 0, -1, y0+th], [0, 1, 0, 0]], float))
    return o
def sheet():      # 한 장 그림: 겉선, 구멍, 갈 자리
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; plt.rcParams['font.family'] = 'Malgun Gothic'; plt.rcParams['axes.unicode_minus'] = False; S_ = shapes(); fig, ax = plt.subplots(len(S_), 1, figsize=(20, 34), gridspec_kw=dict(height_ratios=[1, 1.1, 1.5, 1.8, 1.5, 1.1]))
    for a, (n, (c, H, t, k, y)) in zip(ax, S_.items()):
        for q in c.to_polygons(): a.plot(*np.vstack([q, q[:1]]).T, 'k', lw=1.4)
        for q in [p for m in taper(n, c) for p in m.to_polygons()]: a.fill(*q.T, color='#f0a24a', alpha=.5)
        for h in H: a.add_patch(plt.Circle((h['x'], h['z']), h['d']/2, fill=False, ec='#c0392b' if h['k'] == '뿌리 핀' else '#1f5fa8', lw=1.4)); a.annotate(f"Ø{h['d']:g} ({h['x']:g}, {h['z']:g})", (h['x'], h['z']), xytext=(0, -9 if h['d'] < 10 else 0), textcoords='offset points', ha='center', va='top', fontsize=8)
        b = c.bounds(); a.set_title(f"{n}  ×{k}   두께 {t:g}, y {y:g}~{y+t:g}   x {b[0]:g}~{b[2]:g}, z {b[1]:.1f}~{b[3]:.1f}   {'주황 = 바깥 면을 비스듬히 갈 자리' if taper(n, c) else ''}", loc='left', fontsize=12); a.set_aspect('equal'); a.grid(alpha=.3); a.margins(.03, .12)
    fig.suptitle('카본 옆판과 덧판 (mm, 비행기 좌표 x, z)   주문하지 말 것 / 자르지 말 것: 덧판 끝 시편이 먼저.   빨간 구멍 = 붙인 뒤 세 장을 한 번에 뚫음', fontsize=14, color='#c0392b', y=.995); plt.tight_layout(rect=(0, 0, 1, .985)); plt.savefig(HERE/'png/keel_plates.png', dpi=65); plt.close()
if __name__ == '__main__':
    J = {}
    for n, (c, H, t, k, _) in shapes().items(): write(n, c, H, taper(n, c), TAPER.get(n, ())); a = c.area()-sum(np.pi*h['d']**2/4 for h in H); J[n] = dict(t=t, count=k, holes=len(H), **({'주문': HOLD} if HOLD else {}), g_each=round(a*t*1.55e-3, 1), size=[round(c.bounds()[2]-c.bounds()[0], 1), round(c.bounds()[3]-c.bounds()[1], 1)]); print(n, J[n])
    [f.unlink() for f in O_.glob('*.dxf') if f.stem not in J]; sheet(); f_ = O_/'주문하지_말것.txt'; f_.write_text(f'이 폴더의 옆판과 덧판 도면은 임시입니다. {HOLD}\n', encoding='utf8') if HOLD else f_.unlink(missing_ok=True)
    json.dump(J, open(OUT/'keel.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
