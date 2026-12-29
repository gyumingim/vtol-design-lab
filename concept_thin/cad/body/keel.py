"""카본 옆판과 덧판의 재단 도면 (DXF, mm, R12). 모양은 ../iface.json keel 그대로. python keel.py -> dxf/"""
from body_lib import *; C_ = CrossSection
K = IF['keel']; O_ = HERE/'dxf'; O_.mkdir(exist_ok=True); HOLD = K.get('provisional', '')
def cs(p): p = np.array(p, float); s = np.sum(p[:,0]*np.roll(p[:,1], -1)-np.roll(p[:,0], -1)*p[:,1]); return C_([p if s > 0 else p[::-1]])
def rect(x, z, r=0): c = cs([(x[0]+r, z[0]+r), (x[1]-r, z[0]+r), (x[1]-r, z[1]-r), (x[0]+r, z[1]-r)]); return c.offset(r, m3.JoinType.Round, 2., 64) if r else c
def circ(h): return C_.circle(h['d']/2, 64).translate((h['x'], h['z']))
def write(n, shape, holes):
    E = []; a = lambda *v: E.extend(map(str, v)); a(0, 'SECTION', 2, 'HEADER', 9, '$INSUNITS', 70, 4, 0, 'ENDSEC', 0, 'SECTION', 2, 'ENTITIES')
    for q in shape.to_polygons():
        a(0, 'POLYLINE', 8, 'CUT', 66, 1, 70, 1); [a(0, 'VERTEX', 8, 'CUT', 10, f'{x:.3f}', 20, f'{y:.3f}', 30, 0) for x, y in q]; a(0, 'SEQEND')
    if HOLD: b = shape.bounds(); a(0, 'TEXT', 8, 'NOTE', 10, round(b[0], 1), 20, round(b[3]+6, 1), 30, 0, 40, 5, 1, 'PROVISIONAL - DO NOT ORDER / DO NOT CUT')      # 주문하지 말 것 (확정되면 iface 의 keel.provisional 을 지우고 다시 만듦)
    [a(0, 'CIRCLE', 8, 'CUT', 10, h['x'], 20, h['z'], 30, 0, 40, h['d']/2) for h in holes]; a(0, 'ENDSEC', 0, 'EOF'); (O_/f'{n}.dxf').write_text('\n'.join(E)+'\n')
BASE = cs(K['outline']); IN = lambda c, h: (c^circ(h)).area() > .5*np.pi*h['d']**2/4
def shapes():
    R = {}; b = BASE
    for w in K['windows']: b = b-rect(w['x'], w['z'], w['r'])
    R['옆판'] = (b, K['holes'], K['t'], 2, 'side')
    d = C_()
    for w in K['doubler']: d = d+rect(w['x'], w['z'])
    d = d^BASE
    for w in K['windows']: d = d-rect(w['x'], w['z'], w['r'])
    d = d.offset(-2., m3.JoinType.Round).offset(2., m3.JoinType.Round, 2., 64); H = [h for h in K['holes'] if IN(d, h)]; bad = [h for h in K['holes'] if h not in H and (d^circ(h)).area() > .1]
    for h in bad: d = d-circ(h).offset(.2, m3.JoinType.Round)
    R['덧판_안_2.0'] = (d, H, 2., 2, 'in'); R['덧판_밖_2.5'] = (d, H, 2.5, 2, 'out'); t = K['tail_doubler']; q = rect(t['x'], t['z'])^BASE; R['덧판_꼬리_2.0'] = (q, [h for h in K['holes'] if IN(q, h)], t['t'], 2, 'in'); t = K['pin_doubler']; st = json.load(open(HERE/'params.json', encoding='utf8'))['pin']['strip']; q = rect((st['x0'], st['x1']), t['z'])^(BASE+rect((300., st['x1']), st['z'])); HL = K['holes']+[dict(k='뒷다리 덧판 끝 M3', x=st['screw'][0], z=st['screw'][1], d=3.4)]      # 뒤로 늘림 (배치 담당과 합의, 12-27): 뒤 안장 볼트 바로 앞에 나사 하나 더
    R['덧판_핀밖_2.0'] = (q, [h for h in HL if IN(q, h)], t['t'], 2, 'out'); return R
def solids():      # 비행기 자리의 입체 (검사·그림용, 오른쪽)
    y, t = K['y'], K['t']; o = {}
    for n, (c, H, th, _, side) in shapes().items():
        for h in H: c = c-circ(h)
        y0 = {'side': y-t/2, 'in': y-t/2-th, 'out': y+t/2}[side]; o[n] = c.extrude(th).transform(np.array([[1, 0, 0, 0], [0, 0, -1, y0+th], [0, 1, 0, 0]], float))
    return o
if __name__ == '__main__':
    J = {}
    for n, (c, H, t, k, _) in shapes().items(): write(n, c, H); a = c.area()-sum(np.pi*h['d']**2/4 for h in H); J[n] = dict(t=t, count=k, holes=len(H), **({'주문': HOLD} if HOLD else {}), g_each=round(a*t*1.55e-3, 1), size=[round(c.bounds()[2]-c.bounds()[0], 1), round(c.bounds()[3]-c.bounds()[1], 1)]); print(n, J[n])
    f_ = O_/'주문하지_말것.txt'; f_.write_text(f'이 폴더의 옆판과 덧판 도면은 임시입니다. {HOLD}\n', encoding='utf8') if HOLD else f_.unlink(missing_ok=True)
    json.dump(J, open(OUT/'keel.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
