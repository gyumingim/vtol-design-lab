"""1호기 뽑기 전에 하는 시험 조각 두 판 -> test/*.3mf + out/test.json.  python ../runjob.py 13 test_parts.py [시험1 | 시험2]
1_고리_이음_발: 관 구멍 고리, 관 속 마개, 몸통 이음 (x 150) 조각, 발 5/7/9 %, 붐 덧관 가운데 맞추개.  2_다리하나: 앞 꺾쇠, 마개, 발 7 %, 작업대 받침"""
from slicer import *; import slice_all as SA, legparts as LG
SEG = {'0': 'abcdef', '1': 'bc', '2': 'abged', '3': 'abgcd', '4': 'fgbc', '5': 'afgcd', '6': 'afgedc', '7': 'abc', '8': 'abcdefg', '9': 'abcdfg'}; w, hh, t = 3.2, 6., .9
BAR = dict(a=(0, hh-t, w, hh), d=(0, 0, w, t), g=(0, hh/2-t/2, w, hh/2+t/2), f=(0, hh/2, t, hh), b=(w-t, hh/2, w, hh), e=(0, 0, t, hh/2), c=(w-t, 0, w, hh/2))
def text(s, x, y, z, h=.6):      # 돋은 숫자, 가운데 맞춤
    o, X = [], 0.
    for c in s:
        if c == '.': o.append(box((X-.1, 0, z-.2), (X+.9, 1., z+h))); X += 1.7; continue
        o += [box((X+a, b, z-.2), (X+p, q, z+h)) for a, b, p, q in (BAR[k] for k in SEG[c])]; X += w+1.2
    return union(o).translate((x-(X-1.2)/2, y-hh/2, 0))
def ring(b): r = b/2; W = 5.2*len(str(b).replace('.', ''))+3; return cyl((0, 0, 0), (0, 0, 8), b+5)+box((-W/2, r+1, 0), (W/2, r+12, 2))-cyl((0, 0, -1), (0, 0, 9), b)+text(f'{b:g}', 0, r+7., 2.)
def plug(d, s): return cyl((0, 0, 0), (0, 0, 2), d+4)+box((-10, d/2+1, 0), (10, d/2+11, 2))+cyl((0, 0, 1.9), (0, 0, 9.4), d)+cyl((0, 0, 9.4), (0, 0, 10), d, d-1.2)+text(s, 0, d/2+6.4, 2.)
def seam():      # 진짜 B1, B2 에서 배 껍질 (y 52~84) 을 잘라 냄 + 당김 끈 구멍
    y0, y1 = 52., 84.; o = {}
    for n, xa, xb, xh, xt in (('B1', 118., 163., 125., 134.), ('B2', 150., 188., 181., 172.)):
        m = load(n)^box((xa, y0, 30), (xb, y1, 66)); c = m^box((xh-.5, 67, 0), (xh+.5, 69, 70)); z = c.bounding_box()[2]
        lo, hi = min(xh-7, xh+7), max(xh-7, xh+7); lo, hi = max(lo, xa), min(hi, xb); pad = Manifold.batch_hull([box((lo, 61, z+.3), (hi, 75, z+4.8)), box((xt-.5, 61, z+.3), (xt+.5, 75, z+.9))]); o[n] = max((m+pad-cyl((xh, 68, 0), (xh, 68, 90), 6.5)).decompose(), key=lambda q: q.volume())
    return o
def foot(p):
    m = load('B10'); z0 = m.bounding_box()[2]; m = m.translate((0, 0, -z0)); tag = box((16, -5, 0), (27, 5, 2.))+box((9, -2.5, 0), (17, 2.5, .4)); q = m+tag+text(str(p), 21.5, 0, 2.); mo = [(a, k.to_mesh().vert_properties[:, :3].astype(float)-[0, 0, z0], k.to_mesh().tri_verts, dict(c, sparse_infill_density=f'{p}%') if a == '찌그러지는 자리' else c) for a, k, c in (('찌그러지는 자리', LG.foam(), SA.FOAM), ('핀 자리', LG.boss(), dict(wall_loops='4', **SA.SOL)))]; return q, mo
def spacer():      # 덧관 Ø28/26 을 붐 Ø25/23 가운데에 잡아 줌 (굳을 때까지). 양끝 하나씩
    return cyl((0, 0, 0), (0, 0, 3), 34)-cyl((0, 0, 1.4), (0, 0, 4), 28.3)+cyl((0, 0, 1.3), (0, 0, 8), 22.7)-cyl((0, 0, -1), (0, 0, 9), 16)
HL = 60.
def holder():      # 가로관 Ø20 을 에폭시로 붙이는 받침. 관 축을 세워서 인쇄
    p = CrossSection([np.array([(-42, 0), (42, 0), (42, 12), (24, 12), (18, 18), (18, 40), (12, 48), (-12, 48), (-18, 40), (-18, 18), (-24, 12), (-42, 12)], float)]); q = Manifold.extrude(p, HL)-cyl((0, 30, -1), (0, 30, HL+1), 20.3); return q-union([cyl((x, -1, z), (x, 20, z), 5.2) for x in (-34, 34) for z in (12, HL-12)])
def item(n, m, S, mo=()): q = m.to_mesh(); return n, q.vert_properties[:, :3].astype(float), q.tri_verts, S, list(mo)
if __name__ == '__main__':
    H4 = dict(wall_loops='4', brim_width='3', **SA.SOL); sm = seam(); P1, P2 = [], []
    for b in (28.3, 25.3, 20.4, 20.3, 16.4, 16.3, 14.4, 14.3, 10.4, 10.3): P1.append(item(f'ring_{b}', ring(b), dict(wall_loops='4', brim_width='0', **SA.SOL)))
    for d, s in ((22.8, '22.8'), (13.7, '13.7'), (9.7, '9.7')): P1.append(item(f'plug_{s}', plug(d, s), dict(wall_loops='4', brim_width='0', **SA.SOL)))
    for n, m in sm.items(): P1.append(item(f'seam_{n}', m.transform(SA.XU), SA.SH))
    for p in (5, 7, 9): q, mo = foot(p); P1.append(item(f'foot_{p}', q, SA.SET['B10'], mo))
    for i in (1, 2): P1.append(item(f'sleeve_center_{i}', spacer(), dict(H4, brim_width='0')))
    n, V, T, S, M = SA.one('B9F'); P2.append(('B9F', V, T, S, M)); n, V, T, S, M = SA.one('B11'); P2.append(('B11', V, T, S, M)); n, V, T, S, M = SA.one('B10'); P2.append(('B10', V, T, S, M)); P2.append(item('holder', holder(), dict(wall_loops='5', brim_width='4', sparse_infill_density='40%', sparse_infill_pattern='gyroid')))
    for n, m in sm.items(): print(n, m.num_tri(), np.round(m.bounding_box(), 1), len(m.decompose()))
    A_ = sys.argv[1:]; f_ = OUT/'test.json'; J = json.load(open(f_, encoding='utf8')) if A_ and f_.exists() else {}; D_ = [(t, P) for t, P in (('시험1_고리_이음_발', P1), ('시험2_다리하나', P2)) if not A_ or any(a in t for a in A_)]; J.update({t: slice_plate(t, P, HERE/f'test/{t}.3mf') for t, P in D_}); json.dump(J, open(OUT/'test.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1, default=float)
    for t, r in J.items(): print(t, r)
    (HERE/'test/stl').mkdir(exist_ok=True)
    for n, V, T, *_ in sum([P for t, P in D_], []): trimesh.Trimesh(V, T, process=False).export(HERE/f'test/stl/{n}.stl')
