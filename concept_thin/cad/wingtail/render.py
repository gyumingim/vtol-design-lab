"""창 없이 그림: 점을 뿌려 깊이 버퍼로 그림 -> png/. python render.py"""
import ctypes; ctypes.windll.kernel32.SetProcessAffinityMask(ctypes.c_void_p(-1), ctypes.c_size_t(0x8000)); ctypes.windll.kernel32.SetPriorityClass(ctypes.c_void_p(-1), 0x40)
import io, pathlib, pickle, re, zipfile, numpy as np, trimesh
from PIL import Image, ImageDraw, ImageFont
HERE = pathlib.Path(__file__).resolve().parent; O = HERE/'png'; O.mkdir(exist_ok=True); D = pickle.load(open(HERE/'out/air.pkl', 'rb')); FT = ImageFont.truetype('C:/Windows/Fonts/malgun.ttf', 22)
COL = dict(W=(215, 222, 230), A=(245, 200, 70), V=(215, 222, 230), D=(245, 200, 70), S=(110, 190, 120), T=(110, 190, 120), H=(220, 90, 70), P=(120, 160, 230), r=(60, 60, 66))
def draw(items, cam, up, name, title, W=1700, H=950, box=None, clip=None, dens=25.):
    """items = [(점, 면, 색)], cam = 보는 쪽 (물체 → 눈), clip = f(점) 남길 것"""
    f = np.array(cam, float); f /= np.linalg.norm(f); r = np.cross(up, f); r /= np.linalg.norm(r); u = np.cross(f, r); L = np.array([.35, .45, .85])@np.array([r, u, f]); P, C, U_ = [], [], []
    allv = np.vstack([v for v, _, _ in items]) if box is None else np.array(box, float); q = np.c_[allv@r, allv@u]; lo, hi = q.min(0), q.max(0); s = min((W-60)/(hi-lo)[0], (H-90)/(hi-lo)[1]); o = (lo+hi)/2
    for v, t, c in items:
        m = trimesh.Trimesh(v, t, process=False); n = int(min(6e6, m.area*s*s*dens/6)); p, i = trimesh.sample.sample_surface(m, n, seed=0); nn = m.face_normals[i]
        if clip is not None: k = clip(p); p, nn = p[k], nn[k]
        d = nn@f; back = d < 0; sh = .35+.65*np.clip(np.abs(nn@L), 0, 1); col = np.array(c)[None]*sh[:, None]; col[back] = col[back]*[1., .72, .66]; P.append(p); C.append(col)
    P, C = np.vstack(P), np.vstack(C); x = ((P@r-o[0])*s+W/2).astype(int); y = (H/2+20-(P@u-o[1])*s).astype(int); k = (x >= 0) & (x < W) & (y >= 0) & (y < H); idx = np.argsort((P@f)[k]); im = np.full((H, W, 3), 255, np.uint8); im[y[k][idx], x[k][idx]] = C[k][idx].astype(np.uint8)
    I = Image.fromarray(im); ImageDraw.Draw(I).text((16, 10), title, fill=(20, 20, 20), font=FT); I.save(O/f'{name}.png')
A = lambda *n: [(*D['air'][k], COL[k[0]]) for k in n]; Rf = lambda *n: [(*D['ref'][k], (70, 70, 78) if 'servo' not in k else (90, 90, 200)) for k in n]
RW = ['W1_R', 'W2_R', 'W3_R', 'A1_R', 'A2_R', 'SERVO_HATCH_R', 'HORN_A_R', 'PITOT_TOP', 'PITOT_BOT']; RT = ['V1_R', 'V2_R', 'D1_R', 'D2_R', 'TAIL_HATCH_R', 'HORN_T_R']; L_ = lambda q: [k.replace('_R', '_L') for k in q if not k.startswith('PITOT')]; mv = D['move']
def arcs(x, y, a, b, i, j, cw):
    cx, cy = x+i, y+j; r = np.hypot(i, j); t0, t1 = np.arctan2(y-cy, x-cx), np.arctan2(b-cy, a-cx); d = (t0-t1) % (2*np.pi) if cw else (t1-t0) % (2*np.pi); d = d or 2*np.pi; n = max(2, int(d*r/.5)); t = t0+(-1 if cw else 1)*np.linspace(0, d, n+1); return np.c_[cx+r*np.cos(t), cy+r*np.sin(t)]
def gcode(pl):      # 한 줄씩: (z, 종류, 부품, 점들)
    x = y = z = 0.; feat, ob = '', 0
    for l in io.TextIOWrapper(zipfile.ZipFile(HERE/f'out/slice/{pl}.3mf').open('Metadata/plate_1.gcode'), 'utf8', errors='replace'):      # 한 줄씩 (메모리 아낌)
        l = l.rstrip()
        if l.startswith('; FEATURE:'): feat = l[10:].strip()
        elif l.startswith('; Z_HEIGHT:'): z = float(l.split(':')[1])
        elif l.startswith('; start printing object'): ob = int(l.rsplit(':', 1)[1])
        elif l[:3] in ('G1 ', 'G0 ', 'G2 ', 'G3 '):
            d = {t[0]: float(t[1:]) for t in l.split(';')[0].split()[1:] if re.fullmatch(r'[XYIJE]-?[\d.]+', t)}; a, b = d.get('X', x), d.get('Y', y)
            if d.get('E', 0) > 0 and ((a, b) != (x, y) or 'I' in d): yield z, feat, ob, arcs(x, y, a, b, d.get('I', 0), d.get('J', 0), l[1] == '2') if l[1] in '23' else np.array([[x, y], [a, b]])
            x, y = a, b
def layer(pl, z0, name, title):
    S = [(q, f) for z, f, _, q in gcode(pl) if abs(z-z0) < .05]; al = np.vstack([q for q, f in S if 'Outer' in f]); lo, hi = al.min(0), al.max(0); k = min(1640/(hi-lo)[0], 1640/(hi-lo)[1]); I = Image.new('RGB', (1700, int((hi-lo)[1]*k+110)), 'white'); dr = ImageDraw.Draw(I)
    for q, f in S: dr.line([((a-lo[0])*k+30, I.height-30-(b-lo[1])*k) for a, b in q], fill=(200, 60, 40) if 'Outer' in f else (50, 110, 200) if 'Sparse' in f else (30, 150, 70), width=max(1, int(.45*k)))
    dr.text((16, 8), title, fill=(20, 20, 20), font=FT); I.save(O/f'{name}.png')
def skin(pl):      # 껍질에 속 채움이 닿는 자리 사이 가장 큰 빈 원 (지름 mm), 부품마다
    from scipy.spatial import cKDTree; W, F = {}, {}
    for z, f, o, q in gcode(pl):
        if not ('Outer' in f or 'infill' in f or f == 'Inner wall'): continue      # 이음 곁 3줄 벽도 받침으로 셈
        d = np.linalg.norm(np.diff(q, axis=0), axis=1); p = np.vstack([a+(b-a)*np.linspace(0, 1, max(2, int(n/.6)+1))[:, None] for a, b, n in zip(q[:-1], q[1:], d)]); (W if 'Outer' in f else F).setdefault((o, round(z, 2)), []).append(p)
    R = {}
    for o in {k[0] for k in W}:
        zs = sorted(z for k, z in W if k == o); al = np.vstack([np.vstack(W[o, z]) for z in zs[::20]]); ax = int(np.argmax(np.ptp(al, axis=0))); T, C = {0: [], 1: []}, {0: [], 1: []}
        for z in zs[5:-5:4]:
            w = np.vstack(W[o, z]); c = np.floor(w[:, ax]); 
            for sd in (0, 1):      # 세로줄마다 바깥 면
                e = {}
                for i, u in enumerate(c): v = w[i, 1-ax]*(1 if sd else -1); (u not in e or v > e[u][0]) and e.__setitem__(u, (v, i))
                p = w[[i for _, i in e.values()]]; f = np.vstack(F[o, z]) if (o, z) in F else np.zeros((0, 2)); h = cKDTree(f).query(p)[0] < .9 if len(f) else np.zeros(len(p), bool); q = np.c_[p[:, ax], np.full(len(p), z)]; T[sd].append(q); C[sd].append(q[h])
        for s in (0, 1): q = np.vstack(T[s]); d = cKDTree(np.vstack(C[s])).query(q)[0]; i = int(np.argmax(d)); R[o] = max(R.get(o, (0,)), (round(2*float(d[i]), 1), s, *q[i].round(1).tolist(), round(float(np.mean(2*d > 25)), 4)))
    return R
import sys
if __name__ == '__main__' and 'skin' not in sys.argv:
    draw(A(*RW, *L_(RW), *RT, *L_(RT)), (-.5, .45, .7), (0, 0, 1), 'all', '바깥 날개 · 에일러론 · V 꼬리 (앞에서 비스듬히)', dens=60)
    draw(A(*RW), (0, 0, 1), (-1, 0, 0), 'wing_top', '오른쪽 날개 위'); draw(A(*RW)+Rf('pitot_tube'), (.25, -.25, -1), (-1, 0, 0), 'wing_bottom', '오른쪽 날개 아래: 서보 뚜껑, 혼, 피토')
    draw(A('W1_R', 'A1_R', 'SERVO_HATCH_R', 'HORN_A_R')+Rf('servo_w')+[(*mv['wing']['arm0'], (220, 90, 70))], (.6, .35, -.9), (-1, 0, 0), 'servo_close', '서보 칸과 혼 (아래에서)', box=[(270, 585, 55), (375, 660, 85)])
    draw(A('W1_R')+Rf('outer_spar', 'inner_spar'), (0, -1, .0), (0, 0, 1), 'root', '날개 1 뿌리 면 (안쪽에서 봄): 앞부터 피토 튜브, 안쪽 스파, 바깥 스파, 서보선', box=[(155, 411, 55), (365, 411, 92)])
    draw(A('W1_R'), (.3, .3, -1), (-1, 0, 0), 'pocket', '서보 칸 속 (뚜껑 뺌)', box=[(270, 585, 55), (335, 645, 85)])
    draw(A('W2_R', 'W3_R', 'A1_R', 'A2_R'), (.8, -.5, .6), (0, 0, 1), 'hinge', '경첩 마디와 홈 (뒤에서 비스듬히)', box=[(310, 700, 60), (390, 800, 85)])
    e = np.array(D['move']['wing']['axis']); draw([(v+np.array([28, 0, 0]), f, c) for v, f, c in A('A1_R', 'A2_R')]+A('W1_R', 'W2_R', 'W3_R'), (.9, -.35, .75), (0, 0, 1), 'hinge_open', '에일러론을 28 mm 뒤로 뺀 모습', box=[(300, 640, 60), (400, 780, 85)])
    for y, n in ((627, '서보 팔 y 627'), (672, '경첩 마디 y 672'), (700, '보통 자리 y 700'), (440, '스파 겹침 y 440')):
        K = [k for k in ('W1_R', 'W2_R', 'A1_R', 'SERVO_HATCH_R', 'HORN_A_R') if D['air'][k][0][:, 1].min() < y < D['air'][k][0][:, 1].max()]; draw(A(*K)+Rf('outer_spar', 'inner_spar', 'servo_w', 'ail_rod')+([(*mv['wing']['arm0'], (220, 90, 70))] if y == 627 else []), (0, -1, 0), (0, 0, 1), f'sec_{y}', f'단면: {n} (안쪽에서 봄)', clip=lambda p, y=y: (p[:, 1] > y) & (p[:, 1] < y+30), box=[(155, y, 50), (380, y, 92)], H=520)
    draw(A(*RT)+Rf('panel_rod_R', 'panel_pin_R'), (.3, -.9, .7), (0, 0, 1), 'tail_top', '오른쪽 V 판 (윗면)'); draw(A(*RT)+Rf('servo_t', 'panel_rod_R'), (.3, .6, -.9), (0, 0, 1), 'tail_bottom', '오른쪽 V 판 (아랫면): 서보 뚜껑과 혼')
    draw(A('V1_R')+Rf('panel_rod_R', 'panel_pin_R'), (0, -.809, -.588), (0, 0, 1), 'tail_root', 'V 판 뿌리 면')
    B_ = [(140, 640, 55), (240, 695, 85)]; pw = A('W2_R')+[(*D['air'][k], (175, 192, 225)) for k in ('PITOT_TOP', 'PITOT_BOT')]+Rf('pitot_tube'); draw(pw, (-.8, -.5, .6), (0, 0, 1), 'pitot', '피토 꽂이: 앞전에서 매끈하게 자라 나옴', box=B_, dens=60); draw(pw, (-.7, .75, -.45), (0, 0, 1), 'pitot_below', '피토 꽂이 (바깥쪽 아래에서)', box=B_, dens=60); draw(A('PITOT_BOT')+Rf('pitot_tube', 'pitot_body'), (-.3, -.3, 1), (-1, 0, 0), 'pitot_open', '피토 꽂이 아래 반쪽 (관 몸통은 앞전 속)', box=[(178, 645, 55), (226, 690, 80)], dens=60)
    draw(A('SERVO_HATCH_R')+Rf('servo_w'), (-.6, .8, .9), (0, 0, 1), 'hatch', '서보 뚜껑 + 서보')
    layer('1_날개안쪽', 30., 'gcode_W1_recv', '날개 1 (좌우) 층 z 30 (y 441): 스파 받침 고리'); layer('1_날개안쪽', 206., 'gcode_W1_servo', '날개 1 층 z 206 (y 617): 서보 칸'); layer('2_날개가운데', 60., 'gcode_W2', '날개 2 층 z 60 (y 705): 보통 자리'); layer('2_날개가운데', 27., 'gcode_W2_knuckle', '날개 2 층 z 27 (y 672): 경첩 마디'); layer('4_에일러론', 60., 'gcode_A', '에일러론 층 z 60')
if __name__ == '__main__':      # python render.py skin: 받침 간격만
    import json; r = {p: [v[0] for v in skin(p).values()] for p in ('1_날개안쪽', '2_날개가운데', '3_날개끝', '5_V판')}; print(r); (HERE/'out/skin_gap.json').write_text(json.dumps(r, ensure_ascii=False), encoding='utf8')
