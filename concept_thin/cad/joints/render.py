"""창 없이 그림 (CPU). 그리는 방식은 cad/wingtail/render.py 와 같음 (점을 뿌려 깊이 순서로). python render.py [이름]"""
import sys, re, zipfile; from jcom import *; from PIL import Image, ImageDraw, ImageFont
FT = ImageFont.truetype('C:/Windows/Fonts/malgun.ttf', 22); PLA, PL2, CB, AL, SC, WI = (215, 222, 230), (245, 205, 120), (70, 70, 78), (150, 170, 190), (200, 70, 60), (90, 150, 230)
def draw(items, cam, up, name, title, W=1500, H=900, box=None, clip=None, dens=25.):
    f = np.array(cam, float); f /= np.linalg.norm(f); r = np.cross(up, f); r /= np.linalg.norm(r); u = np.cross(f, r); Lg = np.array([.35, .45, .85])@np.array([r, u, f]); P, C_ = [], []
    al = np.vstack([v for v, _, _ in items]) if box is None else np.array(box, float); q = np.c_[al@r, al@u]; lo, hi = q.min(0), q.max(0); s = min((W-60)/(hi-lo)[0], (H-90)/(hi-lo)[1]); o = (lo+hi)/2
    MS = [trimesh.Trimesh(v, t, process=False) for v, t, _ in items]; N = np.minimum(4e6, [m.area*s*s*dens/6 for m in MS]); N *= min(1, 8e6/N.sum())      # 메모리 한도
    for m, n, (_, _, c) in zip(MS, N, items):
        n = int(n); p, i = trimesh.sample.sample_surface(m, n, seed=0); nn = m.face_normals[i]
        if clip is not None: k = clip(p); p, nn = p[k], nn[k]
        d = nn@f; b = d < 0; sh = .35+.65*np.clip(np.abs(nn@Lg), 0, 1); col = np.array(c)[None]*sh[:, None]; col[b] = col[b]*[1., .72, .66]; P.append(p.astype(np.float32)); C_.append(col.astype(np.float32))
    P, C_ = np.vstack(P), np.vstack(C_); x = ((P@r-o[0])*s+W/2).astype(int); y = (H/2+20-(P@u-o[1])*s).astype(int); k = (x >= 0) & (x < W) & (y >= 0) & (y < H); idx = np.argsort((P@f)[k]); im = np.full((H, W, 3), 255, np.uint8); im[y[k][idx], x[k][idx]] = C_[k][idx].astype(np.uint8)
    I = Image.fromarray(im); ImageDraw.Draw(I).text((16, 10), title, fill=(20, 20, 20), font=FT); I.save(HERE/f'png/{name}.png')
ld = lambda n: pickle.load(open(HERE/f'out/{n}.pkl', 'rb')); A = lambda n, c=PLA: (*ld(n)['air'], c); X = lambda m, c: (*arr(m), c)
def ref(n, k, c): q = ld(n)['meta']['ref'][k]; return (*q, c)
def pod():
    r = ld('C6_R')['meta']['ref']; a = [A('C6_R'), A('C6_L', PL2)]; tube = X(man(r['tube'])^box((740, -50, 0), (900, 50, 100)), CB); rods = [X(man(r['rod_R'])^box((0, 0, 0), (1200, 75, 200)), CB), X(mir(man(r['rod_R']))^box((0, -75, 0), (1200, 0, 200)), CB)]
    draw(a+[tube]+rods, (-.6, .9, .5), (0, 0, 1), 'pod', 'C6 V 꼬리 가운데 블록 (좌우 두 쪽을 붙임), 꼬리관, V 판 봉'); draw(a+[tube]+rods, (.3, .6, -.9), (0, 0, 1), 'pod_below', 'C6 아래에서: 나사 머리 자리')
    draw([A('C6_R'), ref('C6_R', 'screw_R', SC), ref('C6_R', 'pin_R', CB)], (0, -1, .25), (0, 0, 1), 'pod_open', 'C6 오른쪽 쪽의 붙는 면: 꼬리관 홈, 선 길, 봉 구멍')
    draw(a+[X(man(r['rod_R']), CB), X(mir(man(r['rod_R'])), CB), ref('C6_R', 'screw_R', SC)], (-1, 0, 0), (0, 0, 1), 'pod_sec', 'C6 단면 x 910: 봉과 M3x20', clip=lambda p: p[:, 0] > 909.8, box=[(910, -52, 28), (910, 52, 92)])
def c4():
    q = ld('C4')['meta']['ref']; draw([A('C4')]+[(*v, SC) for v in q.values()], (-.7, .6, .5), (0, 0, 1), 'c4', 'C4 꼬리관 앞 받침과 나사 (옆판은 안 그림)')
def motor():
    q = pickle.load(open(HERE/'out/motor_asm.pkl', 'rb')); t = X(cyl((-30, 0, 0), (90, 0, 0), 25)-cyl((-31, 0, 0), (91, 0, 0), 23), CB); K = [(*q['plate'], (100, 100, 110)), (*q['clamps'], AL), (*q['bolts'], SC), (*q['mscrews'], SC), (*q['spacers'], WI), t]; draw(K, (-.6, .7, .7), (0, 0, 1), 'motor_mount', '리프트 모터 받침 (모터 뺌): 산 클램프 2, 받침 고리 1.5, 카본 판 3 mm'); draw(K+[(*q['motor'], PL2)], (0, -1, 0), (0, 0, 1), 'motor_side', '리프트 모터 받침 옆 (가운데 단면)', clip=lambda p: p[:, 1] > 0)
T_ = lambda k: next(t for t in IF['tubes'] if t['k'] == k)
tb = lambda k: X(cyl(T_(k)['a'], T_(k)['b'], T_(k)['OD'])-cyl(T_(k)['a'], T_(k)['b'], T_(k)['ID']), CB)
near = lambda v, lo, hi: (*arr(man(v[:2])^box(lo, hi)), v[2])
def root():
    a = [A('C1F_R'), A('C1A_R', PL2)]; rb = pickle.load(open(HERE/'out/rib.pkl', 'rb'))['WING_RIB_carbon2']['mesh']; c7 = [(rb[0]+np.array([0, 114., 0]), rb[1], CB)]; s = []; tubes = [near(tb(k), (0, 60, 0), (500, 156, 200)) for k in ('SPAR', 'PIN')]
    draw(a+c7+tubes+s, (.35, -.8, .5), (0, 0, 1), 'root', 'C1 뿌리 (앞·뒤 조각) 와 카본 리브, 스파, 핀'); draw([A('C1F_R'), A('C1A_R', PL2)], (0, 1, .15), (0, 0, 1), 'root_155', 'C1 의 y 155 면 (바닥에 놓이는 면)')
def wing(): draw([A('C2_R')], (0, -1, .15), (0, 0, 1), 'c2_155', 'C2 의 y 155 면'); draw([A('C2_R')], (.2, 1, .3), (0, 0, 1), 'c2_355', 'C2 의 y 355 면')
def hub():
    a = [A('C3I_R'), A('C3O_R', PL2), A('C3H_R', WI)]; r = ld('C3I_R')['meta']['ref']; bm = near((*r['boom'], CB), (30, 300, 0), (420, 500, 200)); w = [near(A('C2_R'), (0, 315, 0), (500, 356, 200))]
    draw(w+a+[bm], (-.6, .6, .55), (0, 0, 1), 'hub', 'C3 붐 허브 (안쪽·바깥쪽 조각, ESC 뚜껑)'); draw(w+a+[bm], (-.5, -.75, -.55), (0, 0, 1), 'hub_below', 'C3 아래·안쪽에서'); draw([A('C3I_R'), bm, (*r['esc'], AL), (*r['screws'], SC)], (0, 1, .1), (0, 0, 1), 'hub_inI', 'C3 안쪽 조각의 붙임면 (y 391), 붐·ESC'); draw([A('C3O_R')], (0, -1, .1), (0, 0, 1), 'hub_inO', 'C3 바깥 조각의 붙임면'); draw([A('C3I_R')], (-.2, -1, .1), (0, 0, 1), 'hub_355', 'C3 안쪽 조각의 y 355 면'); draw([A('C3H_R', WI)], (.3, .5, .8), (0, 0, 1), 'hub_hatch', 'ESC 뚜껑 안쪽')
    draw(a+[bm, (*r['esc'], AL)], (-1, 0, 0), (0, 0, 1), 'hub_sec', 'C3 단면 x 164', clip=lambda p: p[:, 0] > 164, box=[(164, 353, 10), (164, 413, 92)])
def c5(): q = ld('C5')['meta']['ref']; draw([A('C5')]+[(*v, SC) for v in q.values()], (-.7, .6, -.5), (0, 0, 1), 'c5', 'C5 꼬리관 뒤 받침 (아래에서), 나사 4')
def allr():
    a = [A(n, c) for n, c in (('C1F_R', PLA), ('C1A_R', PL2), ('C2_R', PLA), ('C3I_R', PL2), ('C3O_R', PLA), ('C3H_R', WI), ('C4', AL), ('C5', AL))]; draw(a+[near((*ld('C3I_R')['meta']['ref']['boom'], CB), (0, 300, 0), (450, 500, 200))]+[tb('SPAR'), tb('PIN'), near(tb('TAIL'), (0, -50, 0), (450, 50, 200))], (-.5, -.35, .8), (0, 0, 1), 'all', '모듈 C 오른쪽 날개 안쪽 전체')
def layer(pl, z0, name, title):
    x = y = z = 0.; feat = ''; S = []
    for l in zipfile.ZipFile(HERE/f'3mf/{pl}.3mf').read('Metadata/plate_1.gcode').decode('utf8', 'replace').splitlines():
        if l.startswith('; FEATURE:'): feat = l[10:].strip()
        elif l.startswith('; Z_HEIGHT:'): z = float(l.split(':')[1])
        elif l[:3] in ('G1 ', 'G0 ', 'G2 ', 'G3 '):
            d = {t[0]: float(t[1:]) for t in l.split(';')[0].split()[1:] if re.fullmatch(r'[XYIJE]-?[\d.]+', t)}; a, b = d.get('X', x), d.get('Y', y)
            if abs(z-z0) < .05 and d.get('E', 0) > 0:
                if l[1] in '23': i, j = d.get('I', 0), d.get('J', 0); cx, cy, r = x+i, y+j, np.hypot(i, j); t0, t1 = np.arctan2(y-cy, x-cx), np.arctan2(b-cy, a-cx); cw = l[1] == '2'; D = (t0-t1) % (2*np.pi) if cw else (t1-t0) % (2*np.pi); t = t0+(-1 if cw else 1)*np.linspace(0, D or 2*np.pi, 20); S.append((np.c_[cx+r*np.cos(t), cy+r*np.sin(t)], feat))
                else: S.append((np.array([[x, y], [a, b]]), feat))
            x, y = a, b
    al = np.vstack([q for q, _ in S]); lo, hi = al.min(0), al.max(0); k = min(1500/(hi-lo)[0], 1100/(hi-lo)[1]); I = Image.new('RGB', (1560, int((hi-lo)[1]*k+100)), 'white'); dr = ImageDraw.Draw(I)
    for q, f in S: dr.line([((a-lo[0])*k+30, I.height-30-(b-lo[1])*k) for a, b in q], fill=(200, 60, 40) if 'Outer' in f else (50, 110, 200) if 'Sparse' in f else (30, 150, 70), width=max(1, int(.42*k)))
    dr.text((16, 8), title, fill=(20, 20, 20), font=FT); I.save(HERE/f'png/{name}.png')
LY = [('C1_날개뿌리', .6, 'gcode_c1_face', 'C1 층 z 0.6 (y 155 막는 면)'), ('C1_날개뿌리', 38.4, 'gcode_c1_rib', 'C1 층 z 38.4 (리브 밑 바닥)'), ('C2_안쪽날개_오른', .6, 'gcode_c2_face', 'C2 층 z 0.6 (y 155 막는 면)'), ('C2_안쪽날개_오른', 70.2, 'gcode_c2_web', 'C2 층 z 70.2 (먼 핀 받침 세움판)'), ('C6_V블록', 8., 'gcode_pod_8', 'C6 층 z 8'), ('C6_V블록', 22., 'gcode_pod_22', 'C6 층 z 22 (봉 소켓)'), ('C4_작은것', 6., 'gcode_c4', 'C4 층 z 6'), ('C5_C7_받침', 6., 'gcode_c5', 'C5·C7 마개 층 z 6'), ('C1_날개뿌리', 20., 'gcode_c1', 'C1 층 z 20'), ('C1_날개뿌리', 36., 'gcode_c1b', 'C1 층 z 36 (리브 턱)'), ('C2_안쪽날개_오른', 60., 'gcode_c2', 'C2 층 z 60'), ('C2_안쪽날개_오른', 160., 'gcode_c2b', 'C2 층 z 160 (바깥 스파 받침)'), ('C3_허브안쪽_오른', 8., 'gcode_c3i', 'C3 안쪽 층 z 8'), ('C3_허브바깥_오른', 8., 'gcode_c3o', 'C3 바깥 층 z 8')]
def layers():
    for q in LY:
        if (HERE/f'3mf/{q[0]}.3mf').exists(): layer(*q)
if __name__ == '__main__':
    for n in sys.argv[1:] or ('pod', 'c4', 'motor', 'layers'): globals()[n](); print(n)
