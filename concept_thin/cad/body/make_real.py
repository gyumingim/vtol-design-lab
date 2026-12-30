"""진짜 출력물을 조립한 3D 페이지 자료: concept_thin/real.bin + real_data.js.  GB=2.5 python ../runjob.py 13 make_real.py  (C 부품이 바뀌어도 이 한 줄이면 됨: 다시 만들고 보기 폴더 concept-thin-body 에도 복사)
출력물 = 각 모듈의 조립 자리 그물 (body/out/*.npz, joints/out/*.pkl, wingtail/out/air.pkl), 무게 = 슬라이서 (브림 뺌).
카본·산 부품 = iface.json / layout.json 치수. 모터·관절·전장은 치수만 맞춘 단순한 모양, 프롭 날은 그림용."""
from body_lib import *; import pickle, datetime; from scipy.spatial import cKDTree as KD; import legparts as L, keel, check
CAD = HERE.parent; I_, LI = LAY['inputs'], LAY['items']; PARTS, BLOB = [], []; by, bz = I_['boom_y'], I_['boom_z']; VT = np.array([0, np.cos(np.radians(36)), np.sin(np.radians(36))])
SL = {d: {n: (g, f'cad/{d}/3mf/{pl}.3mf') for pl, q in json.load(open(CAD/d/'out/slice.json', encoding='utf8')).items() for n, g in q['parts'].items()} for d in ('body', 'joints', 'wingtail')}
def arr(m): q = m.to_mesh(); return np.array(q.vert_properties[:, :3], float), np.array(q.tri_verts, int)
def crease(v, f, V0, F0, deg=32):
    """날카로운 모서리만 나눈 꼭짓점 방향. 방향은 줄이기 전 그물 (V0, F0) 에서 가져옴 (줄인 점은 모두 원래 점)"""
    nr = lambda v, f: np.cross(v[f[:, 1]]-v[f[:, 0]], v[f[:, 2]]-v[f[:, 0]]); un = lambda n: n/np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-12); m = nr(v, f); k = np.linalg.norm(m, axis=1) > 1e-9; f, u = f[k], un(m[k]); u0 = un(nr(V0, F0)); t = V0[F0]
    e = np.stack([t[:, (k+1) % 3]-t[:, k] for k in range(3)], 1); e /= np.maximum(np.linalg.norm(e, axis=2, keepdims=True), 1e-12); ang = np.stack([np.arccos(np.clip(-(e[:, k]*e[:, k-1]).sum(1), -1, 1)) for k in range(3)], 1).ravel()
    c0 = F0.ravel(); o0 = np.argsort(c0, kind='stable'); s0 = np.searchsorted(c0[o0], np.arange(len(V0)+1)); at = KD(V0).query(v)[1]; c = f.ravel(); o = np.argsort(c, kind='stable'); s = np.searchsorted(c[o], np.arange(len(v)+1)); N = np.zeros((len(c), 3)); cs = np.cos(np.radians(deg))
    for a in range(len(v)):
        q = o[s[a]:s[a+1]]; w = o0[s0[at[a]]:s0[at[a]+1]]
        if len(q): U_, W_ = u[q//3], u0[w//3]; g = ((U_@W_.T > cs)*ang[w][None])@W_; bad = np.linalg.norm(g, axis=1) < 1e-6; g[bad] = U_[bad]; N[q] = g
    ni = np.round(un(N)*127).astype(np.int8); key = np.c_[c, ni]; uq, inv = np.unique(key, axis=0, return_inverse=True); return v[uq[:, 0]], uq[:, 1:].astype(np.int8), inv.reshape(-1, 3)
def weld(v, f): _, i, j = np.unique(np.round(v, 3), axis=0, return_index=True, return_inverse=True); v, f = v[i], j.ravel()[f]; return v, f[(f[:, 0] != f[:, 1]) & (f[:, 1] != f[:, 2]) & (f[:, 2] != f[:, 0])]
def put(k, name, mesh, grp, g=None, src=None, ex=(0, 0, 0), col=None, fold=None, note=None):
    v, f = weld(*(arr(mesh) if isinstance(mesh, Manifold) else (np.array(mesh[0], float), np.array(mesh[1], int)))); assert len(f), k; m = Manifold(Mesh(v.astype(np.float32), f.astype(np.uint32))); V0, F0 = v, f
    if m.status() == m3.Error.NoError and not m.is_empty(): v, f = arr(m.simplify(.02 if np.ptp(v, axis=0).max() < 120 else .04))      # 오차 0.02~0.04 mm 안에서 줄임
    else: print('안 줄임', k, m.status(), len(f))
    v, n, f = crease(v, f, V0, F0); lo = v.min(0); q = max(np.ptp(v, axis=0).max()/65535, 1e-6); P_ = np.round((v-lo)/q).astype(np.uint16); big = len(v) > 65535; off = sum(map(len, BLOB))
    b = P_.tobytes(); b += b'\0'*(-len(b) % 4); m = np.c_[n, np.zeros(len(n), np.int8)].tobytes(); t = f.astype(np.uint32 if big else np.uint16).tobytes(); t += b'\0'*(-len(t) % 4); BLOB.append(b+m+t)
    PARTS.append(dict(k=k, n=name, grp=grp, off=off, nv=len(v), nt=len(f), big=int(big), lo=[round(float(x), 4) for x in lo], q=float(q), ex=list(map(float, ex)), **{a: b for a, b in dict(g=g and round(float(g), 1), src=src, col=col, fold=fold, note=note).items() if b is not None}))
def pr(d, k, name, mesh, grp, ex, **o): g, pl = SL[d][k]; put(k, name, mesh, grp, g, pl, ex, **o)
def tube(a, b, D, d=0): a, b = np.array(a, float), np.array(b, float); u = (b-a)/np.linalg.norm(b-a); m = cyl(tuple(a), tuple(b), D); return m-cyl(tuple(a-u), tuple(b+u), d) if d else m
cg = lambda m: m.volume()*1.55e-3
mirv = lambda m: (np.array(m[0])*[1, -1, 1], np.array(m[1])[:, ::-1]); SD = ((1, '오른쪽'), (-1, '왼쪽')); my = lambda m, s: m if s > 0 else m.mirror((0, 1, 0))
def sweep(c, r, k):
    t = np.gradient(c, axis=0); t /= np.linalg.norm(t, axis=1)[:, None]; a = np.cross(t, [0, .31, .95]); a /= np.linalg.norm(a, axis=1)[:, None]; b = np.cross(t, a); w = np.arange(k)*2*np.pi/k; v = (c[:, None]+r*(np.cos(w)[None, :, None]*a[:, None]+np.sin(w)[None, :, None]*b[:, None])).reshape(-1, 3); n = len(c)
    f = [q for i in range(n-1) for j in range(k) for q in ((i*k+j, i*k+(j+1) % k, (i+1)*k+j), (i*k+(j+1) % k, (i+1)*k+(j+1) % k, (i+1)*k+j))]; e = (n-1)*k; return v, np.array(f+[(0, j+1, j) for j in range(1, k-1)]+[(e, e+j, e+j+1) for j in range(1, k-1)])
def body():
    for k, n, gr, ex in (('B0', '코 덮개', 'skin', (-190, 0, 0)), ('B1', '몸통 앞', 'skin', (0, 0, -120)), ('B2', '몸통 뒤', 'skin', (0, 0, -120)), ('B3', '등줄기 끝', 'skin', (110, 0, 0)), ('CF', '윗덮개 앞', 'cover', (0, 0, 230)), ('CR', '윗덮개 뒤', 'cover', (0, 0, 230)), ('HB', '배터리 뚜껑', 'cover', (0, 0, 300)), ('HA', '전원 플러그 뚜껑', 'cover', (0, 0, 300)),
        ('B4', '코 모터 받침', 'inner', (-60, 0, 0)), ('B5', '배터리 받침', 'inner', (0, 0, 60)), ('E8', '앞 ESC 받침', 'inner', (0, 0, 60)), ('E2', '비행 컨트롤러 받침', 'inner', (0, 0, 60)), ('E9', '수신기 받침', 'inner', (0, 0, 60)), ('E4', 'BEC 받침', 'inner', (0, 0, 60)), ('E5', '속도 센서 받침', 'inner', (0, 0, 60)), ('E6', 'GPS 받침', 'inner', (0, 0, 60)), ('E7', '전원 플러그 받침', 'inner', (0, 0, 60)),
        ('B7F', '앞 안장', 'skin', (0, 0, -210)), ('B7R', '뒤 안장', 'skin', (0, 0, -210))): z = np.load(OUT/f'{k}.npz'); pr('body', k, n, (z['v'], z['f']), gr, ex)
    GR = dict(다리관='Ø20/18', 봉='Ø16/14')
    for i, q, w in ((0, 'F', '앞'), (1, 'R', '뒤')):
        T_ = L.tubes(i); ex = (0, 0, -290); put('HBAR_'+q, f'{w} 가로관 Ø20/18', T_['가로관'], 'carbon', cg(T_['가로관']), ex=ex); put('HBIN_'+q, f'{w} 가로관 속관 Ø17.7/14 알루미늄', T_['속관'], 'buy', T_['속관'].volume()*2.7e-3, ex=ex)
        for s, sn in SD:
            j = '' if s > 0 else '_L'; N = 2*i+(s < 0)+1; nn = '' if N == 1 else f'_{N}'
            for x_ in L.bolts(i): put(f'LFOOT_{x_:g}{j}', f'{w} 안장 알루미늄 L 발 x {x_:g} {sn}', my(L.alfoot(x_), s), 'buy', L.alfoot(x_).volume()*2.7e-3, ex=(0, 0, -60), col='#c9ced6')
            pr('body', f'B9{q}{j}', f'{w} 꺾쇠 {sn}', my(load('B9'+q), s), 'skin', (0, s*70, -290))
            for a, d in (('다리관', -330), ('봉', -400)): put(f'{a}_{q}{j}', f'{w} {"미끄럼 봉" if a == "봉" else a} {GR[a]} {sn}', my(T_[a], s), 'carbon', cg(T_[a]), ex=(0, s*80, d))
            pr('body', 'B11'+nn, f'{w} 부싱 끝 덮개 {sn}', my(L.cap(i), s), 'inner', (0, s*80, -365)); pr('body', 'B10'+nn, f'{w} 발 {sn}', my(L.foot(i), s), 'inner', (0, s*80, -450))
            C, F_, u, Ln = L.axis(i); S = L.Q['spring']; a0 = L.TU['leg_s0']; x = np.cross(u, [0, 1, 0]); x /= np.linalg.norm(x); y = np.cross(u, x); t = np.linspace(0, 1, 460); R = (S['OD']-S['wire'])/2; w_ = 2*np.pi*16.8*t; ln = a0+.8+(S['fitted']-1.6)*t
            m = sweep(C+ln[:, None]*u+R*(np.cos(w_)[:, None]*x+np.sin(w_)[:, None]*y), S['wire']/2, 7); put(f'SPR_{q}{j}', f'{w} 스프링 {sn}', m if s > 0 else mirv(m), 'buy', 12.8, ex=(0, s*80, -360), col='#c9ced6')
            for a, nm in (('부싱', '미끄럼 부싱'), ('위고리', 'POM 고리'), ('멈춤고리', '멈춤 고리'), ('발핀', '발 속 봉'), ('글라이드', '발 글라이드')): put(f'{a}_{q}{j}', f'{w} {nm} {sn}', my(T_[a], s), 'carbon' if a in ('멈춤고리', '발핀') else 'buy', ex=(0, s*80, -365 if a == '부싱' else -400 if '고리' in a else -450), col={'부싱': '#d9b23c', '발핀': '#24282e', '멈춤고리': '#24282e'}.get(a, '#eef0f2'))
def joints():
    J = lambda n: pickle.load(open(CAD/f'joints/out/{n}.pkl', 'rb')); rb = J('rib')
    for s, sn in SD:
        q = '_R' if s > 0 else '_L'; e = lambda y, x=0, z=0: (x, s*y, z)
        for k, n, gr, ex in (('C1F', '날개 뿌리 앞', 'skin', e(100)), ('C1A', '날개 뿌리 뒤', 'skin', e(100, 40)), ('C2', '안쪽 날개', 'skin', e(170)), ('C3I', '붐 허브 안쪽', 'skin', e(240)), ('C3O', '붐 허브 바깥쪽', 'skin', e(340)), ('C3H', 'ESC 덮개', 'cover', e(290, 0, -90))): pr('joints', k+q, f'{n} {sn}', J(k+q)['air'], gr, ex)
        pr('joints', 'C6'+q, f'V 꼬리 가운데 블록 {sn}', J('C6'+q)['air'], 'skin', e(25, 220))
        for k, n, y0, ex in (('WING_RIB_carbon2', '날개 뿌리 리브', 114., e(70)), ('BODY_RIB_carbon2', '몸통 뿌리 리브', 105., e(0))): v, f = rb[k]['mesh']; v = np.array(v)+[0, y0, 0]; put(k[:4]+'RIB'+q, f'{n} 2 mm 카본 {sn}', (v, f) if s > 0 else mirv((v, f)), 'carbon', rb[k]['g'], ex=ex)
        for x, h in zip(I_['esc_x'], '앞뒤'): put(f'ESC_{h}{q}', f'리프트 ESC {h} {sn}', box((x-34, s*by-12.5, 22.2), (x+34, s*by+12.5, 30.8)), 'buy', 26, ex=e(290, 0, -45), col='#a3473a', note='겉 치수만 맞춘 상자')
    for k, n in (('C45', '꼬리관 받침'),): pr('joints', k, n, J(k)['air'], 'inner', (0, 0, 0))
def carbon():
    EX = lambda k, s: dict(OSPAR=(0, s*330, 0), PIN=(0, s*70, 0), TAIL=(220, 0, 0), TAIL_IN=(220, 0, 0), BSLV_F=(0, s*290, 0), BSLV_R=(0, s*290, 0), SKID=(220, 0, -60)).get(k, tuple(np.array([220, 0, 0])+45*VT*[1, s, 1]) if k[:4] == 'VROD' else (0, 0, 0))
    for t in IF['tubes']:
        k = t['k']
        if k[0] == 'H' or k in ('FPIN', 'BOOM'): continue
        m = tube(t['a'], t['b'], t['OD'], t['ID']); D = f"Ø{t['OD']:g}"+(f"/{t['ID']:g}" if t['ID'] else '')
        for s, sn in SD if t['mirror'] else ((1, ''),): put(k+('' if s > 0 else '_L'), f"{t['name']} {D} {sn}".strip(), my(m, s), 'carbon', cg(m), ex=EX(k, s))
    sp = next(t for t in IF['tubes'] if t['k'] == 'SPAR'); PG = IF['tube_tests']['spar_plug']
    for i, (y, l) in enumerate(zip(PG['at_y'], PG['length']), 1): gr, src = SL['joints']['SPAR_PLUG' if l == 20 else 'SPAR_PLUG12']; put(f'SPLUG_{i}', f'스파 속 마개 Ø15.7 × {l}', tube((sp['a'][0], y-l/2, sp['a'][2]), (sp['a'][0], y+l/2, sp['a'][2]), 15.7), 'inner', gr, src, note='스파 관 속에 에폭시로 붙임')
    for k, m in keel.solids().items():
        for s, sn in SD: put('판_'+k+('' if s > 0 else '_L'), ('옆판 2' if k.startswith('옆판') else k.replace('_', ' '))+f' mm 카본 {sn}', my(m, s), 'carbon', cg(m))
def blade(Lr, c0, pitch):
    n, m = 25, 24; e = np.linspace(0, 1, n); a = np.arange(m)*2*np.pi/m; r = Lr*(.1+.9*e); c = c0*(.45+2.1*e-1.9*e*e)/1.05*np.where(e > .93, np.sqrt(np.maximum(0, 1-((e-.93)/.07)**2))*.8+.2, 1); b = np.arctan2(pitch, 2*np.pi*r); u, w = c[:, None]*.5*np.cos(a), c[:, None]*.055*(1.6-e[:, None])*np.sin(a)
    v = np.stack([u*np.cos(b)[:, None]-w*np.sin(b)[:, None], np.repeat(r[:, None], m, 1), u*np.sin(b)[:, None]+w*np.cos(b)[:, None]], -1).reshape(-1, 3); f = [q for i in range(n-1) for j in range(m) for q in ((i*m+j, i*m+(j+1) % m, (i+1)*m+j), (i*m+(j+1) % m, (i+1)*m+(j+1) % m, (i+1)*m+j))]; E_ = (n-1)*m; f = np.array(f+[(0, j+1, j) for j in range(1, m-1)]+[(E_, E_+j, E_+j+1) for j in range(1, m-1)])
    return v, f if vol(v, f) > 0 else f[:, ::-1]
def vol(v, f): t = v[f]; return np.einsum('ij,ij->', t[:, 0], np.cross(t[:, 1], t[:, 2]))/6
def prop(Lr, c0, pitch, hub, h): v, f = blade(Lr, c0, pitch); a, b = arr(tube((0, 0, -h/2), (0, 0, h/2), hub)); return np.vstack([v, v*[-1, -1, 1], a]), np.vstack([f, f+len(v), b+2*len(v)])
def booms():
    A = pickle.load(open(CAD/'joints/out/motor_asm.pkl', 'rb')); t = next(q for q in IF['tubes'] if q['k'] == 'BOOM'); xa, xb = t['a'][0], t['b'][0]; j0, j1 = I_['joint']; B_ = lambda a, b, D, d=0: tube((min(a, b), by, bz), (max(a, b), by, bz), D, d)
    C8 = pickle.load(open(CAD/'joints/out/C8_cap.pkl', 'rb'))['air'][:2]; v7, f7 = pickle.load(open(CAD/'joints/out/C7_plug.pkl', 'rb'))['air'][:2]; ly = json.load(open(CAD/'joints/params.json', encoding='utf8'))['c7']['lock_y']; pn = next(t for t in IF['tubes'] if t['k'] == 'PIN'); v7 = np.array(v7); v7 = np.c_[-v7[:, 1], v7[:, 0]-6, v7[:, 2]]+[pn['a'][0], ly, pn['a'][2]]
    for s, sn in SD:
        g7, p7 = SL['joints']['C7_plug']; put('C7'+('' if s > 0 else '_L'), f'뿌리 핀 속 마개 {sn}', (v7, f7) if s > 0 else mirv((v7, f7)), 'inner', g7, p7, (0, s*70, 0))
        q = '' if s > 0 else '_L'; ex = (0, s*290, 0); m = B_(j0+22.5, j1-22.5, 25, 23); put('BOOM_M'+q, f'붐 가운데 Ø25/23 {sn}', my(m, s), 'carbon', cg(m), ex=ex)
        for x, xm, a, b, d, w in ((j0, I_['xf'], xa, j0-22.5, -1, '앞'), (j1, I_['xr'], j1+22.5, xb, 1, '뒤')):
            o = dict(ex=ex, fold=[x, s*(by-16), -s*d]); m = B_(a, b, 25, 23); put(f'BOOM_{w}{q}', f'붐 {w} Ø25/23 {sn}', my(m, s), 'carbon', cg(m), **o); al = dict(col='#9aa3ad', note='산 부품, 단순한 모양')      # fold = 접는 축 x, y, 도는 쪽 (안쪽으로 90도, cad/joints/README.md)
            put(f'JS_{w}{q}', f'접이 관절 {w} 안쪽 {sn}', my(B_(x-d*52.75, x, 28)-B_(x-d*60, x-d*8.75, 25.1), s), 'buy', ex=ex, **al); put(f'JM_{w}{q}', f'접이 관절 {w} 바깥쪽 {sn} (관절 한 벌 82 g)', my(B_(x, x+d*46.75, 28)-B_(x+d*8.75, x+d*60, 25.1), s), 'buy', 82, **al, **o)
            put(f'JR_{w}{q}', f'접이 관절 {w} 잠금 고리 {sn}', my(B_(x+d*1, x+d*35.6, 40, 28.1), s), 'buy', col='#7d8791', **o)
            for k, n, col, g in (('clamps', '모터 클램프', '#8794a6', None), ('plate', '모터 판 3 mm 카본', '#24282e', 7.9), ('spacers', '모터 받침 고리', '#dfe5ec', None), ('bolts', '클램프 볼트', '#c9ced6', None), ('mscrews', '모터 나사', '#c9ced6', None)): v, f = A[k][:2]; put(f'M{k}_{w}{q}', f'{w} {n} {sn}', (np.array(v)+[xm, s*by, bz], f), 'carbon' if k == 'plate' else 'buy', g, col=col, **o)
            v, f = C8; v = np.array(v); v = np.c_[(xa if d < 0 else xb)+d*(2.4-v[:, 2]), v[:, 1], v[:, 0]*-d]+[0, by, bz]; f = f if vol(v, f) > 0 else np.array(f)[:, ::-1]; g8, p8 = SL['joints']['C8_cap']; put(f'C8_{w}{q}', f'붐 끝 고리 {w} {sn}', (v, f) if s > 0 else mirv((v, f)), 'inner', g8, p8, **o)
            c = lambda z0, z1, D: tube((xm, by, bz+z0), (xm, by, bz+z1), D); m = c(19.4, 27, 55.6)+c(26.9, 27.7, 52)+c(27.6, 45, 55.6)+c(44.9, 48.3, 46)+c(48, 58, 10); put(f'MOT_{w}{q}', f'리프트 모터 MN501-S KV360 {w} {sn}', my(m, s), 'buy', 175, col='#9aa3ad', note='단순한 모양', **o)
            v, f = prop(I_['prop_r'], 44, 155, 22, 8); v = v@np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 1.]]); v, f = (v, f) if s > 0 else mirv((v, f)); put(f'PROP_{w}{q}', f'리프트 프롭 18×6.1 {w} {sn}', (np.array(v)+[xm, s*by, I_['prop_z']+1], f), 'prop', 30, note='날은 그림용', ex=ex, fold=o['fold']+[xm, s*by])      # 뒤 둘 = 프롭 축: 접을 때 붐과 직각으로 돌려 둠
def wingtail():
    D = pickle.load(open(CAD/'wingtail/out/air.pkl', 'rb')); A, R, MV = D['air'], D['ref'], D['move']; tl = np.array([220, 0, 0]); X6 = np.array([60, 0, 0])
    N = dict(W1=('바깥 날개 1', 'skin'), W2=('바깥 날개 2', 'skin'), W3=('날개 끝', 'skin'), A1=('에일러론 안쪽', 'ctrl'), A2=('에일러론 바깥쪽', 'ctrl'), HORN_A=('에일러론 혼', 'ctrl'), SERVO_HATCH=('에일러론 서보 뚜껑', 'cover'), V1=('V 꼬리 판 안쪽', 'skin'), V2=('V 꼬리 판 바깥쪽', 'skin'), D1=('러더베이터 안쪽', 'ctrl'), D2=('러더베이터 바깥쪽', 'ctrl'), HORN_T=('러더베이터 혼', 'ctrl'), TAIL_HATCH=('꼬리 서보 뚜껑', 'cover'))
    for k, m in A.items():
        if k[:5] == 'PITOT': pr('wingtail', k, '피토 꽂이 '+('위' if 'TOP' in k else '아래'), m, 'inner', (-60, 400, 0)); continue
        b, sd = k.rsplit('_', 1); s = 1 if sd == 'R' else -1; n, gr = N[b]; vt = lambda a: tl+np.array([1, s, 1])*VT*a
        ex = dict(W1=(0, s*400, 0), W2=(0, s*460, 0), W3=(0, s*520, 0), A1=(70, s*430, 0), A2=(70, s*490, 0), HORN_A=(70, s*430, -40), SERVO_HATCH=(0, s*400, -90), V1=vt(90), V2=vt(150), D1=vt(90)+X6, D2=vt(150)+X6, HORN_T=vt(90)+X6, TAIL_HATCH=vt(90)+[0, s*50, -70])[b]; pr('wingtail', k, f"{n} {'오른쪽' if s > 0 else '왼쪽'}", m, gr, ex)
    for s, sn in SD:
        g = lambda k: R[k] if s > 0 else mirv(R[k]); q = '' if s > 0 else '_L'; vt = lambda a: tl+np.array([1, s, 1])*VT*a
        put('SRV_A'+q, '에일러론 서보 KST X08 '+sn, g('servo_w'), 'buy', 8, ex=(0, s*400, -45), col='#3a8f96'); put('SRV_T'+q, '꼬리 서보 KST X08 '+sn, g('servo_t'), 'buy', 8, ex=vt(90)+[0, s*25, -35], col='#3a8f96')
        put('ROD_A'+q, '에일러론 경첩 봉 '+sn, g('ail_rod'), 'carbon', ex=(70, s*460, 0)); put('ROD_T'+q, '러더베이터 경첩 봉 '+sn, g('tail_rod'), 'carbon', ex=vt(120)+X6)
        for w, e_ in (('wing', (0, s*400, -45)), ('tail', vt(90)+[0, s*25, -35])):
            m = MV[w]; v, f = m['arm0'][:2]; put(f'ARM_{w}{q}', '서보 팔 '+sn, (v, f) if s > 0 else mirv((v, f)), 'buy', ex=e_, col='#eef0f2'); a = np.array(m['shaft'])+np.array(m['down'])*m['arm']; h = np.array(m['holes'][0]); sa = np.array(m['shaft_axis']); a = a+sa*np.dot(h-a, sa); put(f'LINK_{w}{q}', '서보 연결 철사 '+sn, my(tube(a, h, 1.5), s), 'buy', ex=e_, col='#c9ced6', note='자리는 대략')
        for k in [k for k in R if 'pin_' in k and not k.startswith('panel')]: e_ = vt(120)+(X6 if k[:3] == 'rud' else 0) if k[:4] in ('tail', 'rud_') else (70 if k[:3] == 'ail' else 0, s*(370 if '411' in k else 490 if '820' in k else 430 if '645' in k else 460), 0); put(k+q, '맞춤 핀 '+sn, g(k), 'carbon', ex=e_)
        put('panel_pin'+q, 'V 판 돌림 막이 봉 Ø4 '+sn, g('panel_pin_R'), 'carbon', ex=vt(45))
    put('pitot', '피토관', R['pitot_tube'], 'buy', ex=(-60, 400, 0), col='#c9ced6'); put('pitot_b', '피토 몸통', R['pitot_body'], 'buy', ex=(-60, 400, 0), col='#24282e')
def bought():
    CO = dict(battery='#d08a1d', pixhawk='#287a52', esc='#a3473a', pdb='#8d6530', xt90='#c7a008', receiver='#26818a', bec='#6e7a1f', bec2='#6e7a1f', airspeed='#7a4fa0', gps='#c25a86', cap='#33415c', buzzer='#444a52', diode='#33415c'); GM = dict(battery=617, pixhawk=42.4, esc=68, pdb=12, xt90=28, receiver=4.6, bec=5, bec2=5, gps=8, cap=10, buzzer=3, diode=6); bx = '겉 치수만 맞춘 상자'
    for q in LAY['packing']:
        k = q['k']
        if k in CO: put(k, q['n'], check.pbox(q), 'buy', GM.get(k), col=CO[k], ex=(0, 0, 150 if k == 'battery' else 110), note=bx)
        elif k[:4] in ('xt60', 'mpx-', 'mpx1'): put(k, q['n'], check.pbox(q), 'buy', 7.7 if k[0] == 'x' else 6, col='#c7a008' if k[0] == 'x' else '#26818a', ex=(0, (1 if q['c'][1] > 0 else -1)*50, 0), note=bx)
        elif k[:3] == 'ant': put(k, q['n'], tube(q['a'], q['b'], 2*q['r']), 'buy', col='#26818a', ex=(0, 0, 110))
    RT = {r['k']: r for r in LAY['packing_info']['routes']}; WC = dict(power='#c62828', signal='#1565c0', servo='#2e7d32', tube='#6d6f75')
    for w in IF['wires']: r = RT.get(w['k']); d = 2*r['r'] if r else w['channel_d']; put('선_'+w['k'], f"선: {w['frm']} → {w['to']}", check.pipe(w['P'], max(2., d*.7)), 'wire', col=WC.get(r['t'] if r else '', '#c62828'), note='길을 보여 주는 그림')
    nz = I_['thrust_z']; c = lambda a, b, D: tube((a, 0, nz), (b, 0, nz), D); put('NMOT', '앞 모터 AT3520 KV550', c(-94, -88, 40)+c(-88.1, -58, 43)+c(-58.1, -51, 40)+c(-110, -93, 10), 'buy', 218, ex=(-120, 0, 0), col='#9aa3ad', note='단순한 모양')
    t = np.linspace(0, 1, 26)[:-1]; m = Manifold.revolve(CrossSection([np.r_[[[0., -1.5], [22.5, -1.5]], np.c_[22.5*np.sqrt(1-t**2.2), 46*t], [[0., 46.]]]]), 72).rotate((0, -90, 0)).translate((-100, 0, nz)); put('SPIN', '스피너 Ø45', m, 'buy', 20, ex=(-300, 0, 0), col='#9aa3ad')
    v, f = prop(I_['nose_r'], 30, 203, 24, 9); a = .35+np.pi/2; Rm = np.array([[0, 0, -1], [np.cos(a), np.sin(a), 0], [np.sin(a), -np.cos(a), 0]]); f = f if np.linalg.det(Rm) > 0 else f[:, ::-1]; put('NPROP', '앞 프롭 13×8E', (v@Rm.T+[I_['nose_prop'], 0, nz], f), 'prop', 31, ex=(-250, 0, 0), note='날은 그림용')
if __name__ == '__main__':
    for f in (body, joints, carbon, booms, wingtail, bought): f(); print(f.__name__, len(PARTS), round(sum(map(len, BLOB))/1e6, 2), 'MB', flush=True)
    have = {p['k'] for p in PARTS}; assert len(have) == len(PARTS); print('페이지에 없는 출력물:', [n for d in SL for n in SL[d] if n not in have and n not in ('C7_plug', 'C8_cap')]); b = b''.join(BLOB); open(CT/'real.bin', 'wb').write(b)
    made = datetime.datetime.now().isoformat(timespec='minutes'); open(CT/'real_data.js', 'w', encoding='utf8', newline='\n').write('window.REAL='+json.dumps(dict(made=made, parts=PARTS), ensure_ascii=False, separators=(',', ':'))+';\n')
    import shutil; W = CT.parents[1]/'concept-thin-body'; [shutil.copyfile(CT/n, W/n) for n in ('real.html', 'real.bin', 'real_data.js') if W.exists()]
    print(len(PARTS), '개', sum(p['nt'] for p in PARTS), '삼각형', round(len(b)/1e6, 2), 'MB, 출력물', round(sum(p['g'] for p in PARTS if '3mf' in p.get('src', '')), 1), 'g')
