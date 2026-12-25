"""12-25 조종면 무게 · 경첩 뒤 무게중심 · 경첩 둘레 관성을 G-code 압출에서 바로 셈 (떨림 계산 flutter.py 가 읽음). python tools/surf_balance.py <PLA_3 3mf> [결과 json]
압출 길이마다 가운데 자리를 설계 자리 (조종면 중립) 로 되돌림. 조각 맞춤 봉·경첩 반쪽·막대 끝은 아래 EXTRA 로 더함 (추정). 재지 않음."""
import sys, re, json, zipfile, pathlib, datetime, numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M, vtail as V, surf as S, make_3mf as K
SKIP = ('Support', 'Brim', 'Skirt', 'Prime tower', 'Wipe', 'Custom')
def moves(z, i):      # 판 i: 부품 번호 -> [E, x, y, z] (판 좌표), 판 전체 E
    o = None; ft = ''; x = y = h = 0.; R = {}; tot = 0.
    for L in z.read(f'Metadata/plate_{i}.gcode').decode('utf8', 'replace').splitlines():
        if L.startswith('; start printing object'): o = int(L.rsplit(':', 1)[1]); continue
        if L.startswith('; stop printing object'): o = None; continue
        if L.startswith('; FEATURE:'): ft = L[10:].strip(); continue
        if L[:3] not in ('G0 ', 'G1 ', 'G2 ', 'G3 '): continue
        d = {t[0]: t[1:] for t in L.split(';')[0].split()[1:]}; f = lambda k, v: float(d[k]) if d.get(k) else v; nx, ny, h, e = f('X', x), f('Y', y), f('Z', h), f('E', 0.)
        if e > 0:
            tot += e
            if o is not None and not any(s in ft for s in SKIP): R.setdefault(o, []).append((e, (x+nx)/2, (y+ny)/2, h))
        x, y = nx, ny
    return {k: np.array(v) for k, v in R.items()}, tot
def run(f):
    z = zipfile.ZipFile(f); s = z.read('Metadata/slice_info.config').decode(); n = len(re.findall('<plate>', s)); cols = int(np.ceil(np.sqrt(n)))
    items = [[float(v) for v in t.split()] for t in re.findall(r'<item [^>]*transform="([^"]+)"', z.read('3D/3dmodel.model').decode('utf8', 'replace'))]; out = {}; OX, OY = (float(v) for v in json.loads(z.read('Metadata/project_settings.config'))['extruder_offset'][0].split('x'))      # 프로필의 노즐 자리 (0x2): G-code 좌표가 그만큼 빠져 있음
    ail = dict(zip(('안쪽', '바깥쪽'), M.aileron(M.SRC))); I3 = np.eye(3)
    for b in re.findall(r'<plate>.*?</plate>', s, re.S):
        i = int(re.search(r'key="index" value="(\d+)"', b)[1]); names = {int(a): q for a, q in re.findall(r'identify_id="(\d+)" name="([^"]*)"', b)}
        if not any(q[:3] in ('03_', '13_') for q in names.values()): continue
        w = float(re.search(r'key="weight" value="([\d.]+)"', b)[1]); Q, tot = moves(z, i); ox, oy = ((i-1) % cols)*K.STRIDE, -((i-1)//cols)*K.STRIDE
        for o, a in Q.items():
            q = names[o]; T = items[o-101]; g = a[:, 0]*w/tot; X, Y = a[:, 1]+OX+ox-T[9], a[:, 2]+OY+oy-T[10]; P = np.c_[(Y, -X) if T[0] == 0 else (X, Y)]; P = np.c_[P, a[:, 3]]      # 조각 좌표 (가운데 0, 바닥 0)
            s_ = '오른쪽' if '오른쪽' in q else '왼쪽'; mir = np.diag([1, -1, 1.]) if s_ == '왼쪽' else I3
            if q[:3] == '03_': k = '안쪽' if '안쪽' in q else '바깥쪽'; ref = ail[k]; ax = np.array(M.UP_R if s_ == '오른쪽' else M.UP_L, float)
            else: ref = V.rudder(1 if s_ == '오른쪽' else -1) ^ (M.box(0, 2000, -100, 100, -10, V.SPLIT) if '1of2' in q else M.box(0, 2000, -100, 100, V.SPLIT, 1000)); ax = I3
            v = M.tm(ref).vertices@mir.T@ax.T; c = np.array([*(v.min(0)+v.max(0))[:2]/2, v[:, 2].min()]); e = np.ptp(v, 0)/2+.3; ok = np.all(np.abs(P-[0, 0, np.ptp(v[:, 2])/2]) < e, 1); assert g[~ok].sum() < .02*g.sum(), (q, g[~ok].sum(), P.min(0), P.max(0), e); g, P = g[ok]*g.sum()/g[ok].sum(), P[ok]      # 밖에 떨어진 압출 (줄 옮길 때) 은 뺌
            D = (P+c)@ax@mir      # 설계 자리
            if q[:3] == '03_': h = np.array([S.axis(y)[:2] for y in (560., 960.)]); t = (D[:, 1]-560)/400; ru, rv = D[:, 0]-(h[0, 0]+t*(h[1, 0]-h[0, 0])), -(D[:, 2]-(h[0, 1]+t*(h[1, 1]-h[0, 1])))
            else: ru, rv = D[:, 0]-V.XH, D[:, 1]
            out.setdefault(('에일러론 ' if q[:3] == '03_' else '러더베이터 ')+s_, []).append((g, ru, rv))
    EX = {'에일러론': [('CA 경첩 반쪽 4 + 접착', .9, 6., 0.), ('맞춤 봉 Ø3x28 2', .63, 12., 0.), ('막대 끝·멈춤', .3, 0., S.AILS['rh'])], '러더베이터': [('막대 끝·멈춤', .3, 0., S.TAIL['rh'])]}; R = {}
    for k, L in sorted(out.items()):
        g, u, v = (np.concatenate(c) for c in zip(*L)); pr = float(g.sum()); e = EX[k.split()[0]]; g, u, v = np.r_[g, [q[1] for q in e]], np.r_[u, [q[2] for q in e]], np.r_[v, [q[3] for q in e]]; m = g.sum(); x = (g*u).sum()/m; yv = (g*v).sum()/m; I = (g*(u*u+v*v)).sum()
        R[k] = dict(출력_g=round(pr, 2), 무게_g=round(float(m), 2), 경첩뒤_무게중심_mm=round(float(x), 2), 밑쪽_mm=round(float(yv), 2), 정적모멘트_g_mm=round(float(m*x)), 경첩둘레관성_g_mm2=round(float(I)), 무게중심둘레_회전반지름_mm=round(float(np.sqrt(I/m-x*x)), 2))
    return R
if __name__ == '__main__':
    r = run(sys.argv[1]); [print(k, v) for k, v in r.items()]
    if len(sys.argv) > 2: pathlib.Path(sys.argv[2]).write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), src=pathlib.Path(sys.argv[1]).name+' G-code', 조종면=r), ensure_ascii=False, indent=1), encoding='utf8')
