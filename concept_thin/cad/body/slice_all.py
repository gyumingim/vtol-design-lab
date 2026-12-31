"""부품 -> STL + 3mf (슬라이스까지). python slice_all.py [판 이름 앞부분] -> 3mf/ stl/ out/slice.json"""
from slicer import *; import trimesh; P_ = json.load(open(HERE/'params.json', encoding='utf8'))
XU, XD = np.array([[0, 1, 0, 0], [0, 0, 1, 0], [1, 0, 0, 0]], float), np.array([[0, -1, 0, 0], [0, 0, 1, 0], [-1, 0, 0, 0]], float)      # +x / -x 를 위로
SOL = dict(sparse_infill_density='100%', sparse_infill_pattern='zig-zag')
ZU = np.eye(4)[:3]; ZD = np.array([[1, 0, 0, 0], [0, -1, 0, 0], [0, 0, -1, 0]], float); _t = np.radians(LAY['packing'][2]['tilt']); TR = np.array([[np.cos(_t), 0, np.sin(_t), 0], [0, 1, 0, 0], [-np.sin(_t), 0, np.cos(_t), 0]]); assert LAY['packing'][2]['k'] == 'tray'
POSE = dict(B0=XD, B4=XU, B5=TR, B1=XU, B2=XU, B3=XU, CF=XU, CR=XU, HB=XU, HA=XU, E1=ZD, E2=ZD, E3=ZD, E4=ZD, E5=ZD, E6=XU, E7=ZD, E8=ZD, E9=ZD)
SH = dict(wall_loops='2', brim_width='5', xy_hole_compensation='0', **SOL)      # 껍질: CAD 두께가 곧 줄 수. 구멍 보정을 끄지 않으면 벽이 0.1 얇아짐
SET = dict(B0=dict(SH, wall_loops='3'), B4=dict(wall_loops='4', brim_width='4', top_shell_layers='8', bottom_shell_layers='8', sparse_infill_density='40%', sparse_infill_pattern='gyroid'), B5=dict(wall_loops='3', brim_width='0', **SOL), B1=SH, B2=SH, B3=dict(SH, wall_loops='3'), CF=SH, CR=SH, HB=SH, HA=SH, **{f'E{i}': dict(wall_loops='3', brim_width='3', **SOL) for i in range(1, 10)})
PLATES = {'1_코': ['B0', 'B4'], '2_몸통앞': ['B1'], '3_몸통뒤': ['B2'], '4_등줄기끝_뚜껑': ['B3', 'HB', 'HA'], '5_앞덮개': ['CF'], '6_뒤덮개': ['CR'], '7_속받침': ['B5', 'E1', 'E2', 'E3', 'E4', 'E5', 'E6', 'E7'], '10_받침_둘': ['E8', 'E9'], '12_속받침_새': ['B5', 'E2', 'E4', 'E5', 'E6', 'E7']}
_y = np.array([[1, 0, 0, 0], [0, 0, -1, 0], [0, 1, 0, 0]], float)      # y 를 위로
POSE.update(B7F=_y, B7R=_y, B10=ZU, B11=ZU); H4 = dict(wall_loops='4', brim_width='3'); FOAM = dict(wall_loops='0', sparse_infill_density=f"{P_['legs']['foot']['foam_pct']}%", sparse_infill_pattern='gyroid', top_shell_layers='0', bottom_shell_layers='0')
SET.update(B7F=dict(wall_loops='1', brim_width='6', sparse_infill_density='5%', sparse_infill_pattern='gyroid'), B9F=dict(wall_loops='6', brim_width='3', **SOL), B10=dict(wall_loops='4', brim_width='4', **SOL), B11=dict(wall_loops='4', brim_width='3', **SOL)); [SET.update({k[:-1]+'R': SET[k]}) for k in ('B7F', 'B9F')]
PLATES.update({'8_안장': ['B7F', 'B7R'], '9_꺾쇠': ['B9F', 'B9F_L', 'B9R', 'B9R_L'], '11_발_마개': [f'{k}{j}' for k in ('B10', 'B11') for j in ('', '_2', '_3', '_4')]})
def T44(m): return np.vstack([m, [0, 0, 0, 1]])
def posem(n):
    if n[:2] == 'B9': import legparts as LG; return np.linalg.inv(T44(LG.frame(0 if n[2] == 'F' else 1)[0]))[:3]
    return POSE[n]
def posed(n, m=None):      # 인쇄 자세. _L = 왼쪽 (거울), _2.. = 같은 것 하나 더
    b = n.split('_')[0]; q = (m or load(b)).transform(posem(b)); return q.mirror((1, 0, 0)) if n.endswith('_L') else q
def mods(n):
    b = n.split('_')[0]; o = []
    if b[:2] == 'B7':
        import legparts as LG; i = 0 if b[2] == 'F' else 1; x = LG.H['bar_x'][i]; y = LG.YB; z = LG.H['bar_z'][i]
        SD = P_['legs']['saddle']; bx = lambda v: both(box((v[0], v[2], v[4]), (v[1], v[3], v[5])))
        if 'band' in SD:
            q_ = load(b); y0, xa, xc, y1, xd, xe = SD['band'][b[2]]; ply = CrossSection([np.array([(xa, y0), (xc, y0), (xe, y1), (xd, y1)], float)]); tr = Manifold.extrude(ply, 60.).translate((0, 0, z+7)); bd = both(q_-q_.translate((0, 0, -SD['band']['t'])))^both(tr)
            if 'low_'+b[2] in SD['band']:      # 아랫면 띠
                y0, xa, xc, y1, xd, xe = SD['band']['low_'+b[2]]; tl = Manifold.extrude(CrossSection([np.array([(xa, y0), (xc, y0), (xe, y1), (xd, y1)], float)]), 60.).translate((0, 0, z-63)); bd = bd+(both(q_-q_.translate((0, 0, SD['band']['t'])))^both(tl))
        o = ([('윗면 띠', bd, SOL)] if 'band' in SD else [])+[(f'꽉 찬 살 {k}', bx(v), SOL) for k, v in enumerate(SD['solid'][b[2]])]+[('볼트 자리 살', both(box((min(LG.bolts(i))-14, y-4.5, z-25), (max(LG.bolts(i))+14, y+4.5, z+30))), SOL), ('볼트 둘레', both(union([cyl(LG.bax(v, -40), LG.bax(v, 15), 13.) for v in LG.bolts(i)])), SOL), ('관 둘레 양끝', both(box((x-14, 90, z-25), (x+14, 99, z+30))), SOL)]
    if b == 'B4' and P_['nose'].get('solid_x'): o = [('앞쪽 꽉 찬 살', box((-60, -40, 40), (P_['nose']['solid_x'], 40, 100)), SOL)]      # 앞판부터 앞 나사 뒤까지. 나머지는 자이로이드 40 %
    if b[:3] == 'B10': import legparts as LG; o = [('찌그러지는 자리', LG.foam(), FOAM), ('핀 자리', LG.boss(), dict(wall_loops='4', **SOL))]
    r = []
    for a, m, c in o: q = posed(n, m).to_mesh(); r.append((a, q.vert_properties[:, :3].astype(float), q.tri_verts, c))
    return r
def pose(n): return load(n).transform(POSE[n])
def one(n):
    q = posed(n).to_mesh(); V, T = q.vert_properties[:, :3].astype(float), q.tri_verts; t = trimesh.Trimesh(V-np.array([*(V.min(0)+V.max(0))[:2]/2, V.min(0)[2]]), T, process=False); (HERE/'stl').mkdir(exist_ok=True); t.export(HERE/f'stl/{n}.stl'); return n, V, T, SET[n.split('_')[0]], mods(n)
if __name__ == '__main__':
    (HERE/'stl').mkdir(exist_ok=True)
    f = OUT/'slice.json'; J = json.load(open(f, encoding='utf8')) if f.exists() else {}; pat = sys.argv[1] if len(sys.argv) > 1 else ''
    for t, names in PLATES.items():      # 이름 앞부분, 여럿은 | 로 ('2_' 가 12_ 까지 집던 것 고침)
        if any(t.startswith(a) for a in pat.split('|')): J[t] = slice_plate(t, [one(n) for n in names], HERE/f'3mf/{t}.3mf'); print(t, J[t], flush=True); f.write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding='utf8')
