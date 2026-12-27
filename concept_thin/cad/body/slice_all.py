"""부품 -> STL + 3mf (슬라이스까지). python slice_all.py [판 이름 일부] -> 3mf/ stl/ out/slice.json"""
from slicer import *; import trimesh; P_ = json.load(open(HERE/'params.json', encoding='utf8'))
XU, XD = np.array([[0, 1, 0, 0], [0, 0, 1, 0], [1, 0, 0, 0]], float), np.array([[0, -1, 0, 0], [0, 0, 1, 0], [-1, 0, 0, 0]], float)      # +x / -x 를 위로
SOL = dict(sparse_infill_density='100%', sparse_infill_pattern='zig-zag')
ZU = np.eye(4)[:3]; ZD = np.array([[1, 0, 0, 0], [0, -1, 0, 0], [0, 0, -1, 0]], float); _t = np.radians(LAY['packing'][2]['tilt']); TR = np.array([[np.cos(_t), 0, np.sin(_t), 0], [0, 1, 0, 0], [-np.sin(_t), 0, np.cos(_t), 0]]); assert LAY['packing'][2]['k'] == 'tray'
POSE = dict(B0=XD, B4=XU, B5=TR, B1=XU, B2=XU, B3=XU, CF=XU, CR=XU, HB=XU, HA=XU, E1=ZD, E2=ZD, E3=ZD, E4=ZD, E5=ZD, E6=XU, E7=ZD)
SH = dict(wall_loops='2', brim_width='5', xy_hole_compensation='0', **SOL)      # 껍질: CAD 두께가 곧 줄 수. 구멍 보정을 끄지 않으면 벽이 0.1 얇아짐
SET = dict(B0=dict(SH, wall_loops='3'), B4=dict(wall_loops='4', brim_width='4', top_shell_layers='8', bottom_shell_layers='8', sparse_infill_density='40%', sparse_infill_pattern='gyroid'), B5=dict(wall_loops='3', brim_width='0', **SOL), B1=SH, B2=SH, B3=dict(SH, wall_loops='3'), CF=SH, CR=SH, HB=SH, HA=SH, **{f'E{i}': dict(wall_loops='3', brim_width='3', **SOL) for i in range(1, 8)})
PLATES = {'1_코': ['B0', 'B4'], '2_몸통앞': ['B1'], '3_몸통뒤': ['B2'], '4_등줄기끝_뚜껑': ['B3', 'HB', 'HA'], '5_앞덮개': ['CF'], '6_뒤덮개': ['CR'], '7_속받침': ['B5', 'E1', 'E2', 'E3', 'E4', 'E5', 'E6', 'E7']}
_y = np.array([[1, 0, 0, 0], [0, 0, -1, 0], [0, 1, 0, 0]], float)      # y 를 위로
POSE.update(B7F=_y, B7R=_y, B8F=_y, B8R=_y, B10=ZU, B11=ZU); H4 = dict(wall_loops='4', brim_width='3'); FOAM = dict(wall_loops='0', sparse_infill_density=f"{P_['legs']['foot']['foam_pct']}%", sparse_infill_pattern='gyroid', top_shell_layers='0', bottom_shell_layers='0')
SET.update(B7F=dict(wall_loops='1', brim_width='6', sparse_infill_density='5%', sparse_infill_pattern='gyroid'), B8F=dict(H4, sparse_infill_density='40%', sparse_infill_pattern='gyroid'), B9F=dict(wall_loops='6', brim_width='3', **SOL), B10=dict(wall_loops='4', brim_width='4', **SOL), B11=dict(wall_loops='4', brim_width='3', **SOL)); [SET.update({k[:-1]+'R': SET[k]}) for k in ('B7F', 'B8F', 'B9F')]; SET['B8R'] = dict(H4, sparse_infill_density='50%', sparse_infill_pattern='gyroid'); POSE['B8R'] = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, -1, 0, 0]], float)      # 뒤 블록은 바깥 면을 바닥에
PLATES.update({'8_안장': ['B7F', 'B7R'], '9_꺾쇠': ['B9F', 'B9F_L', 'B9R', 'B9R_L'], '10_블록': ['B8F', 'B8F_L', 'B8R', 'B8R_L'], '11_발_마개': [f'{k}{j}' for k in ('B10', 'B11') for j in ('', '_2', '_3', '_4')]})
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
        soft = dict(sparse_infill_density='30%', sparse_infill_pattern='gyroid'); o = [('살 가장자리 무른 단', both(union([box((x+u*27-7, y-6, z+3), (x+u*27+7, y+6, z+13)) for u in (1, -1)])), soft)]      # 꽉 찬 살과 5 % 속 사이에 30 % 속을 2 mm 둠 (가장 세게 당기는 네 자리만, 무게 때문에)
        o += [('볼트 자리 살', both(box((x-43, y-4, z-25), (x+43, y+4, z+30))), SOL), ('볼트 둘레', both(union([cyl((v, y, z-25), (v, y, z+30), 12.5) for v in LG.bolts(i)])), SOL), ('관 둘레 양끝', both(box((x-14, 90, z-25), (x+14, 99, z+30))), SOL)]
    if b[:3] == 'B10': import legparts as LG; o = [('찌그러지는 자리', LG.foam(), FOAM), ('핀 자리', LG.boss(), dict(wall_loops='4', **SOL))]
    if b == 'B8F': o = [('기둥과 띠 사이 살', union([box((36, 0, 0), (52, 99, 99)), box((88, 0, 0), (104, 99, 99))]), SOL)]
    if b == 'B8R': o = [('뒤 나사 자리 살', box((326, 0, 0), (360, 99, 99)), SOL), ('앞 나사 자리 살', box((260, 0, 0), (282, 99, 99)), SOL)]
    r = []
    for a, m, c in o: q = posed(n, m).to_mesh(); r.append((a, q.vert_properties[:, :3].astype(float), q.tri_verts, c))
    return r
def pose(n): return load(n).transform(POSE[n])
def one(n):
    q = posed(n).to_mesh(); V, T = q.vert_properties[:, :3].astype(float), q.tri_verts; t = trimesh.Trimesh(V-np.array([*(V.min(0)+V.max(0))[:2]/2, V.min(0)[2]]), T, process=False); (HERE/'stl').mkdir(exist_ok=True); t.export(HERE/f'stl/{n}.stl'); return n, V, T, SET[n.split('_')[0]], mods(n)
if __name__ == '__main__':
    (HERE/'stl').mkdir(exist_ok=True)
    f = OUT/'slice.json'; J = json.load(open(f, encoding='utf8')) if f.exists() else {}; pat = sys.argv[1] if len(sys.argv) > 1 else ''
    for t, names in PLATES.items():      # 이름 일부 여럿은 | 로
        if any(a in t for a in pat.split("|")): J[t] = slice_plate(t, [one(n) for n in names], HERE/f'3mf/{t}.3mf'); print(t, J[t], flush=True); f.write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding='utf8')
