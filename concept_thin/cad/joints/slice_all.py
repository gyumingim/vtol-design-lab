"""out/*.pkl 의 부품 -> 3mf 판 -> Bambu Studio CLI (창 없음, 프린터로 안 보냄) -> 3mf/, out/slice.json. python slice_all.py [판 이름 일부]
방식은 cad/wingtail/slice_all.py 와 같음. 판마다 따로 돌릴 수 있음."""
import sys, os, json, zipfile, pathlib, subprocess, re, pickle, datetime, ctypes, numpy as np, trimesh, manifold3d as m3
ctypes.windll.kernel32.SetProcessAffinityMask(ctypes.c_void_p(-1), ctypes.c_size_t(0x4000)); ctypes.windll.kernel32.SetPriorityClass(ctypes.c_void_p(-1), 0x40)      # 자식 (슬라이서) 도 코어 15, 가장 낮은 우선순위 (사용자 컴퓨터가 끊기지 않게)
HERE = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parents[2]/'tools')); import gcode_net
BBL = pathlib.Path('C:/Program Files/Bambu Studio/resources/profiles/BBL'); EXE = 'C:/Program Files/Bambu Studio/bambu-studio.exe'; USER = pathlib.Path(os.environ['APPDATA'])/'BambuStudio/user/3291177364'; WK = HERE/'out/slice'; BED, STRIDE = 256., 256*1.2
def merge(base, top):
    out = dict(base)
    for k, v in top.items():
        if isinstance(v, list) and 'nil' in v: b = base.get(k, v); b = b if isinstance(b, list) else [b]; v = [b[min(i, len(b)-1)] if x == 'nil' else x for i, x in enumerate(v)]
        out[k] = v
    return out
def system(kind, name):
    d = json.load(open(BBL/kind/f'{name}.json', encoding='utf-8')); b = system(kind, d['inherits']) if d.get('inherits') else {}
    for i in d.get('include', []): b = merge(b, system(kind, i))
    return merge(b, d)
def preset(kind, f): d = json.load(open(USER/kind/f'{f}.json', encoding='utf-8')); return merge(system(kind, d['inherits']), d)
def flat(d, name, typ):
    d = dict(d); d.update(name=name, type=typ); d['from'] = 'system'; [d.pop(k, None) for k in ('include', 'instantiation', 'setting_id', 'inherits')]; return d
def cli(a): return subprocess.run([EXE, *a], cwd=WK, capture_output=True, creationflags=0x08000000 | 0x40)
def project():
    n = 'Bambu Lab P1S 0.4 nozzle'; (WK/'m.json').write_text(json.dumps(flat(system('machine', n), n, 'machine'), ensure_ascii=False), encoding='utf-8'); (WK/'p.json').write_text(json.dumps(flat(preset('process', '비행기 위아래2'), '비행기 위아래2', 'process'), ensure_ascii=False), encoding='utf-8')
    fl = flat(preset('filament', 'PLA 비행기 213'), 'PLA 비행기 213', 'filament'); fl['filament_settings_id'] = [fl['name']]; (WK/'f.json').write_text(json.dumps(fl, ensure_ascii=False), encoding='utf-8'); trimesh.creation.box((20, 20, 2)).export(WK/'b.stl')
    r = cli(['--slice', '0', '--arrange', '1', '--curr-bed-type', 'Textured PEI Plate', '--load-settings', 'm.json;p.json', '--load-filaments', 'f.json', '--export-3mf', 'b.3mf', 'b.stl']); assert (WK/'b.3mf').exists(), (r.stdout+r.stderr)[-600:]
    c = json.loads(zipfile.ZipFile(WK/'b.3mf').read('Metadata/project_settings.config')); c.update(print_settings_id='비행기 위아래2', filament_settings_id=['PLA 비행기 213'], printer_settings_id=n, curr_bed_type='Textured PEI Plate'); return c
SOL = dict(sparse_infill_density='100%', sparse_infill_pattern='zig-zag'); MC = dict(sparse=dict(sparse_infill_density='5%'), wall2=dict(wall_loops='2'), wall3=dict(wall_loops='3'), wall4=dict(wall_loops='4'), mid=dict(sparse_infill_density='12%'), dense=dict(sparse_infill_density='25%'), half=dict(sparse_infill_density='50%'), ring=dict(sparse_infill_density='100%', sparse_infill_pattern='concentric'), solid=SOL)
K = lambda w, i, b, **k: dict(wall_loops=str(w), sparse_infill_density=f'{i}%', brim_width=str(b), **k); FULL = dict(wall_loops='3', brim_width='3', **SOL)
PLATES = {'C1_날개뿌리': [(n, K(2, 4, 4)) for n in ('C1F_R', 'C1F_L', 'C1A_R', 'C1A_L')], 'C2_안쪽날개_오른': [('C2_R', K(2, 4, 4))], 'C2_안쪽날개_왼': [('C2_L', K(2, 4, 4))], 'C3_허브안쪽_오른': [('C3I_R', K(2, 5, 4))], 'C3_허브바깥_오른': [('C3O_R', K(2, 5, 4))], 'C3_허브안쪽_왼': [('C3I_L', K(2, 5, 4))], 'C3_허브바깥_왼': [('C3O_L', K(2, 5, 4))],
    'C45_C7_받침': [('C45_R', K(2, 15, 3)), ('C45_L', K(2, 15, 3)), ('C7_plug', FULL), ('C7_plug', FULL), ('SPAR_PLUG', FULL), ('SPAR_PLUG', FULL), ('SPAR_PLUG12', FULL), ('SPAR_PLUG12', FULL)]+[('C8_cap', FULL)]*4, 'C6_V블록': [(n, K(1, 3, 4, sparse_infill_anchor_max='8')) for n in ('C6_R', 'C6_L')], '틀_붐구멍': [('JIG_slot', K(3, 25, 3)), ('JIG_oval', K(3, 25, 3)), ('JIG_ovalgo', FULL)], '틀_꼬리관구멍': [('JIG_pin', K(3, 25, 3)), ('JIG_bush', FULL), ('JIG_bush', FULL), ('JIG_bush8', FULL), ('JIG_bush8', FULL), ('JIG_plug', FULL), ('JIG_gauge', FULL)]}
def pack(P):      # 큰 것부터 줄 세우기 (P1S 앞왼쪽 18x28 못 쓰는 자리는 가운데 정렬로 피함)
    it = sorted(((i, *( (m.extents[1], m.extents[0], 1) if m.extents[0] < m.extents[1] else (m.extents[0], m.extents[1], 0)), float(c.get('brim_width', 9))) for i, (n, m, c) in enumerate(P)), key=lambda a: -a[1]*a[2]); rows, cur, x, h = [], [], 0, 0
    for i, a, b, r, br in it:
        a += 2*br+5; b += 2*br+4
        if cur and x+a > 250: rows.append((cur, h, x)); cur, x, h = [], 0, 0
        cur.append((i, x+a/2, r)); x += a; h = max(h, b)
    rows.append((cur, h, x)); H = sum(r[1] for r in rows); assert H <= 254, H; y = (BED-H)/2; pos = {}
    for c, h, w in rows:
        for i, cx, r in c: pos[i] = (cx+(BED-w)/2, y+h/2, r)
        y += h
    return pos
def mm(v, f): return m3.Manifold(m3.Mesh(np.asarray(v, np.float32), np.asarray(f, np.uint32)))
def build(names, D, proj, out, title):
    res, items, cfg, inst = [], [], [], []; P = [(n, trimesh.load(HERE/f'stl/{n}.stl'), c) for n, c in names]; pos = pack(P)
    mesh = lambda q, V, F: f'<object id="{q}" type="model"><mesh><vertices>'+''.join(f'<vertex x="{a:.5f}" y="{b:.5f}" z="{c:.5f}"/>' for a, b, c in V)+'</vertices><triangles>'+''.join(f'<triangle v1="{a}" v2="{b}" v3="{c}"/>' for a, b, c in F)+'</triangles></mesh></object>'
    for k, (n, t, c) in enumerate(P, 1):
        cx, cy, r = pos[k-1]; mid, oid = 100*k-99, 100*k; M = []; bx = m3.Manifold.cube((*(t.extents[:2]+4), t.extents[2]+.6), False).translate((-t.extents[0]/2-2, -t.extents[1]/2-2, -.3))
        for mn, v, f, mc in D['mods'].get(n, []):
            q = (mm(v, f)^bx).to_mesh(); M.append((mn, q.vert_properties[:, :3], q.tri_verts, MC[mc]))
        res.append(mesh(mid, t.vertices, t.faces)+''.join(mesh(mid+1+i, v, f) for i, (_, v, f, _) in enumerate(M))+f'<object id="{oid}" type="model"><components>'+''.join(f'<component objectid="{mid+i}" transform="1 0 0 0 1 0 0 0 1 0 0 0"/>' for i in range(len(M)+1))+'</components></object>')
        items.append(f'<item objectid="{oid}" transform="{"0 1 0 -1 0 0" if r else "1 0 0 0 1 0"} 0 0 1 {cx:.4f} {cy:.4f} 0" printable="1"/>'); I = '<metadata key="matrix" value="1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1"/>'; kv = lambda d: ''.join(f'<metadata key="{a}" value="{b}"/>' for a, b in d.items())
        cfg.append(f'<object id="{oid}"><metadata key="name" value="{n}"/><metadata key="extruder" value="1"/>{kv(c)}<part id="{mid}" subtype="normal_part"><metadata key="name" value="{n}"/>{I}</part>'+''.join(f'<part id="{mid+1+i}" subtype="modifier_part"><metadata key="name" value="{a}"/>{I}{kv(g)}</part>' for i, (a, _, _, g) in enumerate(M))+'</object>')
        inst.append(f'<model_instance><metadata key="object_id" value="{oid}"/><metadata key="instance_id" value="0"/><metadata key="identify_id" value="{100+k}"/></model_instance>')
    with zipfile.ZipFile(out, 'w', zipfile.ZIP_DEFLATED) as z:
        z.writestr('[Content_Types].xml', '<?xml version="1.0" encoding="UTF-8"?><Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="model" ContentType="application/vnd.ms-package.3dmanufacturing-3dmodel+xml"/></Types>')
        z.writestr('_rels/.rels', '<?xml version="1.0" encoding="UTF-8"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Target="/3D/3dmodel.model" Id="rel-1" Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/></Relationships>')
        z.writestr('3D/3dmodel.model', '<?xml version="1.0" encoding="UTF-8"?><model unit="millimeter" xml:lang="en-US" xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02" xmlns:BambuStudio="http://schemas.bambulab.com/package/2021"><metadata name="Application">BambuStudio-02.05.00.66</metadata><metadata name="BambuStudio:3mfVersion">1</metadata><resources>'+''.join(res)+'</resources><build>'+''.join(items)+'</build></model>')
        z.writestr('Metadata/project_settings.config', json.dumps(proj, ensure_ascii=False, indent=1)); z.writestr('Metadata/model_settings.config', '<?xml version="1.0" encoding="UTF-8"?><config>'+''.join(cfg)+f'<plate><metadata key="plater_id" value="1"/><metadata key="plater_name" value="{title}"/><metadata key="locked" value="false"/>'+''.join(inst)+'</plate></config>')
OUT = 'slice.json'
def main():
    pat = sys.argv[1] if len(sys.argv) > 1 else ''; WK.mkdir(parents=True, exist_ok=True); (HERE/'3mf').mkdir(exist_ok=True); D = dict(mods={f.stem: pickle.load(open(f, 'rb')).get('mods', []) for f in [*(HERE/'out').glob('C*.pkl'), *(HERE/'out').glob('JIG_*.pkl'), *(HERE/'out').glob('SPAR_*.pkl')] if any(pat in t and f.stem in [n for n, _ in q] for t, q in PLATES.items())}); proj = project(); f = HERE/'out'/OUT; J = json.load(open(f, encoding='utf8')) if f.exists() else {}
    for t, names in PLATES.items():
        if pat not in t: continue
        build(names, D, proj, WK/f'{t}.in.3mf', t); o = WK/f'{t}.3mf'; o.unlink(missing_ok=True); r = cli(['--slice', '0', '--arrange', '0', '--orient', '0', '--export-3mf', o.name, f'{t}.in.3mf']); log = (r.stdout+r.stderr).decode('utf8', 'replace')
        if not o.exists(): print(t, '실패', r.returncode, log[-700:]); J[t] = dict(ok=False, log=log[-700:]); continue
        s = zipfile.ZipFile(o).read('Metadata/slice_info.config').decode(); g = gcode_net.run(o)[0]; sec = int(re.search(r'key="prediction" value="(\d+)"', s).group(1)); w = re.findall(r'<warning [^>]*msg="([^"]*)"', s); feat = features(o)
        J[t] = dict(ok=True, made=datetime.datetime.now().isoformat(timespec='seconds'), plate_g=g['weight'], net_g=g['net'], h=round(sec/3600, 2), warn=w, parts={k: v['g'] for k, v in g['parts'].items()}, feature_g=feat); print(t, {k: v for k, v in J[t].items() if k != 'made'}, flush=True); (HERE/f'3mf/{t}.3mf').write_bytes(o.read_bytes()); f.write_text(json.dumps(J, ensure_ascii=False, indent=1), encoding='utf8')
def features(o):
    F = {}; k = ''; 
    for L in zipfile.ZipFile(o).read('Metadata/plate_1.gcode').decode('utf8', 'replace').splitlines():
        if L.startswith('; FEATURE:'): k = L[10:].strip()
        elif L[:2] in ('G1', 'G2', 'G3'):
            m = re.search(r' E([\d.]+)', L); F[k] = F.get(k, 0)+(float(m.group(1)) if m else 0)
    return {a: round(b*2.405*1.26e-3, 1) for a, b in F.items() if b > 30}      # 길이 x 1.75 mm 단면 x 밀도 (대충, 비율 보기용)
if __name__ == '__main__': main()
