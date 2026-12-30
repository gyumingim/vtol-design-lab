"""STL + 보강 자리 -> 3mf -> Bambu Studio 명령줄 (창 없음, 프린터로 안 보냄). cad/wingtail/slice_all.py 와 같은 방식, 사용자 프리셋은 읽기만."""
from body_lib import *; import os, zipfile, subprocess, re, datetime, trimesh
sys.path.insert(0, str(CT.parent/'tools')); import gcode_net
BS = pathlib.Path(os.environ.get('BAMBU_DIR', 'C:/Program Files/Bambu Studio')); BBL = BS/'resources/profiles/BBL'; EXE = str(BS/'bambu-studio.exe'); USER = pathlib.Path(os.environ.get('BAMBU_USER') or pathlib.Path(os.environ['APPDATA'])/'BambuStudio/user/3291177364'); EV = dict(os.environ, APPDATA=os.environ['BAMBU_DATA'], LOCALAPPDATA=os.environ['BAMBU_DATA']) if os.environ.get('BAMBU_DATA') else None;      # 노트북에서는 세 환경 변수로 자리를 바꿈
WK = OUT/'slice'; BED = 256.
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
def cli(a): return subprocess.run([EXE, *a], cwd=WK, env=EV, capture_output=True, creationflags=0x08000000 | 0x40)
_pj = None
def project():
    global _pj
    if _pj: return dict(_pj)
    WK.mkdir(parents=True, exist_ok=True); n = 'Bambu Lab P1S 0.4 nozzle'; w = lambda f, d: (WK/f).write_text(json.dumps(d, ensure_ascii=False), encoding='utf-8'); w('m.json', flat(system('machine', n), n, 'machine')); w('p.json', flat(preset('process', '비행기 위아래2'), '비행기 위아래2', 'process'))
    fl = flat(preset('filament', 'PLA 비행기 213'), 'PLA 비행기 213', 'filament'); fl['filament_settings_id'] = [fl['name']]; w('f.json', fl); trimesh.creation.box((20, 20, 2)).export(WK/'b.stl')
    r = cli(['--slice', '0', '--arrange', '1', '--curr-bed-type', 'Textured PEI Plate', '--load-settings', 'm.json;p.json', '--load-filaments', 'f.json', '--export-3mf', 'b.3mf', 'b.stl']); assert (WK/'b.3mf').exists(), (r.stdout+r.stderr)[-600:]
    c = json.loads(zipfile.ZipFile(WK/'b.3mf').read('Metadata/project_settings.config')); c.update(print_settings_id='비행기 위아래2', filament_settings_id=['PLA 비행기 213'], printer_settings_id=n, curr_bed_type='Textured PEI Plate'); _pj = c; return dict(c)
def pack(P, gap=3.):      # 큰 것부터 줄 세우기. P: (폭, 깊이, 브림)
    it = sorted(((i, a, b, 0, br) if a >= b else (i, b, a, 1, br) for i, (a, b, br) in enumerate(P)), key=lambda a: -a[1]*a[2]); rows, cur, x, h = [], [], 0, 0
    for i, a, b, r, br in it:
        a += 2*br+gap; b += 2*br+gap
        if cur and x+a > 250: rows.append((cur, h, x)); cur, x, h = [], 0, 0
        cur.append((i, x+a/2, r)); x += a; h = max(h, b)
    rows.append((cur, h, x)); H = sum(r[1] for r in rows); assert H <= 254, ('판에 안 들어감', H); y = (BED-H)/2; pos = {}
    for c, h, w in rows:
        for i, cx, r in c: pos[i] = (cx+(BED-w)/2, y+h/2, r)
        y += h
    return pos
def slice_plate(title, parts, out3mf=None):
    """parts: [(이름, V, F (바닥 z 0), {설정}, [(보강 이름, V, F, {설정}), ...])]. 뒤에 적은 보강이 앞의 것을 덮음"""
    proj = project(); res, items, cfg, inst = [], [], [], []; C = []
    for n, V, T, c, M in parts: lo, hi = V.min(0), V.max(0); o = np.array([(lo[0]+hi[0])/2, (lo[1]+hi[1])/2, lo[2]]); C.append((n, V-o, T, c, [(a, v-o, t, s) for a, v, t, s in M]))
    pos = pack([(*np.ptp(V, axis=0)[:2], float(c.get('brim_width', 9))) for n, V, T, c, M in C]); mesh = lambda q, V, F: f'<object id="{q}" type="model"><mesh><vertices>'+''.join(f'<vertex x="{a:.5f}" y="{b:.5f}" z="{c:.5f}"/>' for a, b, c in V)+'</vertices><triangles>'+''.join(f'<triangle v1="{a}" v2="{b}" v3="{c}"/>' for a, b, c in F)+'</triangles></mesh></object>'
    for k, (n, V, T, c, M) in enumerate(C, 1):
        cx, cy, r = pos[k-1]; mid, oid = 100*k-99, 100*k; res.append(mesh(mid, V, T)+''.join(mesh(mid+1+i, v, f) for i, (_, v, f, _) in enumerate(M))+f'<object id="{oid}" type="model"><components>'+''.join(f'<component objectid="{mid+i}" transform="1 0 0 0 1 0 0 0 1 0 0 0"/>' for i in range(len(M)+1))+'</components></object>')
        items.append(f'<item objectid="{oid}" transform="{"0 1 0 -1 0 0" if r else "1 0 0 0 1 0"} 0 0 1 {cx:.4f} {cy:.4f} 0" printable="1"/>'); I = '<metadata key="matrix" value="1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1"/>'; kv = lambda d: ''.join(f'<metadata key="{a}" value="{b}"/>' for a, b in d.items())
        cfg.append(f'<object id="{oid}"><metadata key="name" value="{n}"/><metadata key="extruder" value="1"/>{kv(c)}<part id="{mid}" subtype="normal_part"><metadata key="name" value="{n}"/>{I}</part>'+''.join(f'<part id="{mid+1+i}" subtype="modifier_part"><metadata key="name" value="{a}"/>{I}{kv(g)}</part>' for i, (a, _, _, g) in enumerate(M))+'</object>')
        inst.append(f'<model_instance><metadata key="object_id" value="{oid}"/><metadata key="instance_id" value="0"/><metadata key="identify_id" value="{100+k}"/></model_instance>')
    with zipfile.ZipFile(WK/f'{title}.in.3mf', 'w', zipfile.ZIP_DEFLATED) as z:
        z.writestr('[Content_Types].xml', '<?xml version="1.0" encoding="UTF-8"?><Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="model" ContentType="application/vnd.ms-package.3dmanufacturing-3dmodel+xml"/></Types>')
        z.writestr('_rels/.rels', '<?xml version="1.0" encoding="UTF-8"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Target="/3D/3dmodel.model" Id="rel-1" Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/></Relationships>')
        z.writestr('3D/3dmodel.model', '<?xml version="1.0" encoding="UTF-8"?><model unit="millimeter" xml:lang="en-US" xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02" xmlns:BambuStudio="http://schemas.bambulab.com/package/2021"><metadata name="Application">BambuStudio-02.05.00.66</metadata><metadata name="BambuStudio:3mfVersion">1</metadata><resources>'+''.join(res)+'</resources><build>'+''.join(items)+'</build></model>')
        z.writestr('Metadata/project_settings.config', json.dumps(proj, ensure_ascii=False, indent=1)); z.writestr('Metadata/model_settings.config', '<?xml version="1.0" encoding="UTF-8"?><config>'+''.join(cfg)+f'<plate><metadata key="plater_id" value="1"/><metadata key="plater_name" value="{title}"/><metadata key="locked" value="false"/>'+''.join(inst)+'</plate></config>')
    o = WK/f'{title}.3mf'; o.unlink(missing_ok=True); r = cli(['--slice', '0', '--arrange', '0', '--orient', '0', '--export-3mf', o.name, f'{title}.in.3mf']); log = (r.stdout+r.stderr).decode('utf8', 'replace')
    if not o.exists(): return dict(ok=False, log=log[-700:])
    s = zipfile.ZipFile(o).read('Metadata/slice_info.config').decode(); g = gcode_net.run(o)[0]; sec = int(re.search(r'key="prediction" value="(\d+)"', s).group(1))
    if out3mf: pathlib.Path(out3mf).parent.mkdir(exist_ok=True); pathlib.Path(out3mf).write_bytes(o.read_bytes())
    return dict(ok=True, made=datetime.datetime.now().isoformat(timespec='seconds'), plate_g=g['weight'], net_g=g['net'], h=round(sec/3600, 2), warn=re.findall(r'<warning [^>]*msg="([^"]*)"', s), parts={k: v['g'] for k, v in g['parts'].items()}, z_c={k: v['c'] for k, v in g['parts'].items()})
