"""12-25 부품마다 실제 G-code 의 벽 줄 수·위아래 겹 수를 셈 (해석 입력과 견주려고). python tools/shell_audit.py <3mf 폴더> [무늬] -> 표 (json 한 줄씩)
벽 줄 = 층마다 (겉벽+안벽 압출)/겉벽 압출 의 가운데 값, 아래 겹 = 처음으로 성긴 채움이 나오기 전 층 수. 수정자 (부분 보강) 는 따로 적음."""
import sys, zipfile, re, json, pathlib, collections, numpy as np, xml.etree.ElementTree as ET
KEY = ('wall_loops', 'top_shell_layers', 'bottom_shell_layers', 'sparse_infill_density', 'layer_height', 'top_shell_thickness', 'bottom_shell_thickness')
for f in sorted(pathlib.Path(sys.argv[1]).glob(sys.argv[2] if len(sys.argv) > 2 else '*.3mf')):
    z = zipfile.ZipFile(f); pj = json.loads(z.read('Metadata/project_settings.config')); base = {k: (pj.get(k)[0] if isinstance(pj.get(k), list) else pj.get(k)) for k in KEY}; r = ET.fromstring(z.read('Metadata/model_settings.config')); OB = {}
    for o in r.findall('object'):
        md_ = lambda e: {q.get('key'): q.get('value') for q in e.findall('metadata')}; m = md_(o); mods = collections.Counter(tuple((k, md_(p)[k]) for k in KEY if k in md_(p)) for p in o.findall('part') if p.get('subtype') == 'modifier_part'); OB[o.get('id')] = (m.get('name'), {**base, **{k: m[k] for k in KEY if k in m}}, [dict(a, 개수=n) for a, n in mods.items()])
    ID = {}; ONE = {}
    for p in r.findall('plate'):
        for i in p.findall('model_instance'): q = {a.get('key'): a.get('value') for a in i.findall('metadata')}; ID[q.get('identify_id')] = OB.get(q.get('object_id')); ONE.setdefault(p.find('metadata').get('value'), []).append(q.get('identify_id'))      # 한 개뿐인 판은 G-code 에 물체 표시가 없음
    for n in sorted(x for x in z.namelist() if re.fullmatch(r'Metadata/plate_\d+\.gcode', x)):
        L = collections.defaultdict(lambda: collections.defaultdict(collections.Counter)); zz = 0.; ob = None; ty = ''; one = ONE.get(n[15:-6], []); one = one[0] if len(one) == 1 else None
        for l in z.read(n).decode('utf8', 'replace').splitlines():
            if l[:1] == ';':
                if l.startswith('; Z_HEIGHT:'): zz = float(l.split(':')[1])
                elif l.startswith('; FEATURE:'): ty = l[10:].strip()
                elif 'start printing object' in l: ob = re.findall(r'\d+', l)[0]
                elif 'stop printing object' in l: ob = None
            elif (ob or one) and l[:3] in ('G1 ', 'G2 ', 'G3 '):
                q = re.search(r' E(\d*\.?\d+)', l.split(';')[0])
                if q: L[ob or one][zz][ty] += float(q[1])
        for o, D in L.items():
            zs = sorted(D); w = [(D[h]['Outer wall']+D[h]['Inner wall']+D[h]['Overhang wall'])/max(D[h]['Outer wall']+D[h]['Overhang wall'], 1e-9) for h in zs[5:-5]] or [0]; fs = next((i for i, h in enumerate(zs) if D[h]['Sparse infill'] > .02*sum(D[h].values())), len(zs)); nm = ID.get(o) or ('?', {}, [])
            print(json.dumps(dict(파일=f.name, 판=n[15:-6], 부품=nm[0], 설정=nm[1], 수정자=nm[2], 잰_벽줄=round(float(np.median(w)), 2), 잰_아래겹=fs, 층=len(zs)), ensure_ascii=False), flush=True)
