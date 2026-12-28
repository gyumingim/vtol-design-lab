"""out/c45k_*.json 을 한 줄씩 보여 줌. python c45_sum.py 이름 ..."""
import sys, json, pathlib
for n in sys.argv[1:]:
    f = pathlib.Path(f'out/c45k_{n}.json'); rows = json.load(open(f, encoding='utf8'))['rows'] if f.exists() else [json.loads(l[3:]) for l in open(f'out/c45k_x_{n}.log', encoding='utf8', errors='replace') if l.startswith('::')]
    for r in rows: print(n, r['case'], 'h', r['h'], r['state'], r['cheek'], '| PLA 칸', r['pla_cell'], r['pla_at'], '평균', r['pla2'], r['pla2_at'], '| 층', r['layer2'], r['layer_cell'], '| 인서트', r['insert'], '| 돌림', r['rot_deg'], '관', r['tube_x_MPa'], '| 핀', [(q['M_Nm'], q['V'], q['wall_N']) for q in r.get('pins', [])], r.get('plate_pin_N'), '| 풀', r.get('soft_tube'), r.get('soft_cheek'), 'g', r.get('g'), [t[0] for t in r.get('top', [])[:4]])
