"""c45_crack 로그의 자세한 자리 요약. python c45_top.py 이름…"""
import sys, json
for n in sys.argv[1:]:
    for l in open(f'out/c45k_x_{n}.log', encoding='utf8', errors='replace'):
        if l.startswith('::'):
            r = json.loads(l[3:]); print(n, r['case'], 'h', r['h'], '| 평균', r['pla2'], r['pla2_at'], '칸', r['pla_cell'], r['pla_at'], '| 당김 평균', r.get('pull2'), r.get('pull2_at'), '누름 MPa', r.get('push2_MPa'), '| 층', r['layer2'], r['layer_cell'], '| 인서트', r['insert'], '| 돌림', r['rot_deg'], '| 자리', r.get('top', [])[:4])
