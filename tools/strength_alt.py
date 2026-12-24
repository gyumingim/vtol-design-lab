"""풀어 둔 결과 (fea_body.json, fea_local.json) 를 약한 재료 값으로도 읽음: python tools/strength_alt.py -> results_2m/strength_alt.json
선형 해석이라 응력은 재료 강도와 상관없음 -> 안전율 = 강도 / 응력 을 다시 나눔. 목표 (1.5 / 접착 2) 의 기준은 지금처럼 층 사이 20, 접착 5 MPa. 아래 값은 나쁜 경우를 숨기지 않으려고 따로 적음.
층 사이 11.5 MPa = 문헌에서 가장 낮은 세워 뽑은 PLA 시편 평균 (wip/aero-study study/lit 의 R21), 접착 3.5 MPa = 아세톤으로 닦기만 한 PLA 에 붙인 에폭시 (R26). PETG 부품은 뺌."""
import json, sys, datetime
import fea_core as C
Z = (20., 11.5); E = (5., 3.5); R = C.ROOT/'results_2m'
B = json.loads((R/'fea_body.json').read_text(encoding='utf8'))['칸 3.0 mm 고침: 카본다리']; L = json.loads((R/'fea_local.json').read_text(encoding='utf8')); rows = []
def kind(c): return '참고 5 km/h 마찰 0.7' if '참고' in c else '비행' if not ('15.6' in c or '한 발' in c) else '착지 15.6 g 마찰 0.4'
def add(part, case, h, q, k):
    lim, alt = Z if k == '층 사이' else E; sf = q['안전율']; rows.append(dict(자리=part, 경우=case, 묶음=kind(case), 칸mm=h, 종류=k, 안전율=sf, 약한값_안전율=round(sf*alt/lim, 2), 어디=q['자리']))
for c, r in B['경우'].items():
    for p, q in r['부위'].items(): add(p, c, 3., q['층 사이'], '층 사이')
    for j in ('이음12_접착', '이음23_접착'):
        for f, q in r.get(j, {}).items():
            if isinstance(q, dict) and '안전율' in q: add(j.replace('_접착', '')+' '+f, c, 3., q, '접착')
for p, cs in B['부분확대'].items():
    for c, hs in cs.items():
        for h, r in hs.items():
            if '층 사이' in r: add(p, c, float(h.split()[1]), r['층 사이'], '층 사이')
            for j in ('이음12_접착', '이음23_접착'):
                for f, q in (r.get(j) or {}).items():
                    if isinstance(q, dict) and '안전율' in q: add(j.replace('_접착', '')+' '+f, c, float(h.split()[1]), q, '접착')
for p, hs in L.items():
    if not isinstance(hs, dict) or '코' == p[0] or '어댑터' in p: continue
    for h, r in hs.items():
        for c, q in (r.get('경우') or {}).items() if isinstance(r, dict) else ():
            if isinstance(q, dict) and '층 사이' in q: add(p, c, float(h.split()[1]), q['층 사이'], '층 사이')
W = {}
for r in rows:      # 자리·묶음마다: 가장 잔 칸으로 푼 값 가운데 가장 낮은 것
    k = (r['종류'], r['묶음'], r['자리']); W.setdefault(k, []).append(r)
out = []
for k, v in W.items(): h = min(x['칸mm'] for x in v); out.append(min((x for x in v if x['칸mm'] == h), key=lambda x: x['안전율']))
out.sort(key=lambda x: (x['종류'], x['묶음'], x['안전율']))
json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻=__doc__, 입력=dict(몸통=[B['made'], B['git']], 재현='fea_geom -> fea_global -> fea_body 3 --var=카본다리 -> fea_local -> strength_alt'), 강도=dict(층사이=Z, 접착=E), 자리마다_가장낮은=out), open(R/'strength_alt.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
for x in out:
    if x['안전율'] < 4: print(x['종류'], '|', x['묶음'], '|', x['자리'], '|', x['경우'], '|', x['칸mm'], '|', x['안전율'], '->', x['약한값_안전율'])
