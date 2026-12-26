"""slice.json, check.json, meta.json -> README.md"""
import json, pathlib, datetime
H = pathlib.Path(__file__).resolve().parent; J = lambda f: json.load(open(H/f, encoding='utf8')); S, K, M, C = J('out/slice.json'), J('check.json'), J('out/meta.json'), J('params.json'); G = {k: v for p in S.values() for k, v in p['parts'].items()}; Z = {q['name']: q['value'] for q in K['checks'] if q['group'] == 'STL'}
s = lambda *a: sum(G[n+x] for n in a for x in ('_R', '_L')); wing = s('W1', 'W2', 'W3', 'A1', 'A2'); V, D = s('V1', 'V2'), s('D1', 'D2'); hat = s('SERVO_HATCH', 'TAIL_HATCH'); hor = s('HORN_A', 'HORN_T'); pit = G['PITOT_TOP']+G['PITOT_BOT']; BW, BR, BV, BD = 601.1, 22., 174.3, 50.3
rows = [('W1', '날개 안쪽 y 411~645', 'y 411 (뿌리) 면이 바닥', '벽 1 (이음 곁만 4~5, 뿌리 면은 띠 4.1 mm 꽉), 자이로이드 5 %, 브림 9'), ('W2', '날개 가운데 y 645~820', 'y 645 면이 바닥', '같음, 속만 4 %'), ('W3', '날개 끝 y 820~1000', '**날개 끝이 바닥** (에일러론 자리 턱이 공중에 안 뜨게)', '같음'), ('A1', '에일러론 안쪽', '맞댄 면 (y 760) 이 바닥', '브림 6'), ('A2', '에일러론 바깥쪽', '맞댄 면이 바닥', '브림 6'), ('V1', 'V 판 뿌리 쪽', '뿌리 면이 바닥', '속 4 %, 브림 6, 아래 20 mm 만 속 15 %'), ('V2', 'V 판 끝 쪽', '맞댄 면이 바닥', '브림 6'), ('D1', '러더베이터 뿌리 쪽', '맞댄 면이 바닥', '브림 6'), ('D2', '러더베이터 끝 쪽', '맞댄 면이 바닥', '브림 6'), ('SERVO_HATCH', '날개 서보 뚜껑', '바깥 면이 바닥', '꽉 채움, 벽 3'), ('TAIL_HATCH', '꼬리 서보 뚜껑', '바깥 면이 바닥', '꽉 채움, 벽 3'), ('HORN_A', '에일러론 혼', '눕힘', '꽉 채움'), ('HORN_T', '러더베이터 혼', '눕힘', '꽉 채움')]
o = [f"""# 바깥 날개 · 에일러론 · V 꼬리 판 (출력용 CAD)

만든 때 {M['made'][:16].replace('T', ' ')}. 좌표는 `concept_thin` 과 같다. 비틀림 (y 408.75 부터 끝 2도, 앞전이 내려감) 과 V 판 붙임각 -1도를 모양에 넣었다.

**결론: 부품 {len(Z)}개가 모두 닫힌 한 덩어리이고 240 mm 안에 들며, 서포트 없이 슬라이스된다. 스스로 한 검사 {sum(q['ok'] is not None for q in K['checks'])}개 가운데 실패 {len(K['fail'])}개{(' ('+', '.join(K['fail'])+')') if K['fail'] else ''}. 실제로 뽑거나 부러뜨려 본 것은 없다.**

| 무게 (슬라이서, 브림 뺌) | 이번 | 배치표 몫 |
|---|---:|---:|
| 날개 y 411 바깥 + 에일러론, 양쪽 | {wing:.0f} g | {BW:.0f} + 스파 받침 {BR:.0f} |
| V 판 고정판, 양쪽 | {V:.0f} g | {BV:.0f} |
| 러더베이터, 양쪽 | {D:.0f} g | {BD:.0f} |
| 서보 뚜껑 4 + 혼 4 | {hat+hor:.0f} g | 따로 없음 (혼 4 g 만) |
| **합** | **{wing+V+D+hat+hor:.0f} g** | **{BW+BR+BV+BD+4:.0f} g** |
| 피토 꽂이 | {pit:.0f} g | 피토 묶음 39 g 안에 |

## 뽑을 것
`3mf/` 의 판을 그대로 열면 된다 (P1S 0.4, `비행기 위아래2` + `PLA 비행기 213`, 부분 보강 포함). **STL 만 따로 슬라이스하면 봉·나사·경첩 둘레 보강이 빠진다.**

| 파일 (stl, step) | 무엇 | 몇 개 | 놓는 방향 | 설정 | 크기 mm | 한 개 g (오른쪽 / 왼쪽) |
|---|---|---|---|---|---|---|"""]
for k, n, d, t in rows: o.append(f"| `{k}_R`, `{k}_L` | {n} | 1 + 1 | {d} | {t} | {' × '.join(f'{v:.0f}' for v in Z[k+'_R']['size'])} | {G[k+'_R']:.1f} / {G[k+'_L']:.1f} |")
o.append(f"| `PITOT_TOP`, `PITOT_BOT` | 피토 꽂이 위·아래 반쪽 (오른쪽 날개만) | 1 + 1 | 가른 면이 바닥 | 꽉 채움 | {' × '.join(f'{v:.0f}' for v in Z['PITOT_TOP']['size'])} | {G['PITOT_TOP']:.1f} / {G['PITOT_BOT']:.1f} |\n\n| 판 (3mf) | 판 무게 g | 시간 |\n|---|---:|---:|")
for p, v in S.items(): o.append(f"| {p} | {v['plate_g']:.0f} | {int(v['h'])}시간 {round(v['h']%1*60):02d}분 |")
o.append(f"| **합** | **{sum(v['plate_g'] for v in S.values()):.0f}** | **{sum(v['h'] for v in S.values()):.1f}시간** |\n\n모든 판에 '베드 온도가 재료보다 높음' 알림이 뜬다. 옛 판들과 같은 사용자 프리셋 (60도) 때문이다.\n")
Q = J('strength.json'); q_ = Q['checks']; f_ = lambda w, p, k='main': [r for r in q_ if r['where'] == w and p in r['part'] and r['kind'] == k]; tw_ = []; th_ = []
for y in (411, 645, 820):
    w = f'날개 y {y}'; v = Q['wing_load'][f'{y}.0']; t = [abs(a[0]) for a in v.values()]; pin = min(r['sf'] for p in ('풀 없이', 'Ø4 카본') for r in f_(w, p) if r['part'].startswith(p)); tw_.append(f"| {w} | {max(t[:2]):.2f} / {t[2]:.2f} | {f_(w, '풀만')[0]['sf']} | {pin} | {[r for r in q_ if r['where'] == w and '나눠' in r['part'] and r['kind'] != 'ref'][0]['sf']} |")
for w, n in (('V 판 w 48', 'V 판 뿌리 (w 48)'), ('V 판 w 204', 'V 판 가운데 이음 (w 204)')): r = min(f_(w, ''), key=lambda r: r['sf']/r['need']); th_.append(f"| {n} | 비틀림 {max(a[0] for a in Q['tail_load'][w.split()[-1]+'.0'].values()):.2f} N·m | {r['sf']} ({r['part'].strip()}) |")
for w in ('에일러론', '러더베이터'):
    u = Q['surfaces'][w]
    for n, ps in (('경첩 마디와 봉', ('마디', 'Ø2 카본', '조종면 쪽')), ('조각 이음과 혼', ('두 조각', '풀 없이 Ø2', '혼')), ('서보', ('서보',))): r = min((r for p in ps for r in f_(w, p)), key=lambda r: r['sf']/r['need']); th_.append(f"| {w} {n} | {dict(경=f"마디 하나 최대 {max(u['knuckle_N']):.0f} N", 조=f"힌지 {u['hinge_Nm']:.2f} N·m", 서=f"막대 {u['pushrod_N']:.0f} N")[n[0]]} | {r['sf']} ({r['part'].strip()}) |")
bad = Q['below']; X = dict(b411=Q['wing_load']['411.0']['당김 3.8 g'][1], verdict='**셈한 모든 경우 (3.8 g, 3 g + 에일러론 끝까지, 100 km/h) 와 맞댄 면 풀이 떨어진 경우에서 관, 맞춤 봉, 스파 자리, 경첩 모두 합격선을 넘는다. y 411 과 645 의 풀은 굽힘에서 덤으로만 본다 (계산, 힘 견디기 시험은 안 함).**' if not bad else '**합격선 아래: '+', '.join(bad)+'**', tabw='\n'.join(tw_), tabh='\n'.join(th_), st=M['pitot']['static_ahead'])
L_ = J('out/fill.json'); L_ = {k: [q for p in L_.values() for q in p[k]] for k in ('fill', 'order_bad', 'midair')}; X.update(inc=[next(q['value'][0] for q in K['checks'] if q['name'].startswith(s_+' 붙임각을')) for s_ in 'RL'], incn=next(q['value'] for q in K['checks'] if q['name'].startswith('R 판에 수직')), nf=len(L_['fill']), fmin=min(q['fill'] for q in L_['fill']), nov=len(L_['order_bad']), vk=' / '.join(str(q['fill']) for q in L_['fill'] if q['part'][:2] == 'V1' and q['mod'] == 'knuckle0'))
SB = J('out/seat_beam.json'); WLD = J('out/wing_loads.json'); lo = lambda q, k='rows': min(v[q][0] for v in SB[k].values() if q in v); V2_ = {b: next(v for k, v in SB['V2'].items() if b in k)['sf'] for b in ('붙임', '마른')}
tub = lambda k, w='날개 y 411', p='y 451': 200/f_(w, p, k)[0]['MPa']; DM = J('out/damage_test.json')['rows']; assert all(v['ok'] for v in DM.values()); X.update(g411=f"{lo('풀 y 411'):.1f}", g645=f"{lo('풀 y 645'):.2f}", t645=f"{tub('main', '날개 y 645', '혼자'):.1f}", t645r=f"{tub('ref', '날개 y 645', '혼자'):.1f}", ndmg=len(DM)-1, dlong=J('out/spar_mass.json')['긴 - 짧은, 띠 없음, 패드 24 mm'], m23=round(WLD['cases']['2.53 g + 에일러론 끝까지']['M411'], 1), mst=round(WLD['cases']['3.43 g (실속 한계) + 에일러론']['M411'], 1))
X['seats'] = '\n'.join([f'| {n} | {g} | {lo(q):.2f} | {lo(q, "ref"):.2f} | {m} |' for n, g, q, m in (('안쪽 스파 Ø20 구멍과 끝 고리', '**마름**', '안쪽 구멍', '1.8'), ('안쪽 스파 Ø20, 뿌리 면', '**마름**', '안쪽 뿌리 띠', '1.8'), ('바깥 스파 Ø16, 뿌리 면', '길이 전체', '바깥 뿌리 띠', '1.8'), ('바깥 스파 Ø16 구멍, 날개 1~3', '길이 전체', '바깥 구멍', '1.8'), ('맞댄 면 풀 y 820', '면 전체', '풀 y 820', '2.0'), ('맞댄 면 풀 y 645', '면 전체', '풀 y 645', '2.0, 덤'), ('맞댄 면 풀 y 411', '면 전체', '풀 y 411', '덤'))]+[f'| 바깥 관 Ø16 혼자, y 451 | | {tub("main"):.2f} | {tub("ref"):.2f} | 2.0 |']+[f"| V 판 관 Ø10, V2 구멍 (맞댄 면이 떨어졌을 때) | 길이 전체 | {V2_['붙임']:.2f} (마르면 {V2_['마른']:.1f}, **아래**) | - | 1.8 |"])
X.update(buck1=J('out/infill.json')['판정']['buckling']['1_날개안쪽']['sf'], dry=f"{lo('바깥 뿌리 띠', 'dry'):.2f}", stall=WLD['stall_g'], m38=round(WLD['cases']['당김 3.8 g']['M411'], 1), m3a=round(WLD['cases']['3 g + 에일러론 끝까지']['M411'], 1))
o.append((H/'readme_tail.md').read_text(encoding='utf8').format(rodA=M['ail_rod_len'], rodT=M['tail_rod_len'], **X, **{'gap': max(max(v) for v in J('out/skin_gap.json').values()), 'dev': next(q['value']['max'] for q in K['checks'] if q['name'].startswith('날개 R: 가장')), 'devt': next(q['value']['max'] for q in K['checks'] if q['name'].startswith('V 판 R')), 'tw': ' / '.join(str(q['value'][0]) for q in K['checks'] if q['group'] == '비틀림' and q['name'].startswith('R')), 'twl': ' / '.join(str(q['value'][0]) for q in K['checks'] if q['group'] == '비틀림' and q['name'].startswith('L'))}))
(H/'README.md').write_text('\n'.join(o), encoding='utf8'); print('\n'.join(o)[:1800])
