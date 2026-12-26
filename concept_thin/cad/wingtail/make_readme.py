"""slice.json, check.json, meta.json -> README.md"""
import json, pathlib, datetime
H = pathlib.Path(__file__).resolve().parent; J = lambda f: json.load(open(H/f, encoding='utf8')); S, K, M, C = J('out/slice.json'), J('check.json'), J('out/meta.json'), J('params.json'); G = {k: v for p in S.values() for k, v in p['parts'].items()}; Z = {q['name']: q['value'] for q in K['checks'] if q['group'] == 'STL'}
s = lambda *a: sum(G[n+x] for n in a for x in ('_R', '_L')); wing = s('W1', 'W2', 'W3', 'A1', 'A2'); V, D = s('V1', 'V2'), s('D1', 'D2'); hat = s('SERVO_HATCH', 'TAIL_HATCH'); hor = s('HORN_A', 'HORN_T'); pit = G['PITOT_TOP']+G['PITOT_BOT']; BW, BR, BV, BD = 601.1, 22., 174.3, 50.3
rows = [('W1', '날개 안쪽 y 411~645', 'y 411 (뿌리) 면이 바닥', '벽 1, 자이로이드 5 %, 브림 9'), ('W2', '날개 가운데 y 645~820', 'y 645 면이 바닥', '같음'), ('W3', '날개 끝 y 820~1000', '**날개 끝이 바닥** (에일러론 자리 턱이 공중에 안 뜨게)', '같음'), ('A1', '에일러론 안쪽', '맞댄 면 (y 760) 이 바닥', '브림 6'), ('A2', '에일러론 바깥쪽', '맞댄 면이 바닥', '브림 6'), ('V1', 'V 판 뿌리 쪽', '뿌리 면이 바닥', '브림 6, 아래 20 mm 만 속 15 %'), ('V2', 'V 판 끝 쪽', '맞댄 면이 바닥', '브림 6'), ('D1', '러더베이터 뿌리 쪽', '맞댄 면이 바닥', '브림 6'), ('D2', '러더베이터 끝 쪽', '맞댄 면이 바닥', '브림 6'), ('SERVO_HATCH', '날개 서보 뚜껑', '바깥 면이 바닥', '꽉 채움, 벽 3'), ('TAIL_HATCH', '꼬리 서보 뚜껑', '바깥 면이 바닥', '꽉 채움, 벽 3'), ('HORN_A', '에일러론 혼', '눕힘', '꽉 채움'), ('HORN_T', '러더베이터 혼', '눕힘', '꽉 채움')]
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
o.append((H/'readme_tail.md').read_text(encoding='utf8').format(rodA=M['ail_rod_len'], rodT=M['tail_rod_len'], **{'gap': max(max(v) for v in J('out/skin_gap.json').values()), 'dev': next(q['value']['max'] for q in K['checks'] if q['name'].startswith('날개 R: 가장')), 'devt': next(q['value']['max'] for q in K['checks'] if q['name'].startswith('V 판 R')), 'tw': ' / '.join(str(q['value'][0]) for q in K['checks'] if q['group'] == '비틀림' and q['name'].startswith('R')), 'twl': ' / '.join(str(q['value'][0]) for q in K['checks'] if q['group'] == '비틀림' and q['name'].startswith('L'))}))
(H/'README.md').write_text('\n'.join(o), encoding='utf8'); print('\n'.join(o)[:1800])
