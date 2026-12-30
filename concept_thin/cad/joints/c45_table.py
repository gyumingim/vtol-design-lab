"""풀이 결과 (out/c45k_*.json) 에서 C45 표를 만듦 -> c45_table.txt. python c45_table.py      못 미친 줄이 먼저. 고운 격자 / 2 mm 격자를 나란히 적고, 볼 바깥 면이 격자에서 실제로 놓인 자리도 적음."""
import json, sys; from pathlib import Path; H = Path(__file__).parent; P = json.load(open(H/'params.json', encoding='utf8'))['c45']['fe']
def get(names, case):
    for n in names:
        f = H/f'out/c45k_{n}.json'
        if f.exists():
            for q in json.load(open(f, encoding='utf8'))['rows']:
                if q['case'] == case: return q
S, K = (1.7, 1.2, 1.5, 1.8), (1.2,)*4      # 살 평균, 살 한 칸, 층 사이, 인서트
ROW = [('풀 있음 (세기 5 MPa 가정, 여유 1.5), 비틀림 56 N·m', 'soft', 'twist56', S), ('풀 있음 (여유 2.0), 비틀림 44 N·m', 'soft', 'twist44', S), ('풀 있음 (여유 2.0), 착지 아래로 51 N·m', 'soft', 'down', S), ('풀 있음 (여유 2.0), 착지 위로 51 N·m', 'soft', 'up', S),
       ('풀 다 떨어짐, 비틀림 69 N·m', 'crack', 'twist69', K), ('풀 다 떨어짐, 비틀림 −69 N·m', 'crack', 'twist-69', K), ('풀 다 떨어짐, 비틀림 56 N·m (한 발 착지)', 'crack', 'twist56', (1.8, 1.2, 1.5, 1.8)), ('풀 다 떨어짐, 비틀림 53 N·m (**확인 안 됨**: 감사 풀이에서는 살 0.96 / 0.92, 인서트 0.75)', 'crack', 'twist53', (1.,)*4), ('풀 다 떨어짐, 착지 아래로 51 N·m', 'crack', 'down', (1.8, 1.2, 1.5, 1.8))]
KEY = ('pla2', 'pla_cell', 'layer2', 'insert'); out = []
for nm, kd, cs, mk in ROW:
    f, c = get(P[kd+'_fine'], cs), get(P[kd], cs)
    if not (f or c): print('아직 없음', nm); continue
    cell, bad, down = [], False, []
    for k, m, w in zip(KEY, mk, ('살', '살 한 칸', '층', '인서트')):
        a, b = (q and q[k] for q in (f, c)); lo = min(v for v in (a, b) if v is not None); miss = lo < m; bad |= miss; t = ' / '.join('–' if v is None else f'{v:.2f}' for v in (a, b)); cell.append(f'**{t}** ({m:g})' if miss else f'{t} ({m:g})')
        if a and b and k != 'pla_cell' and a < .93*b and a < 1.15*m and not miss: down.append(w)
    if kd == 'soft':
        q = f or c; br = max(q['soft_tube'][1], q['soft_cheek'][1])*100; st = sum(q['last_change']) == 0 and q['last'] < .003; g = f'풀 떨어진 넓이 {br:.2g} %, '+('마지막 회에 0.15 % 아래로만 늘어 멈춤' if st else '**아직 번짐**'); bad |= not st
    else: g = ''
    r = '**못 미침**' if bad  else ('격자를 줄이면 아직 내려감: '+', '.join(down)+' (**수렴 안 됨, 합격이라 하지 않음**)' if down else '넘음')
    if (kd, cs) == ('crack', 'twist53'): r = '**확인 안 됨** (감사 값은 못 미침)'
    if (kd, cs) == ('soft', 'twist56'): r = ('살도 **못 미침**. ' if bad else '살·층·인서트는 넘음. ')+'**풀은 못 미침**: **여유 1.5 도 안 됨** (감사 풀이 두 격자 모두 안 멈추고 번짐: 두 번째 격자 120회째에 아직 한 회에 0.7 %, 비틀림 1.017도로 풀이 다 떨어진 때의 1.06도에 가까움. 이 폴더 계산은 물러지는 중에 멈춘 것이라 근거가 못 됨). 합격 2.0 은 안 됨'; bad = True
    out.append((0 if bad else 1 if down else 2, f'| {nm} | {" | ".join(cell)} | {r}'+(f'. {g}' if g else '')+' |'))
out.sort(key=lambda q: q[0]); hs = sorted({q['h'] for n in P['soft_fine']+P['crack_fine'] if (H/f'out/c45k_{n}.json').exists() for q in json.load(open(H/f'out/c45k_{n}.json', encoding='utf8'))['rows']})
T = ['', f"**C45 표 (계산만, 감사 전, 시험 없음. 값 = 고운 격자 {'/'.join(f'{h:.2f}' for h in hs)} mm / 2 mm 격자, 괄호 = 합격선. 두 옆판을 옆으로 잡음)**", '', '| 경우 | 살 2 mm 평균 | 살 가장 센 한 칸 | 층 사이 | 인서트 | 결과 |', '|---|---|---|---|---|---|', *[q[1] for q in out], '', '볼 바깥 면은 두 격자 모두 y ±28.0 (출력하는 모양 그대로) 에서 풀었다. 볼 풀은 0.15 mm 로 풀었고 실제는 0.20 mm 다. 칸으로 채운 모양이라 관 둘레 반지름은 격자마다 조금 다르다.']
out_ = (H/'c45_table.txt').read_text(encoding='utf8'); i = out_.index('| 살이 하나도 없을 때'); (H/'c45_table.txt').write_text('\n'.join(T)+'\n\n'+out_[i:], encoding='utf8') if '--dry' not in sys.argv else None; print('\n'.join(T))
