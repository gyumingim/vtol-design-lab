"""안장, 뒤 볼트, 배 껍질 풀이 기록 (logs/) 에서 값을 읽어 results.json 을 만듦. strength.py 가 읽음.  python leg_twist/results.py
값은 손으로 옮기지 않고 기록에서 뽑음 (판 풀 두 줄만 README 의 글로 된 결론). 모두 계산이고 시험한 것은 없음."""
import ast, datetime, json, pathlib, re
H = pathlib.Path(__file__).resolve().parent; L = H/'logs'; R = []; BOLT = {}      # BOLT: 판정 조건 (바닥 0.4) 에서 볼트마다 가장 큰 당김
def row(part, check, sf, need, src, note=''): R.append(dict(part=part, check=check, value=1/sf, limit=1., need=need, note=(note+'. ' if note else '')+'기록 leg_twist/logs/'+src, source=src))
def cases(f):      # '## 부싱 바닥 기울기 앞뒤 n 수 bolt {..} push {..} | {안전율} | {자리}'
    o = {}
    for q in (L/f).read_text(encoding='utf8').splitlines():
        m = re.match(r'## (\S+) (\S+) (\S+) ([FR]) n \d+ bolt (\{.*?\}) push (\{.*?\}) \| (\{.*?\}) \|', q)
        if m: o[tuple(m.group(1, 2, 3))] = [ast.literal_eval(m.group(i)) for i in (5, 7)]
    assert ('0.15', '0.4', '3') in o and ('0.15', '0.6', '3') in o, f
    return o
K = (('pull', '당김, 2 mm 평균', 1.7), ('layer', '층 사이 당김, 2 mm 평균', 1.7), ('slip', '층 미끄럼, 2 mm 평균', 1.7), ('cell', '당김, 가장 센 칸 하나', 1.2), ('cell layer', '층 사이, 가장 센 칸 하나', 1.2))
for part, runs in (('B7F', (('L2_F1.txt', '격자 1.25'), ('L2_F2.txt', '격자 1.5'))), ('B7R', (('Z1_p0.txt', '격자 1.25, 볼트 조임 0'), ('Z1_p100.txt', '격자 1.25, 볼트 조임 100 N')))):
    got = [(f, n, cases(f)) for f, n in runs]
    for mu, tag in (('0.4', ''), ('0.6', '**기록만 (바닥 0.6)** ')):
        for k, nm, need in K: sf, f, n = min((c[('0.15', mu, '3')][1][k], f, n) for f, n, c in got); row(part, f'{tag}안장 입체 풀이, 부싱 0.15 바닥 {mu} 3도: {nm} ({n})', sf, need, f, '뒤 안장의 마지막 모양은 격자 하나로만 풂' if part == 'B7R' else '')
        for b in got[0][2][('0.15', mu, '3')][0]: v, f = max((c[('0.15', mu, '3')][0][b], f) for f, n, c in got); BOLT.setdefault(b.split('.')[0], v); row(part, f'{tag}나일론 볼트 x {float(b):g} 당김 {v:.0f} N (끊김 408 N 가정), 바닥 {mu}', 408/v, 1.5, f)
    if part == 'B7R':
        for i, mu in enumerate(('0.4', '0.6')): v, f = max((float(re.findall(r'bearing MPa mean.*?: \[\S+ (\S+)\]', (L/f).read_text(encoding='utf8'))[i]), f) for f, n in runs); row(part, f"{'' if i == 0 else '**기록만 (바닥 0.6)** '}안장이 배를 누르는 압력, 2.5 mm 평균 {v} MPa (한계 20), 바닥 {mu}", 20/v, 1.8, f)
for fill, nm in (('real', 'CAD 의 진짜 틈'), ('fill', '판 밑 틈을 에폭시로 다 채움')):
    q = [(float(sf), k, f.name) for f in sorted(L.glob(f'sh5_*_{fill}_*.txt')) for k, sf in re.findall(r"\('([^']+)', [\d.]+, 'MPa SF', ([\d.]+)", f.read_text(encoding='utf8'))]; assert len({c for _, _, c in q}) == 4
    a_ = min(t for t in q if not t[1].startswith('칸')); c_ = min(t for t in q if t[1].startswith('칸'))
    row('B2', f'배 껍질, 뒤 볼트 발 둘레 ({nm}): {a_[1]}, 2 mm 평균', a_[0], 1.7, a_[2]); row('B2', f'배 껍질, 뒤 볼트 발 둘레 ({nm}): {c_[1]}, 가장 센 칸 하나', c_[0], 1.2, c_[2], '검사 담당이 진짜 틈을 아직 받아들이지 않음')
for n in ('안쪽 덧판과 옆판', '옆판과 바깥 덧판'): row('C45·판 풀', f'**열린 미달** {n} 풀, 5×5 평균 1.8~2.3. 격자마다 달라 정해지지 않음. 새 규칙 (풀이 50 / 25 J/m² + 카본 시편) 이 끝나야 판정', 1.8, 2., 'r9_gw_1_2.txt, r9_gw_2_3.txt')
SADDLE = 'c53d7b2d0cc5468138101bf11c806908015d8865671c7967ee6bb242fc173643'      # 위 안장 풀이가 나온 3mf/8_안장.3mf. 판을 다시 자르면 strength.py 가 어긋남을 알림: 다시 풀고 나서 손으로 고칠 것
json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), saddle_sha256=SADDLE, bolt_N=BOLT, rows=R), open(H/'results.json', 'w', encoding='utf8', newline='\n'), ensure_ascii=False, indent=1)
for r in R: print('  ' if 1/r['value'] >= r['need'] else '!!', r['part'], '|', r['check'], '|', round(1/r['value'], 2), '>=', r['need'], '|', r['source'])
