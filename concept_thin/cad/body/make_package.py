"""바탕 화면에 1호기 출력 묶음을 만듦 (저장소에는 안 넣음). python make_package.py  — 판 복사, 해시 대조 (원본 = git HEAD = 복사본), 읽어주세요.html"""
import json, pathlib, hashlib, subprocess, zipfile, shutil, datetime, html, line_ends
H = pathlib.Path(__file__).resolve().parent; C = H.parent; R = C.parents[1]; D = pathlib.Path.home()/'Desktop/1호기_출력파일_12-27'; assert D.name != '지금_출력해도됨_12-25'
S = {d: json.load(open(C/d/'out/slice.json', encoding='utf8')) for d in ('body', 'joints', 'wingtail')}; T = json.load(open(H/'out/test.json', encoding='utf8')); KO = dict(body='몸통', joints='이음', wingtail='날개꼬리')
A, B, L, K, Z = '', '', '다리시험_통과뒤', '관부러뜨리기_통과뒤', '나중에(치수 확인 뒤)'      # K: 예비 스파·핀 관이 부러뜨리기 시험을 통과한 뒤 (../../README.md 관 절)
PL = [      # (폴더, 모듈, 판, 무엇, 먼저 통과할 시험)
 (A, 'body', '12_속받침_새', '배터리·전장 받침 (7_ 대신)', '-'), (A, 'body', '1_코', '코 덮개, 앞 모터 받침', '-'), (A, 'body', '5_앞덮개', '윗덮개 앞', '-'), (A, 'body', '6_뒤덮개', '윗덮개 뒤 (누르지 말 것)', '-'), (A, 'wingtail', '4_에일러론', '에일러론 4조각', '-'), (A, 'wingtail', '6_러더베이터', '러더베이터 4조각', '-'), (A, 'body', '2_몸통앞', '몸통 앞', '시험1 이음 조각과 고리가 맞은 뒤'),
 (B, 'body', '3_몸통뒤', '몸통 뒤 (높이 239, 브림 꼭)', '시험1 이음 조각과 고리 28 이 맞은 뒤'), (B, 'body', '4_등줄기끝_뚜껑', '등줄기 끝, 빠른 뚜껑 2', '고리 28'), (B, 'joints', 'C45_C7_받침', '꼬리관 받침, 뿌리 핀 속 마개 2, 스파 속 마개 4, 붐 끝 고리 4', '고리 28, 속 23, 핀 속 10 실측'), (B, 'joints', 'C6_V블록', 'V 꼬리 가운데 블록', '고리 28, 10'), (B, 'joints', '틀_붐구멍', '붐 구멍 자르는 틀 (공구)', '고리 28'), (B, 'joints', '틀_꼬리관구멍', '꼬리관 구멍 뚫는 틀, 속 받침, 재는 봉 (공구)', '고리 28'), (B, 'wingtail', '2_날개가운데', '바깥 날개 2 (양쪽)', '고리 16'), (B, 'wingtail', '3_날개끝', '날개 끝 (양쪽)', '고리 16'), (B, 'wingtail', '5_V판', 'V 꼬리 판 4조각', '고리 10'),
 (L, 'body', '8_안장', '앞·뒤 안장', '다리 시험, 고리 20'), (L, 'body', '9_꺾쇠', '꺾쇠 4', '다리 시험, 고리 20'), (L, 'body', '11_발_마개', '발 4, 다리관 끝 마개 4', '발 누르기 (7 % 가 아니면 다시 만듦), 다리 시험'),
 (K, 'body', '10_받침_둘', 'ESC·수신기 받침 (속받침 판의 E1, E3 대신)', '-'), (K, 'joints', 'C1_날개뿌리', '날개 뿌리 4조각', '관 부러뜨리기, 고리 20, 14'), (K, 'joints', 'C2_안쪽날개_오른', '안쪽 날개 오른쪽', '관 부러뜨리기, 고리 20, 16, 14'), (K, 'joints', 'C2_안쪽날개_왼', '안쪽 날개 왼쪽', '관 부러뜨리기, 고리 20, 16, 14'),
 (K, 'joints', 'C3_허브안쪽_오른', '붐 허브 안쪽 오른쪽', '관 부러뜨리기, 고리 28, 25, 20, 16, 덧관 접착'), (K, 'joints', 'C3_허브바깥_오른', '붐 허브 바깥쪽 오른쪽', '같음'), (K, 'joints', 'C3_허브안쪽_왼', '붐 허브 안쪽 왼쪽', '같음'), (K, 'joints', 'C3_허브바깥_왼', '붐 허브 바깥쪽 왼쪽', '같음'), (K, 'wingtail', '1_날개안쪽', '바깥 날개 1 (양쪽)', '관 부러뜨리기, 고리 20, 16'),
 (Z, 'wingtail', '7_작은것', '피토 꽂이, 서보 뚜껑 4, 혼 4', '피토관·서보 실측')]
ALLOW = {      # 검사를 통과해 뽑아도 되는 판과 검사한 3mf 의 sha256 (감사 da979b9). 여기 없는 판은 모두 파일 대신 쪽지
 '7_속받침': 'b1715e0c7a7723dd33377029823927fc34d1810b8521625f17b0f80bf47a9556',
 '6_뒤덮개': '88bd8379370830fdd7a1171470160d2f69f75a0cb7dfcaf3f09275eddbeac0fa'}      # 2026-12-30 감사: 1 kg 누름 (166, 32) 2.02, (166, -32) 2.59, (176, 8) 1.54 (1.0), 돌풍 3.8 (1.5). 줄 끝 8곳은 이름을 걸고 받아들임
ALLOW['4_등줄기끝_뚜껑'] = '7ed706e0445eb9ffafc6c420ad6a884a92e696bc325dc4b8418bb1c90f7184d3'      # 2026-12-30 감사: 강도 통과, 줄 끝 4곳은 다듬기 조건으로 받아들임
ALLOW['5_앞덮개'] = '4d4cb9d8b8c9d4bdf1326eca389a22741ead2e8f15dff124d1323e193ab69426'      # 2026-12-30 감사 PRINT: 돌풍 2.13 (1.5), 한 칸 1.95 (1.2), 1 kg 누름 (113, -50, 100) 1.28 (1.0). 줄 끝 2곳은 다듬기
ALLOW['4_에일러론'] = '5474830bfadadf110ae4c86d8e8f798e3bcca7f6b5ce52b4b0cf28de3370b1a7'      # 2026-12-30 감사 PRINT: 줄 끝 1곳 (높이 134.8, A1_L 혼 홈 천장) 은 다듬기
ALLOW['6_러더베이터'] = '64c5b40babee66b69844b899055fcdc804a2d9c9099d1c121c57ca63e82d72c5'      # 2026-12-30 감사 PRINT: 줄 끝 1곳 (높이 99.2, D1_L 혼 홈 천장) 은 다듬기
ALLOW['1_코'] = '0aaa06671014e53432a663b81579a24b734073dbcc73e3b70b8ee12ecf0c5e1f'      # 2026-12-30 감사 PRINT (새 2_, 5_, 6_ 과 함께 풂), 줄 끝 없음
ALLOW['2_몸통앞'] = 'c82cccc501274976176136f27e1c2700b76468696b56184e20ff12d59d6d2ded'      # 2026-12-30 감사 PRINT: 코 모서리 1.57~1.68 (1.5), 한 칸 1.58, 줄 넷이 없으면 1.20 (1.2). 이 모서리 살은 더 빼지 않음
ALLOW['3_몸통뒤'] = '39e5908bb70d7dbb2022165a16cb9ad790a7611b67c62e2467bc1f693dce3dd5'      # 2026-12-30 감사: 파일 통과, 가장 약한 턱 (196, ±102, 87) 1.88 (1.5), 한 칸 1.86 (1.2). 꼬리관이 맞은 뒤에 출력
COND = {      # 파일은 내지만 조건이 맞은 뒤에만 뽑는 판: '지금' 줄에서 빼고 파일 이름에도 적음
 '3_몸통뒤': 'Ø28 꼬리관이 와서 고리 28 에 맞고, 시험1 이음 조각이 맞은 뒤에만',
 '4_등줄기끝_뚜껑': 'Ø28 꼬리관이 와서 고리 28 에 맞은 뒤에만'}
PAUSE = {p: '잠깐 기다림: 안장 볼트 자리를 고치는 중. 이 부품이 바뀔 수 있어요 (파일은 전과 같음)' for p in ('7_속받침', '2_몸통앞', '3_몸통뒤')}      # 2026-12-31: 검사한 파일 그대로 3_기다림 폴더에 둠. 정해지면 여기서 뺌
PAUSE.update({'1_코': '새 파일을 만드는 중 (앞 모터 받침을 더 튼튼하게). 이미 뽑은 것은 끼워 보기만 하고, 모터를 달아 돌리거나 날리지 말 것', '5_앞덮개': '새 파일을 만드는 중 (안쪽만 조금 두껍게). 이미 뽑은 것은 맞춰 보기만 하고, 날릴 때 써도 되는지는 아직 확인 중', '6_뒤덮개': '새 파일을 만드는 중 (안쪽만 조금 두껍게). 이미 뽑은 것은 맞춰 보기만 하고, 날릴 때 써도 되는지는 아직 확인 중'})      # 2026-12-31 감사: 이미 뽑은 5_, 6_ 은 맞춰 보기만. 5_ 는 나사 자리를 진짜 G-code 로 푼 적이 없었고 (지금 푸는 중), 6_ 은 나사 (272, ±67) 과 (177, 94) 가 돌풍에서 미달. 1_ 은 모터 받침 B4 가 프롭 자리를 손으로 118 N 들 때 미달 (감사 1.41 / 0.88)
READY = {}      # 감사 통과, 준비만 된 판. 총괄이 내라고 하면 ALLOW 로 옮김. 미리 보기 (바탕 화면은 안 건드림): python make_package.py --try <try로 시작하는 폴더> 판이름
import sys; TRY = '--try' in sys.argv
if __name__ == '__main__' and not (sys.argv[1:] == ['--write'] or (len(sys.argv) > 2 and sys.argv[1] == '--try' and not any(q.startswith('-') for q in sys.argv[2:]))):      # 바탕 화면을 지우고 새로 쓰므로 꼭 --write 를 적어야 함. 모르는 말은 받지 않음
    print('쓰는 법: python make_package.py --write   (바탕 화면 묶음을 지우고 새로 씀)\n        python make_package.py --try <try로 시작하는 폴더> [판이름 ...]   (바탕 화면은 안 건드림)\n아무것도 하지 않았습니다.'); sys.exit(2)
if TRY: i_ = sys.argv.index('--try'); D = pathlib.Path(sys.argv[i_+1]).resolve(); assert D.name.startswith('try') and 'Desktop' not in D.parts; ALLOW.update({p: READY[p] for p in sys.argv[i_+2:]})
WAIT = {
 '2_날개가운데': '파일 검사 통과, Ø16 관이 와서 고리 16 에 맞는지 본 뒤에 출력',
 '3_날개끝': '파일 검사 통과, Ø16 관이 와서 고리 16 에 맞는지 본 뒤에 출력',
 '5_V판': '파일 검사 통과, Ø10 관이 와서 고리 10 에 맞는지 본 뒤에 출력',
 '7_작은것': '파일 검사 통과, 피토관과 서보가 와서 크기를 재고 맞는지 본 뒤에 출력',
 '틀_붐구멍': '파일 검사 통과, Ø28 관과 Ø25 관이 와서 고리에 맞는지 본 뒤에 출력',
 '틀_꼬리관구멍': '새 틀은 만들었지만 아직 출력하지 마세요. 꼬리관에 구멍도 뚫지 마세요 (핀 높이 z 73, 구멍 14.8. 확정된 뒤에 풂)',
 'C6_V블록': '검사 통과, 카본관과 봉이 와서 고리 28 과 10 을 끼워 본 뒤에 출력',
 '9_꺾쇠': '파일 검사 통과, 다리 시험이 끝난 뒤에 출력',
 '8_안장': '볼트 자리를 옮겨 새로 그림. 검사, 다리 시험, 볼트 당겨 보기가 끝난 뒤에 출력',
 '12_속받침_새': '7_ 대신 쓸 새 판, 검사 중',
 '10_받침_둘': '새로 그림, 검사 중'}
NOTE = '검사 중, 아직 출력하지 마세요'      # 새 파일이 검사를 통과하면 비움 (날개 리브는 카본 판이라 출력 판이 없음)
KEEP = set()      # 판정을 기다리는 시험 판: 새로 내지 않고 바탕 화면에 이미 있는 파일을 그대로 둠
TOK = {'시험1_고리_이음_발', '시험2_다리하나'}      # 지금 뽑아도 되는 시험 판. 나머지는 파일 대신 쪽지를 넣음
TWHY = {'시험3_관시험_마개': '관이 와서 속지름을 잰 뒤에, 아직 출력하지 마세요', '시험4_접착시편_고리': '비행기 꺾쇠를 붙일 때만 쓰는 고리. 파일 검사 통과, 다리 시험이 끝난 뒤에 출력'}
HELD = {'서보시험_조종뿔_4개': (C/'horn_plate/8_혼.3mf', '5384e3ee04f9f166de2ca87f226fb141efcd6f0eba7985605bd16fe4590aab6f', 2.4, 0.3, '서보 하나 시험용 조종 뿔 4개, 2.4 g, 16분. 막대와 M2 나사를 뿔 하나에 먼저 끼워 보고, 구멍이 작으면 드릴 날을 손으로 돌려 넓힌다. 억지로 끼우지 않는다.')}      # 다른 모듈이 만든 시험 조각 {이름: (원본, sha256, g, 시간, 무엇)}: 바탕 화면에 있는 파일을 해시만 보고 그대로 둠 (시험3_날개구멍입구 는 C3 입구 모양이 바뀌어 2026-12-30 에 뺌, 원본은 joints/3mf)
sha = lambda b: hashlib.sha256(b).hexdigest(); git = lambda *a: subprocess.run(['git', '-C', str(R), *a], capture_output=True, creationflags=0x08000000).stdout
T2 = '8de455fc618bff39315b1cbd59b3b220f603684fb282beb2cdaf1aa19efb41ea'      # 독립 검사를 통과한 시험2 (2026-12-27, audit/fork_reports_2026-12-27.md)
assert sha((H/'test/시험2_다리하나.3mf').read_bytes()) == T2, '검사한 시험2 와 다름'
XT = {(d, p) for d in S for p in S[d]}-{(d, p) for _, d, p, *_ in PL}; assert len(PL) == 29 and all(p in S[d] for _, d, p, *_ in PL), '판이 빠짐'
if XT: print('목록 (PL) 에 없어서 묶음에 안 넣은 판:', ', '.join(f'{d}/{p}' for d, p in sorted(XT)))
def put(src, dst):
    assert line_ends.passed(src), ('허공에서 시작하는 줄 검사 (line_ends.py) 를 통과한 기록이 없음', src.name)
    b = src.read_bytes(); h = sha(b); rel = src.relative_to(R).as_posix(); assert sha(git('show', f'HEAD:{rel}')) == h, ('git 과 다름', rel); dst.parent.mkdir(parents=True, exist_ok=True); shutil.copyfile(src, dst); assert sha(dst.read_bytes()) == h; c = json.loads(zipfile.ZipFile(src).read('Metadata/project_settings.config'))
    g = lambda k: (v := c.get(k), v[0] if isinstance(v, list) else v)[1]; assert g('enable_support') == '0' and g('layer_height') == '0.2' and g('nozzle_diameter') == '0.4' and g('filament_type') == 'PLA' and 'P1S' in g('printer_settings_id'), (rel, g('enable_support'), g('layer_height')); return dict(src=rel, dst=dst.relative_to(D).as_posix(), sha256=h, commit=git('log', '-1', '--format=%h %cs', '--', rel).decode().strip())
if __name__ == '__main__':
    no = [str(p) for p in [H/f'test/{t}.3mf' for t in T if t in TOK-KEEP]+[C/d/'3mf'/f'{p}.3mf' for _, d, p, *_ in PL if p in ALLOW] if not line_ends.passed(p)]; assert not no, ('line_ends.py 를 통과한 기록이 없음 (폴더는 안 건드림)', no)
    kp = {t: D/f'1_시험먼저/{t}.3mf' for t in KEEP if not TRY}; assert all(p.exists() and sha(p.read_bytes()) == sha((H/f'test/{t}.3mf').read_bytes()) for t, p in kp.items()), '그대로 둘 시험 파일이 바탕 화면에 없거나 다름'
    for t, (f, h, *_) in HELD.items():
        o = D/f'1_시험먼저/{t}.3mf'; assert sha(f.read_bytes()) == h, ('원본이 검사한 파일과 다름', t); assert TRY or (o.exists() and sha(o.read_bytes()) == h), ('바탕 화면의 시험 조각이 없거나 다름', t)
        if TRY: o.parent.mkdir(parents=True, exist_ok=True); shutil.copyfile(f, o)
        kp[t] = o
    shutil.rmtree(D/'2_본출력', ignore_errors=True); shutil.rmtree(D/'3_기다림', ignore_errors=True); [p.unlink() for p in (D/'1_시험먼저').glob('*') if p not in kp.values()]      # 이 스크립트가 만든 폴더만 새로 만듦. KEEP 은 안 건드림
    (D/'1_시험먼저').mkdir(parents=True, exist_ok=True); M = [put(H/f'test/{t}.3mf', D/f'1_시험먼저/{t}.3mf') for t in T if t in TOK-KEEP]+[dict(src=(HELD[t][0] if t in HELD else H/f'test/{t}.3mf').relative_to(R).as_posix(), dst=f'1_시험먼저/{t}.3mf', sha256=sha(p.read_bytes()), kept=True) for t, p in kp.items()]; rows = []; [(D/f'1_시험먼저/{t} - {TWHY[t]}.txt').write_text(TWHY[t]+'\n', encoding='utf8') for t in T if t not in TOK]
    for i, (f, d, p, w, t) in enumerate(PL, 1): n = f'{i:02d}_{KO[d]}_{p}'; q = S[d][p]; ho = p not in ALLOW; assert ho or sha((C/d/'3mf'/f'{p}.3mf').read_bytes()) == ALLOW[p], ('검사한 파일과 다름', p); rows.append((f, n, w, q['plate_g'], q['h'], WAIT.get(p, NOTE) if ho else PAUSE.get(p, COND.get(p, t)))); o = D/'2_본출력'/f; o.mkdir(parents=True, exist_ok=True); (o/f'{n} - {WAIT.get(p, NOTE)}.txt').write_text(WAIT.get(p, NOTE)+'\n', encoding='utf8') if ho else M.append(put(C/d/'3mf'/f'{p}.3mf', (D/'3_기다림' if p in PAUSE else o)/f'{n}{" - 꼬리관 맞은 뒤" if p in COND else ""}.3mf'))
    json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), head=git('rev-parse', '--short', 'HEAD').decode().strip(), files=M), open(D/'package.json' if TRY else H/'out/package.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
    e = html.escape; tb = lambda h, r: '<div class="t"><table><tr>'+''.join(f'<th>{x}</th>' for x in h)+'</tr>'+''.join('<tr>'+''.join(f'<td>{x}</td>' for x in q)+'</tr>' for q in r)+'</table></div>'
    grp = lambda a, b: tb(['파일', '무엇', 'g', '시간', '먼저 통과할 것'], [(e(n), e(w), f'{g:.0f}', f'{h:.1f}', e(t)) for f, n, w, g, h, t in rows[a:b]]); sm = lambda a, b: f'{sum(r[3] for r in rows[a:b]):.0f} g, {sum(r[4] for r in rows[a:b]):.0f} 시간'
    page = (H/'package_page.html').read_text(encoding='utf8'); V = dict(TBAN=''.join(f'<div class="w ban"><b>{e(t)}</b>: {e(TWHY[t])}.</div>' for t in T if t not in TOK), H1='지금 뽑아도 되는 것: 시험1, 시험2, '+''.join(f'{t}, ' for t in HELD)+', '.join(r[1][:2]+'번 '+r[1].split('_', 2)[2]+(' (시험1 이음 조각이 맞은 뒤에)' if '2_몸통앞' in r[1] else '') for r in rows if r[5] not in (NOTE, *WAIT.values(), *COND.values(), *PAUSE.values()))+'. 아직 뽑지 말고 기다릴 것: '+', '.join(r[1][:2]+'번 '+r[1].split('_', 2)[2]+' ('+r[5]+')' for r in rows if r[5] in (*COND.values(), *PAUSE.values())), BAN=('<div class="w ban"><b>잠깐 기다림: 01번 속받침, 07번 몸통 앞, 08번 몸통 뒤.</b> 다리 볼트가 옆판을 비트는 문제를 고치는 중이라 이 세 판의 부품이 바뀔 수 있습니다. 파일은 전과 똑같고 <b>3_기다림</b> 폴더로 옮겼습니다. 아직 안 뽑았으면 기다려 주세요. 이미 뽑은 것은 버리지 말고 두세요. 드릴로 구멍만 더 뚫으면 될 수도 있습니다.</div>' if PAUSE else '')+'<div class="w ban"><b>2_본출력: 표에 "검사 중" 이라고 적힌 판은 아직 뽑지 마세요.</b> 그 판은 파일을 뺐습니다. 파일이 들어 있는 판만 뽑아도 됩니다.</div><div class="w ban"><b>꼭 지킬 것. 덮개와 뚜껑: 손끝만. 0.5 kg 넘게 누르거나 기대지 않는다. 뚜껑 나사는 손끝 힘으로 돌리고 머리가 닿으면 멈춘다.</b> 앞덮개, 뒤덮개, 배터리 뚜껑, 플러그 뚜껑 모두 같고, 몸통 앞 (07번) 의 덮개 구멍 둘레도 같습니다. 계산으로는 1 kg 을 겨우 버팁니다: 앞덮개 1.1~1.4배, 뒤덮개 1.0~1.4배, 배터리 뚜껑 1.5배, 플러그 뚜껑 1.0~1.3배 (실제로 눌러 본 적은 없음). 옛 뒤덮개는 한 자리가 1 kg 도 못 버팁니다 (0.76). 유성 펜으로 <b>"누르지 말 것"</b> 이라고 적어 두세요.</div><div class="w"><b>몸통 어깨 띠 (덮개 구멍 옆 좁은 윗면) 도 기대거나 누르지 마세요.</b> 인서트를 박거나 나사를 조일 때는 손가락을 안에 넣어 밑에서 받칩니다.</div><div class="w"><b>이미 뽑은 코 덮개 (1_), 몸통 앞 (2_), 몸통 뒤 (3_), 앞덮개, 뒤덮개 (옛 파일) 는 끼워 보는 데만 쓰세요.</b> 모양이 바뀌었으니 비행에는 새로 뽑은 것을 씁니다.</div><div class="w"><b>몸통 앞 (07번, 2_)</b>: <b>시험1 의 이음 조각 두 개가 서로 맞는 것을 본 다음에만 뽑습니다.</b> 뽑은 뒤 코 고리에 처진 실은 칼로 다듬되, <b>코 모서리 안쪽은 줄로 갈지 마세요</b> (몸통 앞에서 가장 약한 곳, 계산 1.57~1.68, 합격선 1.5). 뒤쪽 끝에 튀어나온 실 두 가닥은 겉과 나란히 자릅니다. <b>코 덮개 (02번) 를 나사로 달지 않은 채 힘을 주거나 날지 않습니다.</b></div><div class="w"><b>몸통 뒤 (08번, 3_)</b>: <b>Ø28 꼬리관이 와서 고리 28 에 맞고, 시험1 이음 조각이 맞은 뒤에만 뽑습니다.</b> 뽑은 뒤 뒤덮개 앞 가장자리가 앉는 가운데 턱에 곧은 자를 대 보고, 처진 실을 긁어 내 뒤덮개 (6_) 가 평평하게 닫히게 합니다. 꼬리 끝 근처의 작은 점 두 개는 떼어 냅니다.</div><div class="w"><b>새 뒤덮개 (6_) 를 뽑은 뒤</b>: 플러그 뚜껑 자리에 처진 실 두 가닥과 작은 점이 있으면 칼로 겉과 나란히 자르고 뚜껑을 끼웁니다. 배터리 뚜껑이 안 내려앉으면 뒤쪽 가장자리를 사포로 조금 갑니다.</div><div class="w"><b>새 앞덮개 (5_) 를 뽑은 뒤</b>: 앞 가장자리에 튀어나온 작은 점 두 개를 줄로 겉과 나란히 갈고 끼웁니다.</div><div class="w"><b>등줄기 끝과 작은 뚜껑 (4_)</b>: 플러그 뚜껑 아래 모서리의 실 두 가닥과 밑면의 작은 고리를 칼로 겉과 나란히 자르고 끼워 봅니다. 배터리 뚜껑의 나사 구멍은 3.2~3.4 mm 드릴을 손으로 돌려 뚫어 줍니다.</div><div class="w"><b>속받침 (7_)</b>: GPS 받침의 꼬리관이 앉는 홈에서 작은 점을 긁어 낸 뒤 끼웁니다. 전원 플러그 받침은 뒷면이 옆판의 앞 덧판에 닿을 수 있으니, 풀 없이 먼저 끼워 보고 닿으면 닿는 면만 0.3~0.4 mm 갈아 냅니다.</div><div class="w"><b>시험2 다리</b>: 관을 붙이기 전에 두 관을 풀 없이 끼워 보고, 두 구멍의 천장에 처진 실을 긁어 냅니다.</div><div class="w"><b>에일러론 (05번) 과 러더베이터 (06번)</b>: 조립에 필요한 관은 지름 2 mm 봉뿐입니다. 겉이 한 겹이라 얇으니 세게 쥐면 움푹 들어갑니다.<br>혼은 이 판에 없습니다. 나중에 나오는 7_작은것 의 새 혼을 씁니다.<br><b>혼을 붙이기 전에</b> 두께 2.0 mm 혼을 풀 없이 밀어 넣어 봅니다. 안 들어가면 홈 천장을 줄로 평평하게 갈아 들어갈 때까지 맞춥니다 (왼쪽, 오른쪽 모두). 붙일 면은 양쪽 다 사포로 거칠게 합니다.<br>에일러론의 맞춤 핀 구멍 하나가 빡빡하면 2 mm 드릴을 손으로 돌려 넓힙니다.<br><b>±25도 넘게 움직이지 마세요.</b> 30도에서는 에일러론이 날개에 닿습니다. 서보 끝점을 25도로 맞추고, 손으로 움직여 닿지 않는지 확인합니다.</div><div class="w"><b>날개의 Ø16 스파 자리와 V 꼬리의 Ø10 관 자리는 길이 전체를 붙입니다.</b> 구멍 속과 관 겉에 모두 풀을 바르고, 관을 돌리면서 끝까지 밉니다. 풀이 마르거나 반만 붙으면 기준보다 약합니다 (계산).</div>', T=tb(['파일', 'g', '시간', '지금'], [(e(t), f'{g:.1f}', h, '뽑아도 됨 (시험용). '+e(w)) for t, (_, _, g, h, w) in HELD.items()]+[(e(k), f"{v['plate_g']:.0f}", f"{v['h']:.1f}", ('뽑아도 됨. 붙여도 됨: 접착 시험 두 개가 먼저 통과한 뒤' if '시험2' in k else '뽑아도 됨') if k in TOK else e(TWHY[k])) for k, v in T.items()]), A=grp(0, 7), As=sm(0, 7), B=grp(7, 16), Bs=sm(7, 16), L=grp(16, 19), Ls=sm(16, 19), K=grp(19, 28), Ks=sm(19, 28), Z=grp(28, 29), Zs=sm(28, 29), ALL=sm(0, 29), PG=f"{sum(g for k, g in T['시험3_관시험_마개']['parts'].items() if 'plug' in k):.0f}", HEAD=git('rev-parse', '--short', 'HEAD').decode().strip())
    for k, v in V.items(): page = page.replace('{{'+k+'}}', v)
    assert '{{' not in page; (D/'읽어주세요.html').write_text(page, encoding='utf8'); print(len(M), '개 복사, 해시 같음', sm(0, 29), D)
