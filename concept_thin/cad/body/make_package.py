"""바탕 화면에 1호기 출력 묶음을 만듦 (저장소에는 안 넣음). python make_package.py  — 판 복사, 해시 대조 (원본 = git HEAD = 복사본), 읽어주세요.html"""
import json, pathlib, hashlib, subprocess, zipfile, shutil, datetime, html
H = pathlib.Path(__file__).resolve().parent; C = H.parent; R = C.parents[1]; D = pathlib.Path.home()/'Desktop/1호기_출력파일_12-27'; assert D.name != '지금_출력해도됨_12-25'
S = {d: json.load(open(C/d/'out/slice.json', encoding='utf8')) for d in ('body', 'joints', 'wingtail')}; T = json.load(open(H/'out/test.json', encoding='utf8')); KO = dict(body='몸통', joints='이음', wingtail='날개꼬리')
A, B, L, K, Z = '', '', '다리시험_통과뒤', '관부러뜨리기_통과뒤', '나중에(치수 확인 뒤)'      # K: 예비 스파·핀 관이 부러뜨리기 시험을 통과한 뒤 (../../README.md 관 절)
PL = [      # (폴더, 모듈, 판, 무엇, 먼저 통과할 시험)
 (A, 'body', '7_속받침', '배터리·전장 받침', '-'), (A, 'body', '1_코', '코 덮개, 앞 모터 받침', '-'), (A, 'body', '5_앞덮개', '윗덮개 앞', '-'), (A, 'body', '6_뒤덮개', '윗덮개 뒤', '-'), (A, 'wingtail', '4_에일러론', '에일러론 4조각', '-'), (A, 'wingtail', '6_러더베이터', '러더베이터 4조각', '-'), (A, 'body', '2_몸통앞', '몸통 앞', '이음 조각'),
 (B, 'body', '3_몸통뒤', '몸통 뒤 (높이 239, 브림 꼭)', '이음 조각, 고리 28'), (B, 'body', '4_등줄기끝_뚜껑', '등줄기 끝, 빠른 뚜껑 2', '고리 28'), (B, 'joints', 'C4_작은것', '꼬리관 앞 받침, 붐 끝 고리 4', '고리 28, 속 23'), (B, 'joints', 'C6_V블록', 'V 꼬리 가운데 블록', '고리 28, 10'), (B, 'joints', '틀_붐구멍', '붐 구멍 자르는 틀 (공구)', '고리 28'), (B, 'wingtail', '2_날개가운데', '바깥 날개 2 (양쪽)', '고리 16'), (B, 'wingtail', '3_날개끝', '날개 끝 (양쪽)', '고리 16'), (B, 'wingtail', '5_V판', 'V 꼬리 판 4조각', '고리 10'),
 (L, 'body', '8_안장', '앞·뒤 안장', '다리 시험, 고리 20'), (L, 'body', '9_꺾쇠', '꺾쇠 4', '다리 시험, 고리 20'), (L, 'body', '11_발_마개', '발 4, 다리관 끝 마개 4', '발 누르기 (7 % 가 아니면 다시 만듦), 다리 시험'),
 (K, 'body', '10_블록', '안장 블록 4 (뒤 것이 날개 핀도 받침)', '관 부러뜨리기, 다리 시험, 고리 14'), (K, 'joints', 'C1_날개뿌리', '날개 뿌리 4조각', '관 부러뜨리기, 고리 20, 14'), (K, 'joints', 'C2_안쪽날개_오른', '안쪽 날개 오른쪽', '관 부러뜨리기, 고리 20, 16, 14'), (K, 'joints', 'C2_안쪽날개_왼', '안쪽 날개 왼쪽', '관 부러뜨리기, 고리 20, 16, 14'),
 (K, 'joints', 'C3_허브안쪽_오른', '붐 허브 안쪽 오른쪽', '관 부러뜨리기, 고리 28, 25, 20, 16, 덧관 접착'), (K, 'joints', 'C3_허브바깥_오른', '붐 허브 바깥쪽 오른쪽', '같음'), (K, 'joints', 'C3_허브안쪽_왼', '붐 허브 안쪽 왼쪽', '같음'), (K, 'joints', 'C3_허브바깥_왼', '붐 허브 바깥쪽 왼쪽', '같음'), (K, 'joints', 'C3_뚜껑', '붐 허브 ESC 덮개 2', '관 부러뜨리기'), (K, 'wingtail', '1_날개안쪽', '바깥 날개 1 (양쪽)', '관 부러뜨리기, 고리 20, 16'),
 (Z, 'joints', 'C5_C7_받침', '꼬리관 뒤 받침, 뿌리 핀 속 마개', '고리 28, 핀 속 10 실측'), (Z, 'wingtail', '7_작은것', '피토 꽂이, 서보 뚜껑 4, 혼 4', '피토관·서보 실측')]
HOLD = {'C1_날개뿌리', 'C2_안쪽날개_오른', 'C2_안쪽날개_왼'}; NOTE = '수정 중, 아직 출력하지 마세요'      # 새 파일이 검사를 통과하면 비움 (날개 리브는 카본 판이라 출력 판이 없음)
TEST_ALLOW = False      # 시험 판 검사가 끝나면 True: 1_시험먼저 의 '검사 중' 표시를 지움
ALLOW = False      # 검사가 끝나면 True: 페이지의 출력 금지 표시를 지움
sha = lambda b: hashlib.sha256(b).hexdigest(); git = lambda *a: subprocess.run(['git', '-C', str(R), *a], capture_output=True, creationflags=0x08000000).stdout
assert len(PL) == 30 and {(d, p) for _, d, p, *_ in PL} == {(d, p) for d in S for p in S[d]}, '판이 빠졌거나 남음'
def put(src, dst):
    b = src.read_bytes(); h = sha(b); rel = src.relative_to(R).as_posix(); assert sha(git('show', f'HEAD:{rel}')) == h, ('git 과 다름', rel); dst.parent.mkdir(parents=True, exist_ok=True); shutil.copyfile(src, dst); assert sha(dst.read_bytes()) == h; c = json.loads(zipfile.ZipFile(src).read('Metadata/project_settings.config'))
    g = lambda k: (v := c.get(k), v[0] if isinstance(v, list) else v)[1]; assert g('enable_support') == '0' and g('layer_height') == '0.2' and g('nozzle_diameter') == '0.4' and g('filament_type') == 'PLA' and 'P1S' in g('printer_settings_id'), (rel, g('enable_support'), g('layer_height')); return dict(src=rel, dst=dst.relative_to(D).as_posix(), sha256=h, commit=git('log', '-1', '--format=%h %cs', '--', rel).decode().strip())
if __name__ == '__main__':
    for sub in ('1_시험먼저', '2_본출력'): shutil.rmtree(D/sub, ignore_errors=True)      # 이 스크립트가 만든 폴더만 새로 만듦
    M = [put(H/f'test/{t}.3mf', D/f'1_시험먼저/{t}.3mf') for t in T]; rows = []
    for i, (f, d, p, w, t) in enumerate(PL, 1): n = f'{i:02d}_{KO[d]}_{p}'; q = S[d][p]; ho = p in HOLD; rows.append((f, n, w, q['plate_g'], q['h'], NOTE if ho else t)); o = D/'2_본출력'/f; o.mkdir(parents=True, exist_ok=True); (o/f'{n} - {NOTE}.txt').write_text(NOTE+'\n', encoding='utf8') if ho else M.append(put(C/d/'3mf'/f'{p}.3mf', o/f'{n}.3mf'))
    if not TEST_ALLOW: (D/'1_시험먼저/검사 중, 아직 출력하지 마세요.txt').write_text('검사 중, 아직 출력하지 마세요\n', encoding='utf8')
    json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), head=git('rev-parse', '--short', 'HEAD').decode().strip(), files=M), open(H/'out/package.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
    e = html.escape; tb = lambda h, r: '<div class="t"><table><tr>'+''.join(f'<th>{x}</th>' for x in h)+'</tr>'+''.join('<tr>'+''.join(f'<td>{x}</td>' for x in q)+'</tr>' for q in r)+'</table></div>'
    grp = lambda a, b: tb(['파일', '무엇', 'g', '시간', '먼저 통과할 것'], [(e(n), e(w), f'{g:.0f}', f'{h:.1f}', e(t)) for f, n, w, g, h, t in rows[a:b]]); sm = lambda a, b: f'{sum(r[3] for r in rows[a:b]):.0f} g, {sum(r[4] for r in rows[a:b]):.0f} 시간'
    page = (H/'package_page.html').read_text(encoding='utf8'); V = dict(TBAN='' if TEST_ALLOW else '<div class="w ban"><b>1_시험먼저: 검사 중, 아직 출력하지 마세요.</b></div>', H1='시험 세 판을 먼저 뽑으세요' if TEST_ALLOW else '아직 뽑지 마세요 (검사 중)', BAN='' if ALLOW else '<div class="w ban"><b>2_본출력: 검사 끝나기 전 출력 금지.</b> 날개 뿌리에 걸리는 힘이 커져서 (28 → 33 N·m) 다시 계산하고 있습니다. C1, C2 는 고치는 중이라 파일을 뺐습니다. '+('지금은 1_시험먼저 만 뽑으세요.' if TEST_ALLOW else '')+'</div>', T=tb(['파일', 'g', '시간'], [(e(k), f"{v['plate_g']:.0f}", f"{v['h']:.1f}") for k, v in T.items()]), A=grp(0, 7), As=sm(0, 7), B=grp(7, 15), Bs=sm(7, 15), L=grp(15, 18), Ls=sm(15, 18), K=grp(18, 28), Ks=sm(18, 28), Z=grp(28, 30), Zs=sm(28, 30), ALL=sm(0, 30), PG=f"{sum(g for k, g in T['시험3_관시험_마개']['parts'].items() if 'plug' in k):.0f}", HEAD=git('rev-parse', '--short', 'HEAD').decode().strip())
    for k, v in V.items(): page = page.replace('{{'+k+'}}', v)
    assert '{{' not in page; (D/'읽어주세요.html').write_text(page, encoding='utf8'); print(len(M), '개 복사, 해시 같음', sm(0, 30), D)
