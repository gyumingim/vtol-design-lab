"""사용자용 순서 한 장. python parts/make_order.py [내보낼 곳] -> parts/1호기_순서.html"""
import sys, subprocess, datetime, pathlib, html
H = pathlib.Path(__file__).resolve().parent; C = subprocess.run(['git', 'log', '-1', '--format=%h'], capture_output=True, text=True, cwd=H).stdout.strip(); now = datetime.datetime.now().strftime('%Y-%m-%d %H:%M')
S = [
('1A 묶음을 산다 (546,528원. 집에 있으면 빼도 되는 것 133,012원). 견적 글 7개를 보낸다', '없음', '날개 관, 시편용 카본 조각, 스프링 값을 받음', '답이 없거나 조각을 안 판다고 하면 사지 말고 클로드에게 묻기'),
('배터리와 리프트 모터 하나의 무게를 잰다', '1', '배터리 685 g 이하', '다른 배터리로 바꿈'),
('<b>풀 시편.</b> 카본 조각을 붙인 것 3개를 휘어 보고, 관을 붙인 것 2개를 눌러 본다. 붙인 뒤 7일 굳힘', '1, 카본 조각', '카본 3개 모두 11.6 kg 에 1분. 관 2개 모두 100 kg', '보강판 모양을 다시 설계. 카본 판은 안 삼'),
('<b>날개 관 부러뜨리기.</b> 예비 관을 먼저 누르고, 그다음 완성한 관을 약하게 누름', '일본 관, 시험 틀 재료 (1C 묶음)', '날개를 지나는 굵은 관 165 kg, 날개를 꽂는 짧은 관 141 kg 에 1분. 완성품은 65 kg 과 138 kg', '다른 관을 찾음. 날개 안쪽은 안 뽑음'),
('<b>다리 하나 시험.</b> 누르기, 마찰, 옆으로 당기기, 떨어뜨리기. 비행기용 가로관 비틀기', '1, 스프링, 부싱, 알루미늄관', '걸림 없음, 마찰 차이 0.7 kg 이하, 네 방향 12 kg, 40 mm 에서 떨어뜨려 금 없음. 가로관 8.1 kg 에 1분', '마찰이 1.2 kg 을 넘으면 부싱을 바꿈. 나머지 다리는 안 만듦'),
('카본 판, 티타늄 봉, 꼬리관과 겹쳐 끼울 관, 긴 나사를 사고 판을 자른다', '3 과 4 통과, 꼬리관 받침의 독립 검사', '두께와 지름이 표와 맞음. 티타늄은 재질 성적서가 있음', '안 맞는 것은 돌려보냄'),
('<b>꼬리관 토막 비틀기.</b> 비행기에 쓸 관에서 자른 토막 2개', '6', '7.2, 11.3, 15.2 kg 을 차례로 1분씩, 양쪽 방향. 2 kg 으로 줄였을 때 1.5 mm 안으로 돌아옴', '비행용 꼬리관에 구멍을 안 뚫고 다시 설계'),
('접는 관절과 모터 클램프를 사서 잰다. 그다음 붐 (모터를 다는 긴 관) 을 자르고 뚫는다', '4, 붐 관이 천을 감아 만든 관이라는 가게 답', '모터 자리를 옆으로 6 kg, 양쪽 1분씩. 소리와 흰 줄 없음', '그 붐은 버림. 관이 다르면 사지 않음'),
('날개 안쪽 조각과 바깥 날개 뿌리를 뽑는다. 뒤 다리 블록과 꼬리관 받침을 뽑는다', '날개는 4, 블록과 받침은 3. 모두 출력 금지가 풀린 뒤', '관이 손으로 들어가고 흔들리지 않음', '뽑은 것을 재서 알려 주기'),
('카본 옆판에 보강판을 붙인다. 풀 두께 0.30 mm, 7일 굳힘', '3, 6', '두께를 여러 곳 재서 4.3 ± 0.1 mm (옆판 + 안쪽 보강판)', '그 옆판은 안 씀'),
('비행용 꼬리관에 구멍을 뚫고, 꼬리관 받침을 붙인다. 3일 굳힘', '7, 9, 10', '티타늄 핀이 손으로 밀려 들어감. 헐겁지 않음', '구멍이 크면 그 관은 안 씀'),
('<b>꼬리관 받침 비틀기.</b> 통과하면 날개를 꽂는 짧은 관을 붙인다', '11, 4', '500 mm 팔에 10.8 kg, 양쪽 1분. 소리와 금 없음, 1 mm 안으로 돌아옴', '날지도 내리지도 않음. 몸통 가운데를 새로 만듦'),
('나머지 다리를 자르고, 날개와 꼬리와 붐을 붙인다', '5, 8, 9, 12', 'V 꼬리 가운데 블록에 추 3.5 kg, 엇갈려 2.5 kg. 꼬리관 끝을 위아래로 9.5 kg. 1분씩', '금이 간 부품은 버리고 다시'),
('나머지 전자 부품을 사서 넣는다. 무게를 재고, 코에 납을 넣어 무게중심을 맞추고, 두드려 떨림을 잰다', '13', '날개 휨 9 Hz 위, 꼬리 10 Hz 위. 앞 모터가 좌우 거꾸로 떠는 값 12 Hz 아래. 꼬리 조종면은 200 g 더 눌러 0.95 mm 아래, 날개 조종면은 1.6 mm 아래', '떨림이 벗어나면 착지 시험도 비행도 안 함. 꼬리 조종면만 못 미치면 80 km/h 까지만'),
('<b>첫 비행.</b> 80 km/h 까지. 100 km/h 는 꼬리 조종면을 재서 0.95 mm 를 지킨 뒤에만', '1~14 모두, 무게 한계 결정', '진동 기록이 깨끗함', '바로 내리고 기록을 봄'),
]
M = [
('무게', '7,289 g (나쁘면 7,316 g)', '7,280 g 아래', '클램프와 배터리를 재고, 한계를 올릴지 정함'),
('꼬리 떨림이 시작되는 속도', '107 km/h (가정이 모두 나쁠 때)', '120 km/h', '꼬리 조종면 0.95 mm 를 지키면 120. 그 전에는 80 km/h 까지만'),
('바깥 보강판 끝의 풀', '0.77 배', '2.0 배', '3번 시편. 카본끼리는 더 세다고 보면 1.5 배'),
('꼬리관 받침의 풀, 한 발로 닿을 때', '1.5 배', '2.0 배', '3번 시편, 12번 시험'),
('꼬리관 받침, 풀이 다 떨어졌을 때 (한 발 착지)', '1.08 배', '1.8 배', '풀이 떨어지면 날지 않음'),
('꼬리관 받침, 풀이 다 떨어지고 가장 세게 비틀릴 때', '0.90 배 (깨짐)', '1.2 배', '풀이 떨어지면 날지 않음'),
('꼬리관 벽, 핀 구멍 둘레 (풀이 없을 때)', '1.50 배', '2.0 배', '7번 시험'),
('날개와 붐이 만나는 조각', '1.69 배', '1.8 배', '아직 없음. 알고 둔 것'),
('붐 덧관의 풀, 옆으로 5 kg 밀 때', '1.86 배', '2.0 배', '8번 매달기'),
('다리, 부싱이 뻑뻑할 때 (땅도 거칠 때)', '1.0 배 아래까지', '1.5~2.0 배', '5번 마찰 재기'),
('날개 관, 가게 값의 절반만 믿을 때', '1.06 배 (짧은 관)', '2.0 배', '4번 시험을 통과하면 2.11 배'),
]
t = lambda R, head, cls: f'<table class="{cls}"><thead><tr>'+''.join(f'<th>{h}</th>' for h in head)+'</tr></thead><tbody>'+''.join('<tr>'+''.join(f'<td data-h="{h}">{c}</td>' for h, c in zip(head, r))+'</tr>' for r in R)+'</tbody></table>'
P = f'''<!DOCTYPE html><html lang="ko"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>1호기 순서</title><style>
body{{font:16px/1.55 "Malgun Gothic",system-ui,sans-serif;max-width:1080px;margin:0 auto;padding:20px 16px 40px;color:#16202b;background:#fff;word-break:keep-all;overflow-wrap:anywhere}}
h1{{font-size:26px;margin:0 0 6px}}h2{{font-size:20px;margin:34px 0 8px}}.lead{{font-size:18px;margin:0 0 16px}}
.two{{display:grid;grid-template-columns:1fr 1fr;gap:14px}}.box{{border-radius:8px;padding:12px 16px}}.go{{background:#e3f4e8}}.no{{background:#fde8e4}}.box h2{{margin:0 0 6px;font-size:18px}}ul{{margin:0;padding-left:20px}}
table{{border-collapse:collapse;width:100%}}th,td{{border-bottom:1px solid #cfd6de;padding:9px 8px;text-align:left;vertical-align:top}}th{{font-size:14px;color:#44515e;border-bottom:2px solid #44515e}}
.o td:first-child{{font-weight:700;width:28px}}.o td:nth-child(2){{width:34%}}.o td:nth-child(3){{width:15%}}.o td:nth-child(4){{width:28%}}.m td:nth-child(2){{font-weight:700;color:#a32414}}
footer{{margin-top:30px;font-size:13px;color:#55616d}}a{{color:#0a58ca}}
@media(max-width:700px){{.two{{grid-template-columns:1fr}}thead{{display:none}}tr{{display:block;border-bottom:2px solid #cfd6de;padding:8px 0}}td,.o td:nth-child(n){{display:block;width:auto;border:0;padding:2px 0}}td[data-h]:before{{content:attr(data-h) "  ";font-size:13px;color:#55616d;font-weight:400}}}}
</style></head><body>
<h1>1호기 순서</h1>
<p class="lead"><b>아직 날릴 수 없다. 지금은 시험판과 겉껍질만 뽑고, 1A 묶음만 산다.</b> 풀 시편과 날개 관 시험이 나머지를 모두 막고 있다. 아래 숫자는 모두 계산이고, 실제로 시험한 것은 하나도 없다.</p>
<div class="two"><div class="box go"><h2>지금 바로 할 수 있는 것</h2><ul><li>출력: 시험1, 시험2, 01~06 (속받침, 코, 앞덮개, 뒤덮개, 날개 조종면, 꼬리 조종면)</li><li>사기: 살 것 목록의 1A 묶음 (546,528원)</li><li>견적 글 보내기. <b>카본 조각</b>과 <b>일본 관</b>을 가장 먼저</li></ul><p style="margin:8px 0 0">07 (몸통 앞) 은 시험1 의 이음 조각이 맞은 뒤, 08·09 는 꼬리관이 와서 맞은 뒤.</p></div>
<div class="box no"><h2>아직 하면 안 되는 것</h2><ul><li>카본 판과 티타늄 봉을 사거나 자르기</li><li>붐과 꼬리관에 구멍 뚫기</li><li>꼬리관 받침 붙이기, 비행기용 다리 꺾쇠 붙이기</li><li>날개 안쪽 조각 뽑기</li></ul></div></div>
<h2>차례 (15단계)</h2>{t([(i+1, *r) for i, r in enumerate(S)], ('', '할 일', '기다리는 것', '통과 기준', '실패하면'), 'o')}
<p>「기다리는 것」의 숫자는 앞 단계 번호다. 기준에 못 미치면 기준을 낮추지 않고, 몇 kg 에서 무슨 일이 있었는지 클로드에게 알린다. 관과 풀 시험은 보안경을 쓰고 한다.</p>
<h2>아직 기준에 못 미치는 것</h2><p>배수 1.0 이면 딱 그 힘에서 깨진다는 뜻이다.</p>{t(M, ('무엇', '지금', '기준', '어떻게 하나'), 'm')}
<footer>만든 때 {now}, 커밋 {C}. 모두 계산이고 시험 전이다. 꼬리 떨림과 마지막 무게는 아직 독립 검사를 안 거쳤다.</footer></body></html>'''
o = H/'1호기_순서.html'; o.write_text(P, encoding='utf8'); [pathlib.Path(a).write_text(P, encoding='utf8') for a in sys.argv[1:]]; print(o, C)
