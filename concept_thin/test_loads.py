"""두 배 추 (누름 450 g, 날개 끝 1 kg × 200 mm) 가 부품을 다치게 하나. 손 계산, 시험 전. python test_loads.py -> test_loads.json
단면은 cad/wingtail/stl 을 잘라 잰 값 (가장 작은 자리), 껍질 받침 사이 간격은 out/infill.json, 혼 안전율은 cad/wingtail/README.md 의 혼 표에서 비례."""
import json, math, datetime
g = 9.81; t = .42; LAYER = 11.4      # 껍질 한 줄 mm, 층 사이 세기 MPa (혼 계산과 같은 값)
P = .45*g; T = P*.035; rod = T/.013; O = {}
def add(k, load, cap, note): O[k] = dict(load=round(load, 3), limit=round(cap, 3), sf=round(cap/load, 2), note=note)
add('서보 버팀 N·m, 팔 10 mm', rod*.010, .22+(.28-.22)*(8-6)/2.4, '제조사 멈춤 힘 6.0 V 0.22, 8.4 V 0.28 을 이어 8.0 V'); add('서보 버팀 N·m, 팔 8 mm', rod*.008, .27, '같음')
add('에일러론 혼, 홈 풀만', T, .17*2.3, '혼 표 비례'); add('에일러론 혼, 나사만 (발이 갈라짐)', T, .17*4.3, '혼 표 비례'); add('러더베이터 혼, 홈 풀만', T, .12*2.7, '혼 표 비례'); add('러더베이터 혼, 나사만', T, .12*5.9, '혼 표 비례')
add('막대 Ø1.5 꺾인 곳 휨 MPa', rod*3/(math.pi*1.5**3/32), 250, '3 mm 비켜 걸림, 무른 쇠 철사로 봄')
s = [(290, 380, 395), (213, 291, 306)]; add('경첩 바깥 마디 N', max(P*(c-a)/(b-a) for a, b, c in s), 9*8.9, '마디 셈 9 N 에 안전율 8.9')
for k, A, scr in (('에일러론', 154, 3.25), ('러더베이터', 120, 10.3)): add(f'{k} 껍질 비틀림 MPa', T*1e3/(2*A*t), min(scr*5.35/4, LAYER), '우그러짐과 층 세기 가운데 작은 쪽, 셀 넓이는 가장 작은 단면')
strip = lambda q, b, k: k*q*b*b/t**2      # 폭 b 껍질 띠: 얹힌 것 .75, 물린 것 .5
for k, b in (('에일러론', 22.8), ('러더베이터', 12.8)):
    add(f'{k} 누름판 밑 껍질 MPa, 15 × 60 판, 반은 뒷전이 받음', strip(P/2/(15*60), b, .75), LAYER, '혼 자리. 나쁜 쪽: 껍질 띠가 양 끝에 그냥 얹힘')
    add(f'{k} 뾰족한 추 바로 밑 껍질 MPa (이렇게 하지 말 것)', 3*P/(2*math.pi*t**2)*(1.35*math.log(b/2/3)+1), LAYER, '지름 6 mm 로 닿을 때')
M = 1*g*.2; add('날개 끝 껍질 비틀림 MPa', M*1e3/(2*1975*t), min(7.02*5.35/4, LAYER), '바깥 조각의 가장 작은 단면')
q = 6*M*1e3/(35*150**2); add('날개 끝 판 밑 껍질 MPa, 폭 35 판, 반은 끝 막음면이 받음', strip(q/2, 15.5, .75), LAYER, '나쁜 쪽'); add('좁은 막대 (폭 10) 바로 밑 껍질 MPa (이렇게 하지 말 것)', strip(6*M*1e3/(10*150**2), 15.5, .75), LAYER, '')
add('날개 이음 y 411 휨 N·m', 1*g*(.982-.411), 13.7, '비행 3.8 g 때 걸리는 힘 (이보다 작으면 됨)')
json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), checks=O), open('test_loads.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1); [print(f"{v['sf']:7.2f}  {k}  {v['load']} / {v['limit']}") for k, v in O.items()]
