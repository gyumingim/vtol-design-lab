"""M3 나사·인서트 손 계산 표 (12-25 점검 항목). 힘 = fea_body.json 의 정적 경우 중 가장 큰 값 (다리 나사 당김, 뒤 뚜껑 나사 옆힘·당김). 조임 마찰은 안 넣음 (PLA 는 조임이 풀리므로 나쁜 쪽).
python tools/screw_hand.py <VAR 이름> -> results_2m/screw_hand.json"""
import json, sys, math, datetime, pathlib; R = pathlib.Path(__file__).parents[1]; J = json.loads((R/'results_2m/fea_body.json').read_text(encoding='utf8')); V = next(k for k in J if k.endswith(sys.argv[1])); C = J[V]['경우']
TAU, SC = 11.4, 53.      # 층 사이 전단 (Reverte 2020 아래쪽), PLA 눌림 세기 60 x 0.88 (추정)
AS, SY, SU = 5.03, 450., 700.      # M3 나사산 넓이 mm2, 스테인리스 A2-70 항복 / 끊어짐 MPa
leg = max((v, k, n) for k, c in C.items() for t in ('다리 나사 front', '다리 나사 rear') for n, v in c['하중'].get(t, {}).items()); h = [(abs(a), max(b, 0), k, n) for k, c in C.items() for n, (a, b) in c.get('뚜껑 나사 힘 N', {}).items()]; lat, pul = max(h), max((x[1], *x) for x in h)
out = math.pi*4*4*TAU; pullhead = math.pi*5.5*1.4*TAU; cone = 4.3*1.7+3*(3.2-1.7); insb = 4*4.
T = [('다리 나사 인서트가 살째 빠짐 (Ø4 x 4)', leg[0], out, leg[1]), ('다리 나사 늘어남 (항복)', leg[0], AS*SY, leg[1]), ('뒤 뚜껑: 접시머리가 뚜껑을 옆으로 누름', lat[0], cone*SC, lat[2]), ('뒤 뚜껑: 인서트가 몸통 받침을 옆으로 누름', lat[0], insb*SC, lat[2]), ('뒤 뚜껑 나사 끊어짐 (옆)', lat[0], AS*.6*SU, lat[2]), ('뒤 뚜껑: 머리가 뚜껑을 뚫고 빠짐', pul[0], pullhead, pul[3]), ('뒤 뚜껑: 인서트가 빠짐', pul[0], out, pul[3])]
o = [dict(무엇=a, 힘N=round(b), 버팀N=round(c), 안전율=round(c/max(b, 1), 2), 경우=d) for a, b, c, d in T]; [print(x) for x in o]
(R/'results_2m/screw_hand.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻=__doc__, 풀이=V, 표=o), ensure_ascii=False, indent=1), encoding='utf8')
