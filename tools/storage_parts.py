"""12-23 보관통 설계용: 떼어 낸 부품마다 외곽 상자 (mm), 무게 (g), 깨지기 쉬운 곳. python tools/storage_parts.py [결과 json]
입력: results_2m/cg_2m.json items (무게 = 3mf 순무게 + 구입품 값/추정), results_2m/check_fold_2m.json (날개 묶음·V 판 크기), 설계 도형 (몸통·블록·관).
상자 = 놓는 자세에서 긴 변부터 [길이, 폭, 높이]. 손잡이·완충재 여유는 넣지 않음 (보관통 담당이 더함)."""
import sys, re, json, pathlib, datetime, numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import v3_params, make_v3 as M, vtail as VTL
ROOT = pathlib.Path(__file__).resolve().parent.parent
def ext(m): b = m.bounding_box(); return [round(b[3]-b[0], 1), round(b[4]-b[1], 1), round(b[5]-b[2], 1)]
def main():
    p = v3_params.read(); FP, COL, plug, _ = M.fuselage(p, M.SRC); V = VTL.VT
    cg = json.loads((ROOT/'results_2m/cg_2m.json').read_text(encoding='utf8')); it = cg['items']; fo = json.loads((ROOT/'results_2m/check_fold_2m.json').read_text(encoding='utf8'))
    used = set(); rest = [0.0]      # frac < 1 로 나눈 나머지 = 몸통 쪽
    def g(*pats, frac=1.0, take=True):
        s = 0.0
        for i, q in enumerate(it):
            if any(re.search(pt, q['n']) for pt in pats):
                s += q['m']*frac; take and used.add(i); rest[0] += q['m']*(1-frac)
        return round(s, 1)
    # 몸통 묶음: 몸통 조각·이음 고리·코 플러그·앞 모터·윗뚜껑·뒤 뚜껑·타공판·꼬리관·가운데 블록 (날개·V 판·스파·배터리·폰·프롭 뺌)
    import nose_mount as NM; mot = M.add(*NM.motor(p['trZ']).values(), NM.adapter(p['trZ']), NM.ring(p['trZ'], p['plugDX']))      # 12-24 AT3520 실물 크기 + 어댑터 + 코 고리 (프롭 뗌)
    tube = M.cyl((p['L']-p['tbIn'], 0, V['ZT']), (V['x1T'], 0, V['ZT']), 22)
    body = M.add(*FP, *COL, plug, M.battery_lid(p), tube, VTL.block(), mot)
    vt = {k: v for k, v in VTL.parts().items()}; body = body+vt['V 꼬리 가운데 블록']
    bb = ext(body)
    W = {}
    W['V 판'] = round((g('^출력 V 꼬리 고정판', '^출력 V 꼬리 서보 뚜껑', '^출력 러더베이터', '^V 판 카본관', '^V 판 맞춤', '^힌지 봉', '^꼬리 서보 KST') + g('^V 꼬리 서보 플러그', frac=.5))/2, 1)
    W['날개'] = round(g('^출력 날개 [1-5]', '^날개 이음 PLA', '^출력 에일러론', '^에일러론 서보', '^날개 바깥 스파', '^꺾임 이음', '^붐 카본관', '^출력 붐', '^접이 관절', '^리프트 모터 MN501', '^리프트 모터 받침',
                         '^리프트 ESC', '^모터선 연장', '^전선: 붐 속', '^전선: 날개 속', '^붐 앞 끝 무게추', '^피토', '^전선: 뒤 ESC', '^날개 커넥터 선')/2 + g('^뿌리 커넥터', '^커넥터 꽂이', frac=.5)/2 + g('^조각 맞춤 봉')/2, 1)
    W['리프트 프롭'] = g('^리프트 프롭')/4; W['스파'] = g('^날개 안쪽 스파'); W['배터리'] = g('^배터리 6S'); W['폰'] = g('^폰 Galaxy'); W['다리 앞'] = g('^다리 앞 틀'); W['다리 뒤'] = g('^다리 뒤 틀')
    W['앞 프롭+스피너'] = g('^앞 프롭', '^스피너')
    W['몸통'] = round(sum(q['m'] for i, q in enumerate(it) if i not in used)+rest[0], 1)
    tot = round(sum(q['m'] for q in it), 1)
    import legs2 as L2; lb_ = M.add(L2.legtube('front', 1), L2.legtube('front', -1), *L2.frame('front').values(), *[L2.put(L2.foot().translate([0, 0, -L2.UG]), 'front', s) for s in (1, -1)], *[L2.stopbolt('front', s) for s in (1, -1)]).bounding_box(); LB = sorted([round(lb_[i+3]-lb_[i], 1) for i in range(3)], reverse=True)
    P = [
        dict(이름='몸통 묶음 (몸통 + 코 모터 + 꼬리관 + V 꼬리 가운데 블록)', 개수=1, 상자_mm=bb, 무게_g=W['몸통'], 비고='전장·GPS·타공판·뒤 뚜껑·윗뚜껑·클램프 포함. 다리·배터리·폰·앞 프롭 뺌',
             깨지기_쉬운곳=['꼬리관 Ø22 끝의 가운데 블록 (몸통 뒤 끝 약 300 mm 앞으로 튀어나온 외팔보, 블록 양옆 혀 20 mm·관 소켓)', '블록 속 서보 플러그 (수) 자리', '코 모터 축·앞 모터 받침', '날개 뿌리 커넥터 (암)·클램프 레버', '배터리 윗뚜껑 앞 혀'],
             받침_제안='몸통 바닥 (타공판 아래) 과 꼬리관 가운데를 받침. 블록에 무게가 걸리지 않게'),
        dict(이름='날개 한쪽 + 붐 접음 (리프트 프롭 뗌)', 개수=2, 상자_mm=fo['크기 날개 한쪽 + 팔 접음 (프롭 뗌)'], 무게_g=W['날개'], 비고='붐·리프트 모터 2·ESC·접이 관절·에일러론·피토 (오른쪽만) 포함. 상자는 check_fold 값',
             깨지기_쉬운곳=['에일러론 뒷전', '에일러론 혼·서보 팔 (밑면으로 약 11 mm)', '날개 끝', '리프트 모터 (붐 끝, 접으면 날개 앞뒤로)', '뿌리 커넥터 (수)·맞춤 핀 Ø10', '피토관 (오른쪽, 앞전 앞으로 약 84 mm)'], 받침_제안='날개 밑면 두 곳 (스파 자리) — 모터가 바닥에 닿지 않게'),
        dict(이름='V 판 (고정판 + 러더베이터 + 카본관 Ø10 + 맞춤 봉 Ø4 + 서보)', 개수=2, 상자_mm=fo['크기 V 판 오른쪽 (고정판+러더베이터+관, 뗀 것)'], 무게_g=W['V 판'],
             비고='뿌리 면에서 카본관 약 33 mm, 맞춤 봉 13 mm, 서보 플러그 (암) 6.5 mm 가 튀어나옴 (상자에 포함)',
             깨지기_쉬운곳=['러더베이터 뒷전 (얇음)', '뿌리 면의 서보 플러그 하우징 (6.5 mm 튀어나옴)', '맞춤 봉 Ø4 끝', '밑면으로 나온 서보 팔·막대·혼 (약 10 mm)'], 받침_제안='판을 눕혀 뿌리·끝 두 곳 받침, 플러그 쪽에 홈'),
        dict(이름='날개 안쪽 스파 Ø20/18', 개수=1, 상자_mm=[round(2*p['sparEnd'], 1), 20, 20], 무게_g=W['스파'], 비고='카본관 (접착 안 함)', 깨지기_쉬운곳=['관 끝 (눌림)']),
        dict(이름='리프트 프롭 18인치 (P18×6.1)', 개수=4, 상자_mm=[457, 50, 20], 무게_g=round(W['리프트 프롭'], 1), 비고='폭·높이는 추정 (허브 둘레)', 깨지기_쉬운곳=['날 끝', '뒷전']),
        dict(이름='앞 프롭 APC 10×7E + 스피너 Ø60', 개수=1, 상자_mm=[254, 60, 40], 무게_g=W['앞 프롭+스피너'], 비고='떼서 보관한다고 가정 [확인 필요]. 폭·높이 추정', 깨지기_쉬운곳=['날 끝']),
        dict(이름='다리 앞 한 벌', 개수=1, 상자_mm=LB, 무게_g=W['다리 앞'], 비고='눕혀 잰 크기 (12-24 카본 ⊓ 틀, 발캡 포함). 나사 4개 (M3x20) 풀어 뗌', 깨지기_쉬운곳=['다리 관 (옆으로 누르지 않기)']),
        dict(이름='다리 뒤 한 벌', 개수=1, 상자_mm=LB, 무게_g=W['다리 뒤'], 비고='위와 같음', 깨지기_쉬운곳=['위와 같음']),
        dict(이름='배터리 6S 5200', 개수=1, 상자_mm=[160, 50, 50], 무게_g=W['배터리'], 비고='크기 추정 (칸 170×50×50, 셈은 160). LiPo 는 불연 가방에 따로', 깨지기_쉬운곳=['리드선·커넥터']),
    ]
    out = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), src='tools/storage_parts.py: results_2m/cg_2m.json items + check_fold_2m.json + vtail/make_v3 도형',
               전체무게_g=tot, 나눈무게합_g=round(sum(q['무게_g']*q['개수'] for q in P)+W['폰'], 1), 폰_g=W['폰'], 폰='보관 때 뺌 (사용자 폰)',
               보관_길이_전후_mm=dict(전_몸통_꼬리=fo['크기 몸통+꼬리'], 후_몸통_꼬리관_블록=fo['크기 몸통+꼬리관+가운데 블록 (V 판 뗌, 12-23)'], 후_코모터포함=bb, 날개묶음=fo['크기 날개 한쪽 + 팔 접음 (프롭 뗌)']),
               부품=P, 참고='상자 = 축 맞춘 외곽 (mm). 무게 = 출력물은 3mf 순무게, 구입품은 사양서 / 추정 (cg_2m.json src). 측정 아님.')
    js = json.dumps(out, ensure_ascii=False, indent=1); f = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT/'results_2m/storage_parts.json'; f.write_text(js, encoding='utf8')
    for q in P: print(q['개수'], 'x', q['상자_mm'], q['무게_g'], q['이름'])
    print('합', out['나눈무게합_g'], '/ 전체', tot)
if __name__ == '__main__': main()
