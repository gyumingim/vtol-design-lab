"""v3 내부 배치 (보기용) -> v3_3d/inside.json. 좌표 = 페이지 mm (진짜 코끝 = x -63.75). CG_075_V3_REPORT 8 절 ①~⑤ 배치.
크기·위치에 '추정' 이 붙은 것은 실물 미확인."""
import sys, pathlib, json, datetime, numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import v3_params, make_boom_mounts as BM, fold as FO
p = v3_params.read(); N = p['plugDX']            # 진짜 코끝 (페이지 x)
R = lambda xr: xr+N                               # 코끝에서 mm -> 페이지 x
L, W, H = p['bat']; Y, BZ = p['boomY'], p['boomZ']
def box(name, g, w, xc, size, yc=0.0, z0=0.0, note=''):
    return dict(name=name, g=w and g, w=w, x=R(xc), y=yc, z0=z0, size=size, xr=xc, note=note)
B = []
B.append(box('배터리 6S (칸 153×45×34)', '#3d7bd9', 755, 132, [L, W, H], z0=p['batZ0']+3, note='① 28 mm 앞으로, 밑 3 mm 띄움. 6S 실물 크기 미확인 (보통 두께 45~55)'))
B.append(box('폰 Galaxy S24', '#222', 177, 288, [147, 70.6, 7.6], z0=17.63, note='② 배터리 뒤, 보스 높이. 받침 STL 아직 없음'))
B.append(box('전장 4개 (STM32·분배판·BEC·수신기)', '#e08a1e', 95, 130, [100, 50, 15], z0=62, note='③ 배터리 위 천장. 12-19 접이 관절 무게 때문에 40 mm 더 앞으로. z 62 아래로 내려오면 배터리 못 뺌'))
B.append(box('GPS + 나침반', '#9b59b6', 35, 476, [50, 50, 15], z0=41, note='몸통 받침판 (원래 자리, 판 위 z 41). ④ (300 으로 옮김) 안 함 → 무게중심 +1.2 mm (추정). 전원선과 멀어 나침반에 유리'))
B.append(box('앞 ESC (트랙터)', '#c0392b', 35, 93, [50, 30, 12], z0=49.5, note='위치·크기 추정 (6S ESC 미정)'))
for s in (1, -1):
    sd = '오른쪽' if s > 0 else '왼쪽'
    B.append(box(f'리프트 ESC 앞 {sd}', '#c0392b', 26, BM.ESC_X[0]-N, BM.ESC, yc=s*(Y+BM.M.HUB['escY']), z0=BZ+BM.FLOOR-BM.ESC[2], note='허브 앞쪽 밑, 타이 2개. Air 40A 크기'))
    B.append(box(f'리프트 ESC 뒤 {sd}', '#c0392b', 26, BM.ESC_X[1]-N, BM.ESC, yc=s*(Y+BM.M.HUB['escY']), z0=BZ+BM.FLOOR-BM.ESC[2], note='허브 뒤쪽 밑, 타이 2개'))
    B.append(box(f'에일러론 서보 {sd}', '#16a085', 20, 316.65, [25, 14, 13], yc=s*446.2, z0=64.4, note='날개 서보 주머니'))
B.append(box('대기속도 센서 4525 (오른쪽만)', '#8e44ad', 4, 165.75-N, [17.5, 18, 10.5], yc=615.5, z0=69.3, note='날개 조각 5 밑 칸 (덮개 27_). 보드 크기는 사진 추정'))
B.append(box('피토관', '#2c3e50', 10, 90-N, [60, 4, 4], yc=645, z0=72, note='앞전 앞으로 84 mm (추정). 꽂이 26_'))
B.append(box('꼬리 서보 2개', '#16a085', 16, 920, [24, 12, 30], z0=77, note='꼬리 페어링 안'))
HUBG, RINGG = 2*155.2, 4*4.95      # 100 % 부피 값
ADD = [(95, 130, 170), (755, 132, 135), (35, 476, 300), (52, BM.ESC_X[0]-N, -81), (52, BM.ESC_X[1]-N, 350)]      # (g, 새 자리, 예전 자리)
NEW = [(HUBG, 222-N), (-60.8, 182.6-N), (RINGG, 223-N), (-7.4, 223-N), (4+10+4+9+12, 150-N), (45, 264)]+[(2*(FO.J['g']-FO.J['mid']*np.pi/4*(25**2-23**2)*1.55e-3), x-N) for x in FO.XH]      # 허브 - 예전 안장 (CG 표 60.8 g), 관 고리, 짧아진 붐 관, 피토 (보드·관·튜브·선·꽂이, 추정), 날개 슬라이스 무게 늘어난 만큼, 접이 관절 4개 (82 g, 줄어든 붐 관 뺌)
MT = 5180+sum(g for g, _ in NEW); CG = (268.1*5180+sum(g*(a-c) for g, a, c in ADD)+sum(g*x for g, x in NEW))/MT; print('무게', round(MT))
print('무게중심', round(CG, 1))
out = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), src='v3_params + CG_075_V3_REPORT 8 절',
           noseX=N, spar=p['sparX'], cg=R(CG), cgTxt=f'{CG:.0f} (계산 268.1 + GPS·ESC 자리 + 허브·피토·접이 관절, 전체 {MT/1000:.2f} kg, 추정)', cgBand=[R(261), R(272)], aftLimit=R(283.3), boxes=B)
pathlib.Path(__file__).resolve().parent.parent.joinpath('v3_3d', 'inside.json').write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding='utf-8')
print('ok', len(B))
