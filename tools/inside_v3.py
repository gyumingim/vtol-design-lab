"""v3 내부 배치 (보기용) -> v3_3d/inside.json. 좌표 = 페이지 mm (진짜 코끝 = x -63.75). CG_075_V3_REPORT 8 절 ①~⑤ 배치.
크기·위치에 '추정' 이 붙은 것은 실물 미확인."""
import sys, pathlib, json, datetime, numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import v3_params, make_boom_mounts as BM, fold as FO, make_v3 as MV
p = v3_params.read(); N = p['plugDX']            # 진짜 코끝 (페이지 x)
R = lambda xr: xr+N                               # 코끝에서 mm -> 페이지 x
L, W, H = p['bat']; Y, BZ = p['boomY'], p['boomZ']
def box(name, g, w, xc, size, yc=0.0, z0=0.0, note=''):
    return dict(name=name, g=w and g, w=w, x=R(xc), y=yc, z0=z0, size=size, xr=xc, note=note)
B = []; import trimesh; SY = float(trimesh.load(next(MV.SRC.glob('04_*+Y*'))).bounds[:, 1].mean())      # 에일러론 서보 y (04 음수에서)
BA, EC = MV.BAT, MV.ELEC; TR = MV.TRIM; BX = TR['x']+TR['L']/2-N; PX = BA['x0']+BA['pack']+3+73.5-N      # 12-20: 코끝 기준 가운데 (배터리 = 칸 앞 끝에 붙인 160 mm 짜리, 폰 = 그 뒤 3 mm)
B.append(box(f"배터리 6S {TR['L']:.0f}×{TR['W']:.0f}×{TR['H']:.0f} (앞뒤 {TR['xmax']-TR['xmin']:.1f} mm 조절, 그림 = 맨 앞)", '#3d7bd9', TR['g'], BX, [TR['L'], TR['W'], TR['H']], z0=BA['z0'], note='12-24: 끈 다리는 그대로, 배터리를 끈 밑에서 밀어 무게중심을 맞춤. 넣고 뺄 때는 약 9 mm 뒤로 당긴 뒤 위로'))
B.append(box('폰 Galaxy S24', '#222', 177, PX, [147, 70.6, 7.6], z0=17.63, note='기록·항법용 (자세 제어에 안 씀). 받침 48'))
import avionics as AV      # 12-25 기성 비행 제어기·전원 부품
for n_, (m_, g_, s_) in AV.boxes().items(): q_ = m_.bounding_box(); B.append(box(n_, '#1f8a70' if 'Pixhawk' in n_ else '#e08a1e', g_, (q_[0]+q_[3])/2-N, [round(q_[k+3]-q_[k], 1) for k in range(3)], yc=(q_[1]+q_[4])/2, z0=q_[2], note=s_+(' [확인 필요]' if '추정' in n_ or '추정' in s_ else '')))
q_ = AV.rangef(MV.man(trimesh.load(next(MV.SRC.glob('02_*+Y*')))))[0].bounding_box(); B.append(box('거리 센서 TFmini-S (오른쪽 날개 밑)', '#8e44ad', 5, AV.RF['x']-N, [round(q_[k+3]-q_[k], 1) for k in range(3)], yc=AV.RF['y'], z0=q_[2], note='피토 칸 덮개 밑에 접착. 땅까지 높이'))
XT = MV.BCON; B.append(box('배터리 커넥터 AS150U 한 쌍', '#555', 0, XT['x0']+XT['L']/2-N, [XT['L'], XT['W'], XT['H']], z0=XT['z0'], note='12-25 윗뚜껑 바깥. 여기서 뽑아 전원을 끊음 (제조사 도면, 끼운 길이는 어림). 무게는 전선 줄에'))
B.append(box('GPS + 나침반 M9N', '#9b59b6', 16, 476, [34, 28, 11], z0=41, note='몸통 받침판 (원래 자리, 판 위 z 41). ④ (300 으로 옮김) 안 함 → 무게중심 +1.2 mm (추정). 전원선과 멀어 나침반에 유리'))
B.append(box('앞 ESC (트랙터)', '#c0392b', 35, MV.FESC['x0']+MV.FESC['L']/2-N, [MV.FESC['L'], MV.FESC['W'], MV.FESC['H']], yc=MV.FESC['y0']+MV.FESC['W']/2, z0=MV.FESC['z0'], note='크기 추정 (6S ESC 미정). 12-24: 왼쪽 옆벽으로 옮김 (예전 가운데 자리는 배터리와 겹쳤음)'))
for s in (1, -1):
    sd = '오른쪽' if s > 0 else '왼쪽'
    B.append(box(f'리프트 ESC 앞 {sd}', '#c0392b', 26, BM.ESC_X[0]-N, BM.ESC, yc=s*(Y+BM.M.HUB['escY']), z0=BZ+BM.FLOOR-BM.ESC[2], note='허브 앞쪽 밑, 타이 2개. Air 40A 크기'))
    B.append(box(f'리프트 ESC 뒤 {sd}', '#c0392b', 26, BM.ESC_X[1]-N, BM.ESC, yc=s*(Y+BM.M.HUB['escY']), z0=BZ+BM.FLOOR-BM.ESC[2], note='허브 뒤쪽 밑, 타이 2개'))
    B.append(box(f'에일러론 서보 {sd}', '#16a085', 20, 316.65, [25, 14, 13], yc=s*SY, z0=64.4, note='날개 서보 주머니'))
B.append(box('대기속도 센서 4525 (오른쪽만)', '#8e44ad', 4, 165.75-N, [17.5, 18, 10.5], yc=615.5, z0=69.3, note='날개 조각 4 밑 칸 (덮개 27_). 보드 크기는 사진 추정'))
B.append(box('피토관', '#2c3e50', 10, 90-N, [60, 4, 4], yc=645, z0=72, note='앞전 앞으로 84 mm (추정). 꽂이 26_'))
import vtail as VTL; V_ = VTL.VT; sw_ = V_['srv']; uc_ = VTL.XL+V_['srvP'][1]*V_['c']+sw_[2]/2; wc_ = V_['sJ']+V_['srvP'][0]+sw_[0]/2      # 12-23 V 꼬리: 판마다 서보 1개 (기울어진 서보를 감싼 상자)
for s_, sd_ in ((1, '오른쪽'), (-1, '왼쪽')):
    c_ = VTL.at(s_, uc_, 0, wc_); B.append(box(f'꼬리 서보 KST X08 {sd_} V 판', '#16a085', 8, c_[0]-N, [sw_[2], 23, 22], yc=float(c_[1]), z0=float(c_[2])-11, note='V 판 뿌리 조각 밑면 주머니 (테이프로 덮음). 러더베이터 = 승강+방향 섞음 (V 꼬리 믹싱)'))
CGJ = json.loads((pathlib.Path(__file__).resolve().parent.parent/'results_2m'/'cg_2m.json').read_text(encoding='utf8'))['chosen']; MT, CG, AFT = CGJ['무게g'], CGJ['CG'], CGJ['뒤한계']      # 12-20 날개폭 2000: tools/cg_2m.py 결과 (실제 슬라이스 무게)
for s_, sd_ in ((1, '오른쪽'), (-1, '왼쪽')): B.append(box(f'붐 앞 끝 무게추 {sd_}', '#7f8c8d', CGJ['무게추g']/2, CGJ['무게추x'], [12, 20, 20], yc=s_*p['boomY'], z0=p['boomZ']-10, note='앞 붐 관 끝 속에 접착 (모터 19 mm 앞). 조립 뒤 저울로 재서 맞춤'))
print('무게', round(MT))
print('무게중심', round(CG, 1))
out = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), src='v3_params + results_2m/cg_2m.json',
           noseX=N, spar=p['sparX'], cg=R(CG), cgTxt=f'{CG:.0f} (날개폭 2000, 실제 슬라이스 무게 + 구입품 추정, 전체 {MT/1000:.2f} kg)', cgBand=[R(AFT-22), R(AFT-5)], cgBandTxt=f'목표 {AFT-22:.0f}~{AFT-5:.0f}', aftLimit=R(AFT), aftTxt=f'뒤 한계 {AFT:.0f}', boxes=B)
pathlib.Path(__file__).resolve().parent.parent.joinpath('v3_3d', 'inside.json').write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding='utf-8')
print('ok', len(B))
