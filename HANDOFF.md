# HANDOFF: 다른 컴퓨터에서 이어 하기 (2026-12-20)

이 기체 = 0.75배 트윈붐 VTOL (날개폭 1425 mm). 0.75 v3 가 기준이다.

## 1. 새 컴퓨터 준비
1. `git clone https://github.com/gyumingim/vtol-design-lab.git` (작업 중인 코드는 아래 3절의 브랜치에 있음)
2. 입력 STL 복사: `inputs/출력_STL_075_v3_src`, `inputs/출력_STL_075_v2` → `~/Desktop/` 에 같은 이름으로.
   도구들이 `~/Desktop/출력_STL_075_v3_src` 를 읽는다 (`tools/make_v3.py` 9행).
3. 출력 STL·3mf: GitHub Release `outputs-v3-2026-12-20` 의 zip 을 `~/Desktop/출력_STL_075_v3/` 에 풀기.
   지금 출력 폴더 상태 (commit 0d3cbd4 로 만든 것). 다시 만들려면 `python tools/make_v3.py` 등 (`V3_STL_REPORT.md` 참고).
4. Python: manifold3d, trimesh, numpy, scipy, shapely. 3mf 만들기는 Bambu Studio CLI (`tools/make_3mf.py`).
5. 3D 보기: `cd v3_3d && python -m http.server 8797` → http://127.0.0.1:8797/ (`scene.glb` 는 `python tools/scene_v3.py` 로 만듦, git 에 없음)

## 2. 끝난 것 (main, push 됨)
- 붐을 앞·뒤로 나누고 100 % PLA 허브 (`c3c4cf3`), 꼬리관 속 배선, 오른쪽 날개 피토관 (Matek ASPD-4525)
- 접이 붐 관절 4개 (NEM DIY-TFM2530MM 기준, `0d3cbd4`), 3D 보기 접기 버튼
- 스파 810 mm 는 접착 안 함 (뺄 수 있음)
- 자세한 값: `V3_STL_REPORT.md` 7h~7k, 출력 폴더 `읽어보기.txt`

## 3. 하다 멈춘 것: 브랜치 `wip/hub-fix-rootconn` (검증 안 됨, 출력 파일 안 만듦)
독립 검사 (12-19) 결과를 고치던 중 컴퓨터가 꺼짐.
- [ ] 허브 보강: 선 방 45도 천장, 모서리 R3.5, 조임 틈 끝 둥근 구멍, 귀 뿌리 살 (`tools/make_v3.py` 일부 고침)
- [ ] 허브 나사: 인서트 자리 깊이, M3x20 로 5 mm 넘게 물림 (`tools/check_v3.py` 검사 추가함)
- [ ] 허브 강도: 격자 1.2 / 0.9 mm 에서 다시 (`tools/hub_fea.py` 에 2 mm 평균값 추가함). 지금 말할 수 있는 값 = 100 % 추력 안전율 약 1.7 (수렴 안 함), 80 % 약 2.4
- [ ] 날개 뿌리 자동 커넥터 (사용자 결정): VTOL MPX 9+2 (JX-9). 몸통 = 암, 날개 = 수, 바꿀 수 있는 꽂이. `tools/rootconn.py` 시작만 함. 날개 조각 1·몸통 조각 2 가 바뀜
- [ ] 모터선 연장 16 AWG 약 3.9 m (MN501-S 선 150 mm 뿐), 12 AWG 한 쌍을 ESC 2개로 나누는 법
- [ ] 6S 배터리 크기 (153x45x34 는 755 g 6S 로는 말이 안 됨): 실제로 들어가는 최대 크기 다시
- [ ] `읽어보기.txt` 모순 (폰 앞 끝 61.7 vs 37, 전선 길 O10 → O12), 관절 고정법 (리벳 4개, 판매처에 물어볼 것)
- [ ] 고친 뒤: 검사 다시, 3mf 다시, 독립 검사, 커밋·push

## 4. 출력 순서 (사용자에게 알린 것)
- 지금 뽑아도 됨: `PLA_0` 클램프 시험대 + `PETG_0` (먼저), `PETG_1`, `PLA_3`
- 기다림: `PLA_5` 허브 (고친 뒤 1개만 먼저), `PLA_2` 날개, `PLA_1` 몸통 (커넥터·배터리 정한 뒤), 피토 부품 (산 피토를 잰 뒤)
- 비행 금지: 접이 관절 하중 시험 (모터 자리에 7 kg 1분, 4개 모두) 전까지

## 5. 지켜야 할 것
- 사용자 모터 = T-Motor MN501-S KV360 x4 (이미 있음), 프롭 18" 고정. 부품을 바꾸기 전에 가진 것인지 물을 것
- 리프트 스로틀 상한 80 %. 출력 폴더 `출력_STL_075_v2` 는 건드리지 않음. 프린터로는 아무것도 안 보냄
- 커밋은 자기 파일만 경로로, force push 금지. 작업 단위마다 바로 push (사용자 12-20: 컴퓨터가 꺼져도 바로 이어 하게)
