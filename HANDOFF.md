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

## 3. 하다 멈춘 것: 브랜치 `wip/hub-fix-rootconn` (12-20 이어 하는 중, main 에 안 합침)
진행 기록 (12-20, 다음 사람은 여기부터):
- [x] 허브 보강 코드 확인 (make_v3: 45도 천장, R3.5, 틈 끝 둥근 구멍 R2.5, 귀 뿌리). 날개 주머니는 그대로 → 날개 STL 은 허브 때문에 안 바뀜
- [x] `hub_fea.py` 하중 고침 (합힘이 ±15 % 틀렸음 → 정확히 T, 입구 모멘트도 맞음) `38fc3ca`. 가장 센 자리 출력 추가
- [ ] 허브 FEA 1.2 / 0.9 / 0.75 mm (돌리는 중, 결과는 V3_STL_REPORT 7l 에 적을 것)
- [ ] 허브 나사: M3x20 + 인서트 M3x5.7, 물림 5.7 (check_v3 검사 있음) → 결과 확인
- [ ] 뿌리 커넥터 JX-9: check_v3 끝에 겹침·끼우는 길·살·차례 검사 추가함 (아직 안 돌림). 전선 길 검사를 커넥터 뒤에서 시작하게 고침
- [ ] 배터리: `tools/battery_env.py` (새) 로 들어가는 가장 큰 상자 찾는 중 (155x50x50 까지 길 있음, 확인 중)
- [ ] 3mf: `make_3mf.py` PLA_2 판 5 좌우 나눔, PLA_5 허브 하나씩 + 커넥터 꽂이 28 추가 (아직 안 슬라이스)
- [ ] 모터선 연장, 읽어보기 모순, 관절 리벳, 보고서 7l, 무게중심, 3D 보기 → 아직
- 작업 폴더 (임시): 출력은 아직 Desktop 에 안 씀. 다 되면 `python tools/make_v3.py` 로 Desktop\출력_STL_075_v3 에 쓰고 예전 것은 `_전_허브보강_12-20` 에

## 4. 출력 순서 (사용자에게 알린 것)
- 지금 뽑아도 됨: `PLA_0` 클램프 시험대 + `PETG_0` (먼저), `PETG_1`, `PLA_3`
- 기다림: `PLA_5` 허브 (고친 뒤 1개만 먼저), `PLA_2` 날개, `PLA_1` 몸통 (커넥터·배터리 정한 뒤), 피토 부품 (산 피토를 잰 뒤)
- 비행 금지: 접이 관절 하중 시험 (모터 자리에 7 kg 1분, 4개 모두) 전까지

## 5. 지켜야 할 것
- 사용자 모터 = T-Motor MN501-S KV360 x4 (이미 있음), 프롭 18" 고정. 부품을 바꾸기 전에 가진 것인지 물을 것
- 리프트 스로틀 상한 80 %. 출력 폴더 `출력_STL_075_v2` 는 건드리지 않음. 프린터로는 아무것도 안 보냄
- 커밋은 자기 파일만 경로로, force push 금지. 작업 단위마다 바로 push (사용자 12-20: 컴퓨터가 꺼져도 바로 이어 하게)
