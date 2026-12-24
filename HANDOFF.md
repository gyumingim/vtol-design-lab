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

## 3. 브랜치 `wip/hub-fix-rootconn` (12-20, 다 함. main 에 안 합침 → 독립 검사 뒤에)
- [x] 허브 보강 (45도 천장, R3.5, 틈 끝 둥근 구멍, 귀 뿌리). 날개 주머니 그대로
- [x] `hub_fea.py` 하중 합힘 고침 (예전 ±15 % 틀림), 격자 1.2 / 0.9 / 0.75 / 0.6. 결과 = V3_STL_REPORT 7l
- [x] 허브 나사 M3x20 + 인서트 M3x5.7 (물림 5.7, check_v3)
- [x] 뿌리 커넥터 JX-9 (`rootconn.py`, STL 28_ 2종), 검사 (겹침·끼우는 길·놂·살·차례·나사 살). 신호 길 y 70 부터
- [x] 모터선 연장 16 AWG 3.9 m, 12 AWG 를 ESC 2개로 (읽어보기)
- [x] 배터리 칸 170x50x50 (`battery_env.py`), 자리 임시 (`make_v3.BAT/ELEC`). 폰을 먼저 빼야 배터리가 나옴
- [x] 무게중심 5.94 kg / 273.3 mm (추정, 목표보다 1.3 뒤) — CG_075_V3_REPORT 9 절
- [x] 읽어보기 모순 (폰 자리, O10→O12), 관절 리벳 4개·O3 구멍 (판매처에 물을 것)
- [x] 3mf: PLA_0·1·2·5 다시 슬라이스 (허브 하나씩, 날개 5 좌우 따로, 커넥터 꽂이)
- [x] check_v3 307 OK / 0 FAIL, check_fold 13 OK / 0 FAIL (12-20)
- [ ] 독립 검사 (main 세션이 함) → 그 뒤 main 에 합칠지 결정
- 출력: Desktop\출력_STL_075_v3 (예전 것은 그 안 `_전_허브보강_12-20`). 3D 보기 scene.glb 다시 만듦 (git 에 없음)

## 4. 출력 순서 (12-20)
- 지금 뽑아도 됨: `PLA_0` 클램프 시험대 + `PETG_0` (먼저), `PETG_1`, `PLA_3`
- 그다음 (독립 검사 뒤): `PLA_5` 판 1 허브 오른쪽 하나 → 관·인서트·M3x20 맞춰 봄. `PLA_5` 판 3 커넥터 꽂이 → 산 JX-9 에 맞춰 봄
- 기다림: `PLA_1` 몸통·`PLA_2` 날개 (JX-9 실물 치수 확인 뒤), 피토 부품 (산 피토를 잰 뒤)
- 비행 금지: 접이 관절 하중 시험 (모터 자리에 7 kg 1분, 4개 모두) 전까지

## 5. 지켜야 할 것
- 사용자 모터 = T-Motor MN501-S KV360 x4 (이미 있음), 프롭 18" 고정. 부품을 바꾸기 전에 가진 것인지 물을 것
- 리프트 스로틀 상한 80 %. 출력 폴더 `출력_STL_075_v2` 는 건드리지 않음. 프린터로는 아무것도 안 보냄
- 커밋은 자기 파일만 경로로, force push 금지. 작업 단위마다 바로 push (사용자 12-20: 컴퓨터가 꺼져도 바로 이어 하게)


## 6. 브랜치 `wip/span-2000` (12-20, 사용자 결정: 날개폭 2000 mm)
작업 폴더 = `vtol-design-lab-2m` (git worktree). 입력 = Desktop\출력_STL_075_v4_2m_src (+ `inputs/`), 출력 = Desktop\출력_STL_075_v4_2m. 보고서 = `SPAN_2000_REPORT.md`
- [x] 1 꼬리·스파·균형 고름: 꼬리 70×15 / 36×17.5 / 자리 133.5 (설계 cm), 스파 안쪽 그대로·바깥 497 mm. `fuselage.html` 기본값 바꿈
- [x] 2 입력 STL·부품 다시 만들기 (날개 5조각 그대로, 경계 193.5 / 369.3 / 560 / 780 / 1000)
- [x] 3 check_v3 312 항목 실패 0, check_fold 실패 0, hub_fea 예전과 같은 값, 슬라이스 완료, 무게중심 284.2 mm (무게추 40 g) / 6.41 kg
- [x] 4 보고서, 3D 보기 (scene.glb 는 git 에 없음)
- [x] 독립 검사 지적 6가지 고침 (보고서 8절): 수직 꼬리 281 × 142.5 (Vv 0.0334), 몸통 3·4 벽 2줄, 7075 봉·끝 고리 자리, 피토 벽 1.31, 06~17 STL 정리, 관 길이 검사. 지금 값: 6.55 kg, 무게중심 281.7, 무게추 60 g × 2. check_v3 332 항목 실패 0 (위 3번 줄 값은 고치기 전)
- [x] 12-21 앞코 위아래 대칭 + 추력축 56.25 → 43.1 mm (보고서 11절): `fuselage.html` noseTop `sym` 기본, pushClr 4.1875 (다리 그대로). 몸통 1·2·이음고리 1-2·19 플러그, PLA_1·PETG_1 다시 슬라이스. check_v3 332 실패 0, check_fold 실패 0. 무게중심 높이 약 54 mm (`tools/cg_z_2m.py`, 추정) → 축이 약 10 mm 아래. 예전 '9 mm 위' 는 틀린 값 (실제 2 mm 위였음). 바뀌기 전 = 출력 폴더 `_전_추력선_12-21`
- 남은 일: 사용자 확인 → 관·출력 (순서 = 보고서 9절). main 에는 아직 안 합침. 이 기계에서 `make_v3` 등의 기본 출력 폴더는 v4_2m (환경변수 `VTOL_OUT` 으로 바꿈)
- 다른 PC 에서 이어 하기: `inputs/출력_STL_075_v4_2m_src` 를 바탕화면으로 복사 → `python tools/make_v3.py` → `python tools/check_v3.py` → `python tools/make_3mf.py <출력 폴더> <3mf 폴더>` → `python tools/weigh_2m.py <PLA_1·PLA_2·PLA_3 이 든 폴더> results_2m/weights_2m.json` → `python tools/cg_2m.py` → `python tools/inside_v3.py`, `python tools/scene_v3.py`

- 12-21 사용자 결정: 대칭 코 (축 43.1 mm) 그대로 둠. 배터리·폰 자리 바꾸기 안 함 (무게중심 약 13 mm 뒤로, 무게추 약 200 g 더 필요해서, 추정).
- 12-21 날개폭별 비교 1400~2200 (`tools/span_sweep.py` → `results_2m/span_sweep.json`, 그림 `tools/span_sweep_page.py` → `v3_3d/span_sweep.html`): 2000 그대로가 가장 좋음. 검산 예전 1425 (5.94 kg·59/77 km/h·7.4 분·T/W 3.13) 와 2000 (6.55 kg·53/69·6.4 분·무게추 120 g) 그대로 나옴. 고정익 L/D·시간은 추정
- 12-23 3D 보기 `v3_3d/index.html` 에 "날개 떼기" 버튼: 단계 6개 (뒤 뚜껑 → 폰 → 배터리 → 레버 115° → 날개 420 mm → 스파 900 mm) 무한 반복, 다음/이전 버튼, 떼기/끼우기. 배터리·폰 = inside.json 상자, 핀 Ø10 = 원통 (scene.glb 에 없음). 레버 축 = M3 볼트 (핀 아래 28.5)
- 12-23 배터리 윗뚜껑 (사용자 A안, 보고서 12절): 코 뒤 ~ 스파 통 앞 윗면 = 뚜껑 (앞 혀 + 뒤 자석 Ø6×3 2쌍). 배터리 위로 곧게 뺌 (폰 안 건드림, 바닥 그대로). 전장 상자 → 오른쪽 옆벽. 끈 다리 2개. 바뀐 STL 01 몸통 1·2·고리 1-2 + 새 29·30, PLA_1 판 1·2·4 다시 + 판 5 새로. check_v3 355 실패 0, check_fold 실패 0. 무게 6592.7 g, 무게중심 281.1, 정적 여유 12.2 %. 날개 떼기 애니메이션: 윗뚜껑 → 배터리 위로 → 뒤 뚜껑 → 레버 → 날개 → 스파 (폰 단계 없앰). 바뀌기 전 = 출력 폴더 `_전_배터리뚜껑_12-23`
- 12-23 **V 꼬리 + 떼는 꼬리** (사용자 "꼬리 V형으로", "날개처럼 분리해서 가운데 부분은 꽂아서 보관", 보고서 13절): ∩ 꼬리 → V 42°, 시위 140, 판 340 (투영 Vh 0.580 / Vv 0.0533, AVL 중립점 305.96 → 309.24). 판은 가운데 블록에서 판 길이 방향으로 곧게 빼서 뗌 (카본관 Ø10/8 + 봉 Ø4 + 혀 + 접시머리 M3×12 1개, 판 구멍 0.3 mm 비낌 = 쐐기, 서보 플러그가 마지막에 꽂힘). 블록 + 꼬리관 (Ø22/20 × 428) 은 몸통에 붙인 채 보관 → 몸통 묶음 999 × 105 × 92, V 판 333 × 140 × 14 ×2.
  코드: `tools/vtail.py` (형상·자리, VT 값), `tools/check_vtail.py` (check_v3 가 부름), `tools/vtail_aero.py`, `tools/vtail_strength.py`, `tools/storage_parts.py` (→ `results_2m/storage_parts.json`, 보관통 담당이 읽음). 바뀐 STL 11 (블록), 12 (고정판 4조각), 13 (러더베이터 4조각), 예전 11~18 은 출력 폴더 `_전_V꼬리_12-23`. 몸통 4 벽 3줄 (PLA_1 판 4), PLA_3 판 2·3·4 새로. 무게 6661.8 g, 무게중심 283.7, 무게추 140 g, 정적 여유 12.5 % (95 % 뒤쪽에서 한계까지 4.3 mm). check_v3 395 실패 0, check_fold 실패 0. 3D 보기 "날개·꼬리 떼기" 8단계 (7 나사, 8 판 빼기)
- 12-23 **보관통** (보고서 14절): PLA 격자 벽 상자 1050 × 735 × 251 + 받침·끈, 판 74 장 2099 g 103 시간 (슬라이서). `tools/storage_case.py` (→ `results_2m/storage_case.json`, Desktop\출력_STL_보관통, `v3_3d/storage.html`). 겹침 0. 배터리는 따로
- 12-24 **이음 계산 + 배터리 조절 + 바깥 스파 Ø14/12** (보고서 15절, 사용자 승인): 몸통 1-2 이음은 보강 안 함 (접착 안전율 2.4, PLA 1.9, 하드 랜딩 8 g 가정, `tools/joint12_strength.py`). 배터리 157×44×43·710 g 이 앞뒤 11.5 mm (`make_v3.TRIM`), 앞 ESC 왼쪽 옆벽 (`FESC`), 무게추 150 g. 무게 6665.7 g, 무게중심 282.5 (뒤 한계까지 10.4, 95 % 5.7 mm), 호버 6.0 분 (5000 mAh). 바깥 스파 Ø14/12 + 봉 Ø12 7075 (3.8 g 148 MPa, `results_2m/spar_choice.json`). 이제 안쪽 스파 189 / 200 MPa 가 가장 빠듯함. 다시 뽑을 STL: 날개 3·4·5 좌우, 21 부싱, 27 덮개. check_v3 398 실패 0, check_fold 실패 0. 독립 검사 안 받음. 바뀌기 전 = 출력 폴더 `_전_굵은스파_12-24`
