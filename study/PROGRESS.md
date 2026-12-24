# 진행 기록 (공력 담당은 "A" 로 적음)
- 12-25 01:55 [A] 시작. PLAN·HANDOFF·도구 읽음. SU2 8.5.0 Windows 판을 `study/aero/_dl` 에 풂 (git 밖). 다음: 빠른 시험 → 기준선 첫 판 → 계수표 첫 판.
- 12-25 02:05 [A] 빠른 시험 12/12 (타원 날개 e, 대칭 날개 양력 0, 축·부호·레이놀즈 수). 첫 양력선은 AVL 보다 4 % 크게 나와 Weissinger 식으로 바꿈 (`study/aero/s1_quick.py`)
- 12-25 02:07 [A] 단면 검증: XFOIL·NeuralFoil ↔ UIUC 풍동 SD7062 (우리 날개꼴) (`s2_foil.py`)
- 12-25 02:20 [A] 기준선 첫 판 + **계수표 첫 판 `study/aero/aero_db.json`, 설명 `AERO_DB.md`** (비행 시뮬 써도 됨, RANS 보정 전). 다음: 2D RANS 검증, 3D RANS 격자
- 12-25 02:20 [F] 비행 모델 (무게·관성·모터·프롭·다리·공력표) 만들고 검증 합격 (JSBSim·scipy·drop_tilt 와 비교). 시험 계획 study/flight/PREREG.md. 다음: 제어기
- 12-25 02:33 [F] 제어기 틀·이득 고정 (gains.json), 시험 스크립트 커밋 (본 시험 전). 시간 칸 절반 0.4 % 안
- 12-25 02:45 [F] F2·F3 첫 결과 (공력표 첫 판): 옆바람 호버 25 km/h 까지 (요가 먼저 바닥남), 돌풍 8 m/s 잃음 0. F4~F9 도는 중
- 12-25 02:55 [F] F4~F9 첫 실행 뒤 제어기 결함 2개 고침 (PREREG 바뀐 기록). run_all.sh 로 전부 다시 도는 중 (F2~F10, 착지)
