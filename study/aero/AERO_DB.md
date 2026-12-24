# aero_db.json 설명 (비행 시뮬용)

계산 + 문헌 값이고 **우리 기체를 잰 값이 아님**. 만드는 법: `python s3_cal.py && python s4_baseline.py && python s6_db.py`. 같은 모델을 직접 부르려면 `aero_model.total(alpha, beta, V, (p,q,r), ail, ele, rud)`.

| 항목 | 뜻 |
|---|---|
| `meta` | 기준 넓이·길이, 축, 조종 부호, 합치는 법, 안 들어간 것, 믿을 범위 |
| `static[CX..Cn][받음각][옆미끄럼]` | 몸축 FRD 계수. 정지 리프트 프롭 뺌 |
| `control.ele/rud/ail[계수][받음각][타각]` | 더하는 값 (옆미끄럼 0). 실속·점성 손실 들어 있음 |
| `damping[계수][받음각]` | pb/2V, qc/2V, rb/2V 당 |
| `props_stopped.along / across` | 리프트 프롭이 멈췄을 때만 더함 (날이 앞뒤로 나란히 / 가로) |
| `speed_effect_dCX` | 레이놀즈 수에 따른 항력 변화 |
| `low_speed_CdA_m2` | 호버·저속: 항력 = 0.5 ρ V² CdA (앞·옆·위에서 오는 바람) |
| `uncertainty_5_50_95` | 몬테카를로 120번 (범위는 추정) |

**쓰는 법**: V 가 8 m/s (29 km/h) 보다 작으면 계수표 대신 CdA 를 쓰고, 8~11 m/s 에서 이어 줄 것. 몬테카를로는 `uncertainty` 의 5~95 % 를 고른 분포로 흔들면 됨.

**근거**
- 날개 단면: UIUC 풍동 SD7062 (Lyon 외 1998, Vol 3) 매끈한 것과 거친 띠의 가운데. 양력 최대값이 1.65 (매끈) ↔ 1.19 (거침) 라서 실속 속도 범위가 넓음. PLA 겉면이 어느 쪽인지는 안 재 봄 (**가정**)
- 날개·꼬리의 선형 값: AVL 3.52 에 맞춤 (`results/s3_cal.json`)
- 실속 뒤: Viterna-Corrigan (NASA TM-82944), 평판 법선력, Hoerner 원통. **추정**
- 다리·모터·관절 항력: 치수 x 문헌 항력계수. **추정** (RANS 로 확인 중)
- 앞뒤 대칭이 아닌 실속, 이력, 도는 프롭 바람은 없음 → 천이 계산에서 리프트 프롭 힘과 간섭은 비행 담당이 따로 넣을 것
