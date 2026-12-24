# 참고 문헌 (2026-12-25)

확인 수준: **본문** = 원문 글자를 받아 해당 숫자·조항을 직접 봄 / **초록** = 초록만 / **요약** = 검색 결과 요약만 (숫자를 논문에 인용하기 전에 원문을 볼 것) / **서지** = 제목·저자·DOI 만 확인.
DOI 서지는 Crossref 로 맞춰 봄. 심사 = 학술지·학회 심사 논문.

## 1. 공력·쿼드플레인
| # | 인용 | 주소 | 확인 | 우리가 쓸 것 |
|---|---|---|---|---|
| R1 | Lyon, Broeren, Giguère, Gopalarathnam, Selig (1998) *Summary of Low-Speed Airfoil Data, Vol. 3* (UIUC) | https://m-selig.ae.illinois.edu/pd/pub/lsat/volume03.zip | 본문 (자료 파일) | **SD7062** cl·cd·cm, Re 6만~40만, 매끈 + 띠. 정리본 `data/sd7062_*.csv` (자료 GPL v2, 출처 적을 것). 최대 cl 매끈 1.63 / 띠 1.24 (Re 20만) |
| R2 | McGhee, Walker, Millard (1988) Eppler 387, NASA TM-4062 | https://ntrs.nasa.gov/citations/19890001471 | 서지 | 둘째 익형 검증 (공력 담당이 원문 받음) |
| R3 | Ananda, Sukumar, Selig (2015) *Aerosp. Sci. Technol.* 42:392–406 (심사). 앞 판 AIAA 2012-3026 | https://doi.org/10.1016/j.ast.2014.11.016 , https://doi.org/10.2514/6.2012-3026 | 본문 (일부) | 유한 날개 AR 2~5. FX 63-137 AR 4 날개 Re 8만~10만 비교, 잰 값 오차 CL 3.3 % / CD 2.7 % (2012 판). 표가 아니라 그림 |
| R4 | Koh, Lim, Wang (2023), 붐과 멈춘 로터의 항력 풍동 (유럽 회전익 포럼) | https://dspace-erf.nlr.nl/bitstreams/0a369e6e-767e-4116-853c-207e2d08cba2/download | 본문 | 붐 CD +13.3~22.2 %, 맞춰 세운 로터 4개 +3.0~3.5 %. 부품 합 계산은 로터를 약 4배 크게. 15~20 m/s 는 흩어짐이 커서 뺌. 2023 발표 |
| R5 | Mathur, Atkins (2023) *J. Aircraft* 60(4):1323–1328 (심사). 긴 판 arXiv 2301.12316 | https://doi.org/10.2514/1.C036916 , https://arxiv.org/abs/2301.12316 | arXiv 본문, 학술지 판은 서지 | 전 기체 풍동: 폭 1.22, 시위 0.152 m, NACA 4415, Re 5만~15만. 비행기 모드 CD0 0.915 / 0.315 / 0.240 (5/11/15 m/s). 계수표·표준편차 있음 |
| R6 | Westcott, Krishna, Entwistle, Ferraro (2023) *Aerosp. Sci. Technol.* 141:108552 (심사) | https://doi.org/10.1016/j.ast.2023.108552 | 초록 | Re 43만, 멈춘 앞뒤 프롭이 시위와 직각이면 나란할 때보다 항력 최대 +30 %, 양항비 최대 36 % 달라짐, 양력은 거의 그대로 |
| R7 | Weishäupl, McLay, Sóbester (2024) *Aeronaut. J.* 128:655–684 (심사) | https://doi.org/10.1017/aer.2023.61 | 본문 | **크기가 가장 비슷** (폭 1.96 m, 0.488 m², 5.5 kg, V 꼬리, 20 m/s). 풍동 CD0 0.0503, K 0.0764. 비행으로 잰 CD0 는 방법에 따라 0.015~0.055 |
| R8 | Reis (2022) 석사 논문, Univ. Lisboa: VTOL 무인기 로터·몸통·날개 간섭 (심사 안 됨) | https://fenix.tecnico.ulisboa.pt/downloadFile/844820067129087/Thesis.pdf | 본문 (일부) | RANS. 양항비 10.45 → 7.28 (나란히) → 6.82 (가로). Re 30만, y+ < 1 |
| R9 | Bacchini, Cestino, Van Magill, Verstraete (2021) *Aerosp. Sci. Technol.* 109:106429 (심사) | https://doi.org/10.1016/j.ast.2020.106429 | 서지 | 리프트 프롭 항력의 성능 영향. 숫자는 못 봄 |
| R9b | Nugroho 등 (2022) *Drones* 6:392 (심사) | https://doi.org/10.3390/drones6120392 | 초록 | 팔 배치 4가지 CFD, 쌍붐이 가장 나음 |
| R9c | Stahl, Rössler, Hornung (2018) AIAA 2018-4150 | https://doi.org/10.2514/6.2018-4150 | 요약 | 접는 로터 풍동 비교. 숫자 못 봄 |
| R9d | Stewart, Brown, Benedict (2026) VFS, 13 lb 리프트+크루즈 | https://doi.org/10.4050/sm-2026-vlada-5200 | 초록 | 65 % 모형 풍동 → 비행 모형 → 실제 비행. 호버는 잘 맞고 빠른 순항에서 어긋남. 우리 F 흐름의 본보기 |
| R9e | Westcott, Entwistle, Krishna (2026) *Aeronaut. J.* | https://doi.org/10.1017/aer.2026.10283 | 초록 | 천이 중 프롭-날개 간섭으로 양항비 ±4 만큼 바뀜, 전진비 0~0.25 가 민감 |
| R9f | Oates 등, 무인기 비정상 공력 모형 비교 (유럽 회전익 포럼) | https://dspace-erf.nlr.nl/bitstreams/1251f408-0705-4739-82d0-9d4c102d8bd4/download | 본문 (일부) | 수렴 기준 예: 1초 구간 평균 CL·CD 변화 < 2 %, y+ ≤ 1 |

## 2. 검증 절차
| # | 인용 | 주소 | 확인 | 쓸 것 |
|---|---|---|---|---|
| R10 | Celik 등 (2008) *J. Fluids Eng.* 130:078001 (심사) | https://doi.org/10.1115/1.2960953 | 초록 | 격자 3단계 GCI 절차. 칸 비 1.3 이상·안전계수 1.25 는 널리 쓰는 값이나 원문에서 다시 볼 것 |
| R11 | Oberkampf, Roy (2010) *Verification and Validation in Scientific Computing* | https://doi.org/10.1017/CBO9780511760396 | 서지 | verification / validation 말 구별 |
| R12 | Goland, Reissner (1944) *J. Appl. Mech.* 11:A17–A27 | https://doi.org/10.1115/1.4009336 | 서지 | 겹침 이음 응력, S1 비교 |
| R13 | Bhattacharya, Betts, van Lenthe (2018) *Int. J. Numer. Methods Eng.* 115:411–426 (심사) | https://doi.org/10.1002/nme.5810 | 본문 (일부) | **네모 칸 해석에서 접촉면을 붙었다고 두면** 가짜 당김 응력, 오차 최대 42.2 %. 우리 "칸이 틈을 이은" 사례와 가장 가까운 선행 연구 (뼈, 접착 이음 아님) |

## 3. PLA·접착
| # | 인용 | 주소 | 확인 | 숫자 |
|---|---|---|---|---|
| R20 | Li, Xu, Fang (2024) *Thin-Walled Struct.* 199:111800 (심사) | https://doi.org/10.1016/j.tws.2024.111800 | 본문 | 맞춤 모형 세기 (MPa): 결 방향 47.7, 결 직각 35.8, 층 사이 **30.7**, 층 안 전단 25.5, 층 사이 전단 22.1. E 2.67 / 2.58 / 2.21 GPa. 출력 길에 흠이 있으면 8.7, 고치면 30.3 |
| R21 | Reverte 등 (2020) *Materials* 13:1924 (심사) | https://doi.org/10.3390/ma13081924 | 본문 | 당김 눕힘 47.8 (1.1), 옆으로 55.7 (0.3), **세움 11.5 (1.6)**. 층 사이 전단 11.4 (2.5) |
| R22 | von Windheim 등 (2021) *Rapid Prototyp. J.* 27:1327–1336 (심사) | https://doi.org/10.1108/RPJ-08-2020-0205 | 본문 | 눕힘 41.9~53.9, **세움 20.1~33.8** (출력 조건 4가지, n = 4) |
| R23 | Kuznetsov 등 (2018) *Polymers* 10:313 (심사) | https://doi.org/10.3390/polym10030313 | 본문 | 세운 시편 **굽힘**: 노즐 0.4·층 0.2 에서 50.8, 층 0.4 에서 17.5. 당김 값이 아님 |
| R24 | Grasso 등 (2018) *Rapid Prototyp. J.* 24:1337–1346 (심사) | https://doi.org/10.1108/RPJ-04-2017-0055 | 본문 (원고) | 온도별 세기 (그림): 20 °C 약 46~50, 30 °C 약 40, 40 °C 약 30~35, 50 °C 약 7, 60 °C 약 1 MPa |
| R25 | Ezeh, Susmel (2019) *Mater. Des. Process. Commun.* 1:e45 (심사). 자료 *Int. J. Fatigue* 126:319–326 | https://doi.org/10.1002/mdp2.45 , https://doi.org/10.1016/j.ijfatigue.2019.05.014 | 본문 (앞 것) | 기울기 5.5, 200만 번에 세기의 10 % (95 % 살아남음), 눕혀 뽑은 것 |
| R25b | Azadi, Dadashi (2022) *Data in Brief* 41:107846 | https://doi.org/10.1016/j.dib.2022.107846 | 본문 | 도는 굽힘 피로 원자료 |
| R26 | Parodo 등 (2025) *Materials* 18:3965 (심사) | https://doi.org/10.3390/ma18173965 | 본문 | 에폭시-PLA 떼기 (n = 5): 그대로 5.6, 사포 약 6, IPA > 8.5, 아세톤 3.5 MPa. **흩어짐 값 없음. 결론 글이 결과와 반대로 적혀 있음** |
| R27 | Cavalcanti, Banea, de Queiroz (2019) *Annals Univ. Galati XII* 30:27–33 | https://doi.org/10.35219/awet.2019.04 | 본문 (일부) | 눕혀 뽑은 PLA 는 층이 벗겨져 먼저 깨짐. 옆으로 뽑으면 하중 35 % 큼 |
| R28 | Kamer (2025) *Polymers* 17:768 (심사) | https://doi.org/10.3390/polym17060768 | 본문 (일부) | PLA 겹침 이음 최대 2690~3375 N (80 °C 굳힘). 넓이당 값은 못 구함. Araldite 2011 상온은 접착면 떨어짐 |
| R28b | Khosravani, Soltani, Reinicke (2023) *J. Mater. Res. Technol.* 23:1834–1847 (심사) | https://doi.org/10.1016/j.jmrt.2023.01.032 | 초록 | 계단 이음 + 해석 비교 |
| R29 | IIZS 2025 학회 논문, PLA 샤르피 | https://scindeks-clanci.ceon.rs/data/pdf/proc-0070/2025/proc-00702501076J.pdf | 본문 | 홈 있는 시편 3.13~6.25 kJ/m² (0.1 J 눈금이라 거침) |

## 4. 하중·착지 기준 (확인한 조항만)
| # | 문서 | 주소 | 확인 | 조항과 숫자 |
|---|---|---|---|---|
| R30 | STANAG 4703 / AEP-83 판 A (2014 **비준 초안**, 150 kg 이하 고정익, 66 J 초과) | https://assets.publishing.service.gov.uk/media/5a7ec5c940f0b62305b83155/20140916-STANAG-4703_AEP-83_A__1_.pdf | 본문 | UL.2.2·2.3 한계 1.0, 극한 1.5. UL.2.4 자주 떼는 자리 추가 × 1.5, 이음쇠 1.15. UL.5.2 +3.8 / −1.5 g. UL.5.3 돌풍 위아래·옆 15.2 m/s (Vc), 7.6 m/s (Vcmax), **근거가 있으면 바꿀 수 있음**. UL.6.2 착지는 쓰임새의 가장 나쁜 경우 |
| R31 | CS-VLA (EASA, 750 kg 이하) | https://www.easa.europa.eu/et/downloads/1687/en | 본문 | 333 돌풍 15.24 / 7.62 m/s, 1−cos, 길이 25 시위. 337 +3.8 / −1.5. 341 돌풍 식. 473 착지 0.51 (Mg/S)^¼, 2.13~3.05 m/s, 양력 ⅔ 까지. 479 끌림 ≥ 25 %. 725 낙하 높이 0.235~0.475 m. 727 예비 1.44 배 |
| R32 | 14 CFR 27.725 / 27.727 / 27.473 | https://www.ecfr.gov/current/title-14/part-27/section-27.725 | 본문 | 낙하 13인치, 또는 가장 있을 법한 속도에 맞는 높이 (≥ 8인치 = 2.0 m/s). 예비 1.5 배. 로터 양력 ⅔ 까지 |
| R33 | 14 CFR 27.501 (스키드) | https://www.ecfr.gov/current/title-14/part-27/section-27.501 | 본문 | 끌림 = 수직의 **50 %**, 옆 25 %. 스키드인 우리와 가장 가까움 |
| R33b | EASA MOC-4 SC-VTOL 판 2 (2025-07-11) | https://www.easa.europa.eu/en/downloads/142242/en | 본문 (일부) | MOC 3 VTOL.2235 가 CS 27.725·727 을 그대로 받음 |
| — | ASTM F3298-19, STANAG 4671, ASME V&V 20 | — | **못 읽음** | 숫자 인용 금지 |

**땅 마찰** (모두 교육용 표, 요약만 봄): 고무-마른 아스팔트 0.5~0.9, 고무-마른 시멘트 0.6~0.85, 젖으면 0.25~0.75 (R34 https://www.teachengineering.org/content/nyu_/activities/nyu_heavy/nyu_heavy_activity1_coftable.pdf ), 타이어-잔디 약 0.35, 무른 플라스틱-시멘트 0.6, 단단한 플라스틱 0.3 (R35 https://web.mae.ufl.edu/designlab/Class%20Projects/Background%20Information/Friction%20coefficients.htm ). **HDPE·나일론 대 땅 값은 못 찾음.** 우리 "PLA 발 0.3" 도 R35 의 단단한 플라스틱에 기댄 추정.

## 5. 비행
| # | 인용 | 주소 | 확인 | 쓸 것 |
|---|---|---|---|---|
| R40 | ISO 5110:2023 멀티콥터 바람·비 시험 | https://www.iso.org/standard/80802.html | 미리보기 일부 | 바람 1~30 m/s, 이착륙·6방향·360° 돌기. **합격 숫자는 정해 주지 않음** → 정한 상자 안에 있는 가장 센 바람을 보고 |
| R41 | Dryden 난류 (MIL-F-8785C, MathWorks 설명) | https://www.mathworks.com/help/aeroblks/drydenwindturbulencemodelcontinuous.html | 요약 | 6 m 높이 바람: 약 15 kt, 중 30 kt, 강 45 kt |
| R42 | Zhang, Song, Wang, Xuan (2019) *Int. J. Micro Air Veh.* 11 (심사) | https://doi.org/10.1177/1756829319869647 | 초록 | 쌍붐 쿼드플레인 호버. 정적 균형에서 추력·토크 한계로 최대 바람을 정함. 요 모멘트가 가장 위험 → F2 방법 |
| R43 | Ducard, Allenspach (2021) *Aerosp. Sci. Technol.* 118:107035 (심사) | https://doi.org/10.1016/j.ast.2021.107035 | 초록 | 변환 비행 제어 개관 |
| R44 | Mancinelli, Voss, Smeur (2025) AIAA 2025-0317 | https://doi.org/10.2514/6.2025-0317 | 초록 | 모터 고장 뒤 호버를 **비행으로** 보임 (기울이는 로터라 우리보다 여유가 큼) |
| R45 | Mousaei 등 (2022) arXiv 2206.00588 (워크숍) | https://arxiv.org/abs/2206.00588 | 본문 (일부) | 고장을 모르면 곧 심하게 돌다 떨어짐 |
| R46 | Li, Song, Song, Zhang (2021) *Int. J. Micro Air Veh.* 13 (심사) | https://doi.org/10.1177/17568293211022211 | 초록 | 바람 속 모터·ESC·배터리 모형 |

천이·모터 고장·옆바람의 **숫자로 된 공인 합격 기준은 못 찾음**. TEST_MATRIX 의 값은 우리 제안.

## 6. 가장 비슷한 연구 (새로움 판단용)
| 인용 | 주소 | 확인 | 겹치는 것 / 없는 것 |
|---|---|---|---|
| Badea, Crunteanu, Dombrovschi (2026) *Drones* 10:348 | https://doi.org/10.3390/drones10050348 | 초록 | 하중 봉투 → RANS → 재료 시험. **흐름은 거의 같음.** 탄소 적층판, 착지·비행 모의 없음 |
| Takhirov, Abdujabarov (2026) *Math. Models Eng.* | https://doi.org/10.21595/mme.2026.26926 | 초록 | 되짚을 수 있는 설계 흐름·불확실성. 틀린 옛 값을 가려냄. 저차 공력만 |
| Pollet 등 (2022) ICAS (FAST-UAV) | https://www.icas.org/icas_archive/ICAS2022/data/papers/ICAS2022_0383_paper.pdf | 본문 (일부) | 공개 설계 도구. 크기 정하기까지만 |
| Šostakaitė, …, Rimkus, Gribniak (2024) *Polymers* 16:2600 | https://doi.org/10.3390/polym16182600 | 초록 | 탁상 프린터 PLA 무인기 날개 + 기계 시험. VTOL 아님 |
| Zaharia 등 (2023) *Drones* 7:602 | https://doi.org/10.3390/drones7100602 | 초록 | 출력 무인기 비행 시험까지. VTOL·층 사이 해석 아님 |
| Brischetto, Torre (2021) *J. Compos. Sci.* 5:293 | https://doi.org/10.3390/jcs5110293 | 초록 | 출력 드론 해석 + 비행 모의, 방향성 다룸 |
| Zhang 등 (2021) *Aerospace* 8:387 | https://doi.org/10.3390/aerospace8120387 | 초록 | 소형 드론 낙하 해석, **실물 낙하로 검증** |
| 2 m 급 출력 날개 정적 시험 (Święch 등으로 보임) | https://yadda.icm.edu.pl/baztech/element/bwmeta1.element.baztech-87c80246-ba59-424e-8954-7ffbd475a587 | 요약 | 폭 2 m 출력 날개 실물 정적 시험 + 화상 측정. 서지는 다시 볼 것 |
