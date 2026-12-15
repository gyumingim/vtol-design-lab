# VTOL 무인기 설계 페이지

브라우저에서 보는 VTOL 고정익 무인기 설계·비교 페이지 모음. 계산값은 설계 검토용이며 실기 비행으로 검증되지 않았다.

| 페이지 | 내용 |
|---|---|
| `index.html` | 무인기 공력 계산기 (3D) |
| `fuselage.html` | 몸통·날개 이음·꼬리 3D 디자인, STL 내보내기 |
| `wing_opt.html` | 날개 평면 최적화 |
| `airfoils.html` | 날개 익형 비교 |
| `tail.html`, `tail_design.html` | 꼬리 모양 비교, 꼬리 설계 |
| `legs.html` | 착륙 다리 비교 |
| `neutral.html`, `washout.html`, `flow.html` | 중립점·워시아웃·모터 덮개 설명 |

## 실행
```bash
python -m http.server 8781
```
그다음 http://localhost:8781/ 를 연다. 3D 페이지는 three.js 를 불러오므로 인터넷이 필요할 수 있다.
