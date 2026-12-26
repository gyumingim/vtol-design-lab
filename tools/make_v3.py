"""출력_STL_075_v3 만들기: v2 STL + fuselage.html 치수 -> 날개 조각 (카본관 구멍) + 이음 블록 + 속 빈 몸통 조각 + 부싱.
쓰는 법: python tools/make_v3.py [입력 폴더 = 출력_STL_075_v3_src] [v3 폴더]     (입력은 읽기만 함)
단위 mm, 좌표 = v2 STL 좌표 (x 뒤로, y 오른쪽, z 위). 관 크기·위치는 전부 v3_params.read() (페이지) 에서 온다."""
import sys, json, shutil, pathlib, math
import numpy as np, trimesh, manifold3d as m3
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import v3_params
DESK = pathlib.Path.home()/'Desktop'
import os
OUT_NAME = os.environ.get('VTOL_OUT', '출력_STL_075_v4_2m')      # 12-20 날개폭 2000: 출력 폴더 (입력 = 그 이름 + _src). 예전 1425 는 브랜치 wip/hub-fix-rootconn 에서
SRC, OUT = DESK/(OUT_NAME+'_src'), DESK/OUT_NAME; assert SRC.exists(), SRC   # make_v3 입력 (v2 + 새 01·19)
# ---- v3 에서 정한 값 (페이지에 없는 것)
FIT = 0.4          # 관 구멍 = 관 지름 + 0.4 (Ø20.4 / Ø12.4, CG 시험 슬라이스와 같은 값)
PIN_FIT = 0.3      # 클램프 핀
BOOM_FIT = 0.3     # 이음 블록 붐 구멍 Ø25.3 (예전 안장과 같음, 나사로 조임)
RING = 2.1         # 스파 위쪽 고리 두께. 페이지 그림은 4 → 날개 윗면 밖으로 나와서 줄임
GAP = 0.3          # 블록 <-> 날개 주머니 틈 (예전 안장과 같음)
GROOVE = 0.3       # 붐 <-> 날개 밑면 틈
SLIT = 2.0         # 조임 틈
# ---- 12-19 붐을 앞·뒤 2개로 나누고 허브 (PLA 100 %) 로 이음 (사용자). 거리는 붐 중심 (Y, BZ) 에서, 관·선 방은 페이지 x
HUB = dict(xa=207.0, xb=239.0, eng=76.0,      # 앞붐 뒤 끝 / 뒤붐 앞 끝 (그 사이 = 선 방, 날개 전선 구멍 x 207~241 옆) / 관이 물리는 길이
           t=4.2, yin=16.9, top=16.9,         # 관 둘레 살 / 안쪽 면 (출력 바닥) / 윗면 (신호 길 바닥 z 69.85 밑)
           ear=(26.0, 10.0), sy=20.5, seat=9.0, ins=4.0, scr=(8.0, 64.0), boss=6.0,      # 조임 귀 끝 y·반높이 / 나사 y / 나사 머리 자리 / 인서트가 앉는 턱 높이 (그 밑은 Ø3.4) / 나사 x = 관 들어가는 입구에서, 그 둘레 귀 반폭
           roof=14.5, cav=10.75, tent=(1.0, 10.75), fil=3.5, rel=2.5, stop=5.0,    # 관 구멍 45도 지붕을 자르는 y / 선 방 반폭 (관 벽이 턱에 닿음) / 조임 틈이 턱 앞에서 멈추는 거리. tent = 선 내려가는 구멍의 45도 천장 시작 y, 꼭대기 y / fil = 선 방 모서리 반지름 / rel = 조임 틈 끝 둥근 구멍 반지름 (12-19 검사 반영)
           key=(7.0, 3.1, 2.5),                  # 관 고리의 쐐기 홈 (입구 밑면): 깊이 x, 입구 반폭, 안쪽 반폭 -> 관을 빼도 같은 각도·깊이로 돌아옴
           rail=(2.0, 8.5),                      # 12-25 관 아래 벽 보강: 더하는 두께, 반폭 (강도 검사 2차: 칸 1.5 에서 층 사이 1.42 → 3 넘음). 출력 바닥 쪽 모서리는 45도
           lip=(13.0, 3.5),                      # 12-26 관 입구 바닥 덧살: 길이 x (ESC 받침 턱까지), 두께
           slot=(2.0, 3.8),                      # 타이 구멍 높이 (받침 턱 바닥에서). 예전 3.0~5.2 는 관 밑 벽을 4.2 로 얇게 만듦 (1 mm 칸 1.56)
           pad=22.0, tie=(18.0, 6.0), esc=(167.0, 281.0), escY=-4.0)         # ESC 받침 턱 바닥 / 타이 자리 +-x, 턱 끝 y / ESC 가운데 x, y
TW0 = dict(a=(836.9, 46.1), b=(870.8, 77.6), d=9.0, w=5.0, win=(861.0, 870.5, -4.3, 4.3, 70.0, 78.0), slot=(864.5, 869.0, -4.3, 4.3, 98.0, 105.5))      # 꼬리 선 길 (18 음수의 Ø9 길과 같은 축)
TW_SV = 844.45      # 예전 꼬리에서 엘리베이터 서보 앞 끝 x
def tw(t):      # 12-20: 꼬리 크기·자리가 바뀌면 따라감. a 는 꼬리관 끝 (예전 840), 나머지는 서보 (예전 앞 끝 844.45, 판 높이 66.8) 기준
    k, s, z = t['x1T']-840.0, t['svE']-TW_SV, t['zS']-66.8; q = TW0['win']; r = TW0['slot']
    return dict(TW0, a=(TW0['a'][0]+k, TW0['a'][1]), b=(TW0['b'][0]+s, TW0['b'][1]+z), win=(q[0]+s, q[1]+s, *q[2:4], q[4]+z, q[5]+z), slot=(r[0]+s, r[1]+s, *r[2:4], r[4]+z, r[5]+z), x0=t['x1T'])
def rods(p):      # 12-20 검사: 관·봉을 자를 길이. 12-23 V 꼬리: 꼬리 관·봉은 vtail.rods_local (판에 붙는 것) 로 옮김. {이름: (축, 축 위 한 점, 시작, 끝, 지름)}. 구멍은 check_v3 가 저장된 STL 에서 따로 잼
    t = p['tail']; h = t['half']; c = lambda a, b, L: ((a+b-L)/2, (a+b+L)/2); k = lambda a, b: math.floor(b-a-1)      # 구멍보다 1 mm 넘게 짧게, 1 mm 단위
    r = {'안쪽 스파 Ø20/18': ('y', (p['sparX'], 0, p['sparZ']), -p['sparEnd']-.5, p['sparEnd']+.5, 20), '바깥 스파 Ø14/12': ('y', (p['sparX'], 0, p['sparZ']), p['oA'][1], p['oB'][1]+1, 14)}
    return {n: (a, q, *c(u, v, k(u, v)), d) for n, (a, q, u, v, d) in r.items()}
# ---- 12-20 배터리 칸·전장 자리 (임시, 실물을 사서 재면 다시). 페이지 x. tools/battery_env.py 로 찾은 가장 큰 상자 = 170 x 50 x 50 (175 길이·폭 55·높이 52 는 안 들어감)
BAT = dict(L=170.0, W=50.0, H=50.0, x0=-3.75, z0=15.0, pack=160.0)     # 칸 (검사용) / pack = 무게중심 셈에 쓴 배터리 길이 (6S 5200 보통 155~165, 추정)
ELEC = dict(x0=27.0, L=100.0, W=15.0, H=40.0, y0=28.0, z0=20.0)      # 12-23 배터리 윗뚜껑: 전장 4개 상자 (임시 100x40x15) 를 세워 오른쪽 옆벽에 (y 28~43, z 20~60, 배터리 옆). 배터리를 위로 빼는 길에서 치움. W = y 두께. 예전 (12-21) = 배터리 위 천장 x0 50, 100x40x15 눕힘, z 66~81, y 가운데
# ---- 12-24 배터리 앞뒤 조절 (무게중심 맞춤): 실제 살 배터리 157x44x43, 710 g, 5000 mAh. 끈 다리 2개는 그대로, 배터리만 끈 밑에서 앞뒤로 밀고 조임 (바닥 벨크로).
#   xmin = 코 플러그 뒷면 (-13.75) 에서 1.25, xmax = 뒤 끝이 폰 앞 끝 (159.25) 에서 3.25. x = 기본 자리 (맨 앞). 넣고 뺄 때는 load 자리 (뚫린 자리 앞 끝 -4.5 뒤) 에서 곧게 위로.
TRIM = dict(L=157.0, W=44.0, H=43.0, g=710.0, Ah=5.0, xmin=-12.5, xmax=-4.5, x=-12.5, load=-3.75, phone=159.25, stops=(-12.5, -8.5, -4.5))      # 12-24: 뒤 멈춤 (BSTOP) 홈 3칸 = 4 mm 씩
BSTOP = dict(x1=157.0, z0=12.1, pt=1.4, y0=25.3, y1=30.5, zt=28.0, t=2.4, gap=.3, yb=29.0, h=22.0, tab=(13.0, 21.0, 46.0))      # 12-24 배터리 뒤 멈춤 (독립 검사: 끈 마찰뿐이었음): 바닥에 붙이는 받침 (바닥판 + 옆 볼 2개, 볼에 세로 홈) + 위에서 꽂는 판. 받침 뒤 끝 x, 바닥판 밑 z·두께, 볼 안·밖 y, 볼 위 z, 판 두께, 홈 틈, 판 반폭·높이, 손잡이 2개 (안·밖 y, 위 z. 12-25 가운데 하나에서 좌우 둘로: 가운데 폭 26 은 배터리 뒤로 나오는 선 자리)
TAILTOP, TAILX = 1.6, 82.0      # 꼬리관 통 앞 지붕 덧살 mm, 이음 3-4 앞으로 길이 (뒤 뚜껑 테두리 끝까지. 30 이면 덧살 시작점으로 센 자리가 옮겨만 감 1.38 → 1.36)
RING12 = dict(a=14.0, b=8.0, t=2.0)      # 이음고리 1-2: 이음 앞 / 뒤 길이 (뒤는 다리 바깥 나사 덩이 앞까지)
FESC = dict(x0=6.0, L=50.0, W=12.0, H=30.0, y0=-40.0, z0=22.0)      # 12-24 앞 ESC (50x30x12 추정): 왼쪽 옆벽에 세움. 예전 자리 (가운데 x 4~54, z 37~49) 는 배터리와 겹쳐 있었음
Q4 = int(__import__('os').environ.get('VTOL_Q4', 0))      # 12-26: 새 다리 순간 하중에서 모자란 자리를 한꺼번에 고침 (목표 문턱의 1.15 배): 다리 안쪽 나사 덩이 높이·꽉 채움, 타공판 홈 모서리 둥글림, 앞 바깥 덩이 비탈, 뒤 뚜껑 뒤 테두리 두께, 클램프 받침 앞 옆벽 꽉 채움
LS = int(__import__('os').environ.get('VTOL_LS', 1 if Q4 else 0))      # 12-26 배터리 뚜껑을 나사 4개로 몸통에 묶음 (긴 구멍이 옆 힘에 마름모꼴로 밀리는 것을 뚜껑이 막음). 앞 혀·자석 없음, 곧게 위로 빠짐. 0 = 예전 혀 + 자석
if LS: TRIM['load'] = -1.2      # 둥근 앞 턱 (R6) 에 배터리 귀가 안 닿는 자리 (-2.5 ~ -0.5 가능, 157x44x43)
# ---- 12-23 배터리 윗뚜껑 (사용자 A안 "A ㄱ"): 코 뒤 ~ 스파 통 앞 윗면을 뚜껑으로. 배터리를 위로 들어 뺌, 폰은 그대로.
#   평면 (x, y) 둥근 네모 2개: Lp = 윗면을 자르는 자리 (뚜껑 겉), C = 뚫린 자리 (배터리가 지나감). 둘 사이 = 테두리 턱 (옆), 뒤는 스파 통 45도 받침 윗면이 받침.
LID = dict(xf=-8.0, xb=170.0, hy=30.5, r=6.0,        # 자르는 자리: 앞 (코 플러그 뒷면 -13.75 에서 5.75 뒤) / 뒤 (스파 통 받침 위) / 반폭 / 모서리
           cf=-4.5, cb=157.0, chy=26.5, cr=3.0,       # 뚫린 자리: 앞 (배터리 앞 끝 -3.75) / 뒤 (받침이 천장에 닿는 x 157.8 앞) / 반폭 (배터리 25) / 모서리
           gap=0.3, band=6.0, ft=2.5,                 # 뚜껑 둘레 틈 / 테두리가 자른 자리 밖으로 나가는 폭 / 테두리 판 두께 (몸통 속면 아래)
           coam=(2.0, 8.0, 68.0),                     # 세운 테두리 (옆만): 두께, 속면에서 깊이, 가장 낮은 z (배터리 끈 위 67.2 보다 위)
           ring=(65.5, 88.5),                       # 이음고리 1-2 자리: 테두리 대신 고리 (속면 3.15~5.15) 가 받침
           scr=((10.0, 27.6), (163.5, 23.0)), sc=(6.6, 6.2, 1.8, 3.4, 4.0, 3.2, 11.4, 6.5),      # 12-26 나사 (x, |y|): 접시 M3x8, 축 = z. sc = 머리 홈 지름, 머리 지름·높이, 뚜껑 구멍, 인서트 구멍, 머리 윗면에서 앉는 면까지, 앉는 면 지름, 앞 받침 두께 (테두리 2.5 포함)
           ins=4.0, head=(6.2, 1.8), lay=0,      # 해석이 읽는 값 (인서트 구멍, 머리 지름·깊이, 뚜껑 쌓는 축 x). sc 와 같아야 함
           lip=(0.4, 1.8, 4.0),                       # 뚜껑 옆 턱 (자리 잡기·보강): 뚫린 자리와 틈, 두께, 깊이
           tg=(-13.2, 0.3, 2.0, 22.0),                # 앞 혀: 앞 끝 x (플러그 뒷면 -13.75 와 0.55), 몸통 속면과 틈, 두께, 반폭
           mag=(6.0, 3.0, 165.5, 14.0, 2.0, 0.2),     # 뒤 자석 (네오디뮴 원판, [확인 필요]) 지름, 두께, x, +-y, 뚜껑에 묻히는 깊이, 자석 사이 틈
           rec=(9.0, 8.0, 3.0), zin=66.0)             # 손가락 홈 (뚜껑 뒤 몸통): 반폭, 길이, 깊이 / 뚫린 자리 안쪽을 비우는 가장 낮은 z (배터리 위 65)
STRAP = dict(x=(27.0, 86.0), w=20.0, top=12.0, t=2.5, hy=23.0 if Q4 else 24.0, leg=2.0)   # 배터리 끈 다리 2개 (따로 뽑아 바닥에 접착, 코 플러그를 넣은 뒤): 가운데 x, 끈 폭, 윗면 z (= 바닥 홈 덩어리 윗면, 배터리 밑 3 mm 띄움 = 스펀지), 판 두께, 반폭, 다리 두께
# ---- 12-24 뒤 뚜껑 (HATCH): 구조 해석에서 뚜껑 자리가 열린 단면이라 약했음 → 나사로 몸통에 묶어 같이 힘을 받음. 겉모양은 몸통 겉면 그대로.
#   seam = 자르는 자리 반폭 (x, y): 나사가 클램프 레버 길 (y 32.8~36.8) 밖에 오게 넓힘, 클램프 받침 (x 253~279) 자리만 좁음. clear = 뚫린 자리 (폰·레버·배터리 길, 예전과 같음)
HATCH = dict(seam=((205.0, 47.0), (249.5, 47.0), (254.5, 40.2), (278.5, 40.2), (283.0, 47.0), (320.0, 47.0), (337.0, 45.6), (356.0, 40.5), (368.0, 38.4), (380.5, 31.0)), r=8.0, gap=0.3,
             clear=(214.7, 368.6, 37.1, 8.0), ft=3.2, band=7.0, clampx=(252.0, 280.0, 44.6), rib=(240.0, 290.0, 3.0), rr=24.0, ftr=(339.3, 6.0 if Q4 else 4.6), open=((250.5, 36.0), (281.0, 36.0), (277.5, 41.2), (255.0, 41.2)),       # ftr·rr (12-25): 뚫린 자리 뒤 모서리 (361, 37, 60) 가 꼬리 관성에 가장 셌음 → 뒤 모서리 둥글기 8 → 15 → 24, x 342 부터 테두리 +2.6 → +4.6 (순간 하중에서 15·2.6 은 1.30 이라 더함) (값은 STL 이 닫히는 것으로 고름). 테두리 두께 / 자른 자리 밖으로 나가는 폭 / 클램프 받침 자리에서 테두리 바깥 끝 (12-25: 41.2 는 띠가 지붕과 거의 안 붙어 약했음, 받침 판 y 45.4 까지 0.8 남김) / 클램프 둘레에서 테두리를 더 두껍게 (x 시작, 끝, 더하는 두께) / 클램프 옆 안쪽 띠를 비스듬히 비움 (뚜껑 나사가 옆으로 당길 때 이 띠의 안쪽 끝에 힘이 몰렸음: 두껍게 해도 그대로, 비우면 1.38 → 1.9)
             scr=((209.8, 35.0), (247.2, 43.0), (286.7, 43.0), (330.5, 42.6), (374.3, 26.0))+(((374.3, 0.0),) if Q4 else ()),      # 접시머리 M3x8 (좌우 대칭)
             head=(6.2, 1.8), hole=3.4, ins=4.0, boss=(9.0, 5.7), lip=(0.3, 1.5, 6.0, 217.5, 365.0))      # 머리 지름·깊이 / 뚜껑 구멍 / 인서트 구멍 / 받침 지름·속면에서 깊이 / 뚜껑 옆 턱 (틈, 두께, 깊이, x 범위: 레버를 잠금)
SPAR_CORE = dict(D=13.75, d=10.0, L=240.0)      # 12-25 독립 검사 채택: 보강관 Ø18/14 속 가운데에 한 겹 더 (카본 Ø14/10, 겉을 사포로 Ø13.7~13.8 → 접착 틈 한쪽 0.12). 끝 y 120: 부싱·Ø12 봉 (y 305 부터) 까지 185 mm 빔
SPAR_IN = dict(D=17.75, d=14.0, L=500.0)      # 바깥지름 = 산 Ø18 관을 사포로 17.7~17.8 로 줄인 값 (접착 틈 한쪽 0.1~0.15. 18/18 은 틈이 0 이라 에폭시가 밀려 나옴) / 12-24 안쪽 스파 Ø20/18 속 가운데에 붙이는 카본관 (착지 때 뿌리 굽힘). 끝 y 250, 부싱은 y 305 부터
# 12-24 몸통 벽 3줄 (껍질 3 mm 가 거의 속이 참) 자리: 구조 해석에서 약한 곳만. (x0, x1, y 반폭 안 (0 = 모두), z0, z1). make_3mf 의 수정 상자와 fea_body 가 같이 씀
# 12-25: 옆벽 상자를 x 196·z 60 → x 164·z 42 까지 넓히고 스파 통 바로 뒤 바닥 추가 (날개 뿌리 판이 옆벽을 누르는 힘, 독립 검사 L-1. 벽 1줄 → 3줄 경계가 바로 센 자리였음)
WALL3 = ((-15.0, 25.0, 0, 52.0, 130.0), (164.0, 311.5, 0, 42.0, 130.0), (200.0, 216.0, 0, -5.0, 20.0), (311.5, 345.0, 0, 52.0, 130.0), (345.0, 400.0, 0, 42.0, 130.0), (400.0, 465.0, 0, 45.0, 130.0), (250.0, 310.0, 0, -5.0, 45.0))
XT90 = dict(x0=104.0, L=46.0, W=22.0, H=16.0, z0=65.3)   # 배터리 커넥터 한 쌍 (끼운 채, 크기 추정): 배터리 윗면 위, 뚜껑 밑. 배터리 쪽 = 뒤, 기체 쪽 = 앞
LEGBOX = ((90.0, 150.0, -5.0, 22.5 if Q4 else 17.5), (255.0, 311.5, -5.0, 20.5 if Q4 else 17.5))      # 12-24 밤 다리 나사 덩이·배 밑 바닥: 벽 4줄, 채움 40 % (x0, x1, z0, z1). make_3mf 와 fea_body 가 같이 씀
def body_walls(x):      # 몸통 벽 줄 수 (make_3mf 의 띠와 같은 자리, WALL3 상자 빼고). 구조 해석 (fea_body, fea_global) 이 같이 씀
    c1, c2, c3 = BCUT[1:4]; return 3 if c1-18 <= x < c1+20 else 2 if c1-24 <= x < 200 or 252 <= x < 281 else 1 if x < c2 else 2 if x < c3 else 3
def hub_x(): return HUB['xa'], HUB['xb'], HUB['xa']-HUB['eng'], HUB['xb']+HUB['eng']
D_CLR, D_INS = 3.4, 4.0     # M3 통과 / 인서트 구멍 (페이지 MOUNT.hole)
CUTS = [193.5, None, 560.0, 780.0]   # 조각 경계. None = 블록 주머니 바깥 면. 12-20 날개폭 2000: 461.25·587.25 -> 560·780 (조각 5개 그대로, 가장 긴 것 220. 560 = 서보 주머니 573 안쪽·피토 칸 592 안쪽)
ROD = (365*0.75, 3.2, 15.0)            # 조각끼리 맞추는 Ø3 핀: x (예전 365 x 0.75), 구멍 지름, 깊이
N = 128
TIP_DOWN = (0, 4)  # 날개 끝 쪽을 바닥에 놓는 조각 번호 (0 부터)
ROOT_GAP = 0.2     # 날개 뿌리 <-> 몸통 겉면 틈
TAILB = 457.0      # 12-25: 몸통 3 꼬리 쪽 끝 띠 (x 457~465) 는 꽉 채워 뽑음 (전에는 24~50 % 만 차 있었음). make_3mf 와 fea_body 가 같이 씀
RIB23 = (303.0, 4.0)      # 12-25: 이음 2-3 바로 앞 안쪽 테 (자리 x, 높이)
ROOT_REL = (266.0, 0.7)      # 12-25: x 266 뒤는 0.7 더 비움 → 뿌리 판이 이음 2-3 (x 311.5) 둘레를 안 눌러 접착이 안 벌어짐
ROOT_CON = (252.0, float(__import__('os').environ.get('VTOL_RELF', .7)))      # 12-25: x 252 앞도 0.7 더 비움 → 뿌리 판은 클램프 바로 앞 (x 252~266) 에서만 닿음. 스파가 날개에 붙어 양 날개를 묶을 때 앞쪽 판이 옆벽 (x 160) 을 240~410 N 으로 눌러 휘게 하던 길을 끊음. 0.7 = 착지 때 다가옴 0.28 + 출력 오차 양쪽 0.2 씩
# ---- 몸통
BCUT = [-70, 80.0, 311.5, 620*0.75, 640]   # 12-24 밤: 114 -> 80, 291.75 -> 311.5. 앞뒤 다리 틀이 모두 조각 2 하나에 앉게 이음을 옮김 (전에는 앞 틀이 1-2 이음을, 뒤 틀이 2-3 이음을 걸쳐 앉아, 앞뒤로 끌리면 접착면을 벌림: 독립 검사 1.33~1.6). 조각 2 높이 = 231.5 + 입술 8
SLV = 3.0          # 스파 통 벽
X_SOLID = 73.6*7.5 # 여기서부터 뒤는 속이 참 (꼬리관 구멍만), 예전과 같음
ROD_AL = 12.0       # 12-24 이음 Al 봉 (바깥 스파 Ø14/12 속. 예전 Ø10)
BUSH = (17.7, ROD_AL+.3, 100.0)       # 스파 부싱: Ø18 속 / Al 봉과 틈 0.15 씩
RING_O = (16.4, 15.0)      # 12-20 바깥 관 안쪽 끝 둘레 고리 (12-24: Al 관 Ø16/14 x 15 또는 실 감기) 자리: 지름, 길이. 관 끝이 쪼개지는 것을 막음
TAIL_D = 22.4      # 꼬리관 Ø22 길 (페이지 구멍과 같음)
CLW = os.environ.get('VTOL_CLW', '띠')      # 12-26 날개 클램프 벽 (clamp_seat, 볼트 안): '' = 옛 턱·레버, '자리', '띠', '두꺼움'. 초안, 강도 미확정
NOSEB = float(os.environ.get('VTOL_NOSEB', 2.0))      # 12-26 코 플러그 나사 네 자리에서 몸통 1 벽을 속으로 더 두껍게 (mm, 3 → 5). 나사는 M3x12 (물림은 전과 같은 6.85). 옆 착지에서 나사 하나에 약 100 N
PAD_W = 14.0       # 코 플러그 나사 자리 받침 폭
# ---- 날개 속 전선 길: (x, z, 지름). 자리 = 페이지 커넥터 (XT60, 6핀) 자리
W_PWR = (213.0, 75.45, 12.0)     # 12 AWG 2가닥 (바깥 Ø4.5 가정, 합 9). 12-19 사용자 요청: Ø10 (14 AWG) -> Ø12
W_SIG = (235.5, 74.35, 9.0)      # 신호선 7가닥 (Ø1.7 이하 가정), 3핀 서보 커넥터 (7.6 x 2.5) 도 지나감
W_OUT_D = (-35.5, -13.5)         # 붐 안쪽 옆, 날개 밑면으로 나오는 구멍 y = boomY + 이 값 (12-19: 손값 (287, 309) 을 붐 따라가게. boomY 352.5 -> 317, 339)
W_PWR_END = -22.5                # 전원 길 끝 y = boomY + 이 값 (예전 손값 300)
HUB_SLANT = 8.0                  # 허브·주머니 뒤 안쪽 모서리의 45도 빗면 (한 변)
HUB_FREE, HUB_FREE_Z = 161.9, 66.1      # 12-26 h9: 허브는 이 x 앞에서 이 z 위로 안 올라감 = 날개 앞 코 (턱 x 159.76, 밑면 z 68.2) 와 2 mm 이상 떨어짐, 접착은 이 x 부터
HUB_R = 4.0                      # 허브 주머니 안쪽 앞뒤 세로 모서리 둥글림 (허브는 틈만큼 작게)
NOSE = 1.5                       # 전선 창 앞 끝 반타원의 길이 / 창 폭
SIG_END = (-1.88, 9.12)          # 신호 길 끝 (옆으로 트인 상자 y0~y1, 관 끝 = y1) = 서보 주머니 (04) 안쪽 끝 + 이 값 (예전 손값 413, 424)

# ---- 에일러론: 가운데 (y) 를 잘라 두 조각, Ø3 봉 2개로 맞춤
AIL_X = (306.0, 320.0); AIL_DZ = (-0.26, -0.05)    # 봉 x, 그리고 예전 손값 (73.3, 72.0) 과 이 함수 값 (v3_src 원본에서 73.56, 72.05) 의 차이 -> 예전 자리를 그대로 따라감
def _ail(src):      # 12-19: 자를 y = 에일러론 원본 (03) y 가운데, 봉 z = 자른 면에서 x 마다 두께 가운데 (예전 손값 y 541.5, z 73.3 / 72.0)
    t = trimesh.load(next(src.glob('03_*+Y*'))); y = float(t.bounds[:, 1].mean())-0.5;      # 12-20: 원본 점 줄 (정확히 가운데) 을 비켜 자름 -> 메시가 안 깨짐
    sec = t.section(plane_origin=[0, y, 0], plane_normal=[0, 1, 0]); q = np.vstack(sec.discrete)
    def mz(x):
        from shapely.geometry import Polygon, LineString
        g = max((Polygon(l[:, [0, 2]]).buffer(0) for l in sec.discrete), key=lambda k: k.area); c = g.intersection(LineString([(x, -100), (x, 300)])); b = c.bounds; return round((b[1]+b[3])/2, 2)
    return dict(y=round(y, 2), rods=tuple((x, round(mz(x)+dz, 2)) for x, dz in zip(AIL_X, AIL_DZ)), d=3.2, deep=15.0)
AIL = _ail(SRC)

# ---- 날개-몸통 레버 클램프 (예전 1.0 클램프 방식: 홈 판 핀 + 턱 + 편심 레버). 실제 mm, 오른쪽 기준
CP = dict(x=266.0, z=74.5, d=10.0, y0=39.2, L=81.0, gd=7.0, g0=41.5, g1=45.5,   # 핀 Ø10 x 81 (예전과 같음), 홈 Ø7 x 4 = y 41.5~45.5
          drop=28.5, e=2.0, rc=5.9, ang=115.0, arm=40.0, lift=0.15,       # 레버 축은 핀 아래 28.5, 편심 2, 115도 열림. 핀을 위로 0.15 밀어 구멍 위쪽에 붙임
          stop=-5.0, cone=0.5, pre=0.2, slack=0.35,                       # 닫힘 멈춤 -5도 (꼭대기를 살짝 넘김) / 턱 원뿔 기울기 1:2 / 턱 용수철 판 눌림 / 고리 위아래 남는 틈
          roof=((-13, 84.68), (-7, 83.63), (0, 82.30), (7, 80.88), (13, 79.60)))   # 조각 2 천장 (x-266, z). 받침 윗면을 여기에 맞대어 각도를 맞춤
def jaw_dz(a, forced=False):   # 레버 각 a 에서 턱 높이. forced = 고리 아래쪽이 끌어내리는 만큼만 (가장 덜 내려간 경우)
    d = CP['e']*(1-math.cos(math.radians(a)))-CP['pre']; return -max(0.0, d-(CP['slack'] if forced else 0))
def man(t):
    t = trimesh.Trimesh(t.vertices, t.faces, process=True)
    if t.volume < 0: t.invert()
    m = m3.Manifold(m3.Mesh(np.asarray(t.vertices, np.float32), np.asarray(t.faces, np.uint32)))
    if m.status() != m3.Error.NoError: raise SystemExit(f'매니폴드 아님: {m.status()}')
    return m
def tm(m):
    for k in (0, 1e-3, 3e-3, 1e-2):     # 이음선의 0.01 mm 아래 잔 모서리 정리 (STL 반올림 뒤에도 닫히게)
        t = _tm(m.simplify(k) if k else m)
        if t.is_watertight and t.is_winding_consistent: break
    else:      # 12-23: 점 합치기가 가까운 두 점을 붙여 망가뜨리면 합치지 않은 그대로 (매니폴드 출력은 닫혀 있음)
        g = m.to_mesh(); q = trimesh.Trimesh(np.asarray(g.vert_properties[:, :3], float), g.tri_verts, process=False)
        if q.is_watertight and q.is_winding_consistent: t = q
    return t
def _tm(m):
    g = m.to_mesh(); t = trimesh.Trimesh(g.vert_properties[:, :3], g.tri_verts, process=False); t.merge_vertices(); return t
def cyl(a, b, d):      # 구멍이 작아지지 않게 다각형이 원 밖에 오도록 (외접)
    return man(trimesh.creation.cylinder(radius=d/2/math.cos(math.pi/N), segment=[a, b], sections=N))
def box(x0, x1, y0, y1, z0, z1): return m3.Manifold.cube([x1-x0, y1-y0, z1-z0]).translate([x0, y0, z0])
def add(*a): return m3.Manifold.batch_boolean(list(a), m3.OpType.Add)
def rodhole(z, c):      # 12-26 조각 맞춤 핀 구멍: 양 끝을 반구로 둥글림 (평평한 바닥 모서리가 1.79, 문턱 1.8 이었음). 핀이 들어가는 깊이 15 는 그대로, 반구는 그 밖
    n = 32; r = ROD[1]/2/math.cos(math.pi/n); return m3.Manifold.hull_points([(ROD[0]+r*math.cos(a)*math.cos(b), c+s*(ROD[2]+r*math.sin(a)), z+r*math.cos(a)*math.sin(b)) for s in (1, -1) for a in np.radians([0, 18, 36, 54, 72]) for b in (np.arange(n)+.5)*2*math.pi/n]+[(ROD[0], c+s*(ROD[2]+r), z) for s in (1, -1)])      # 원·구를 따로 더하면 아주 가는 삼각형이 생겨 STL 이 안 닫힘
def prism_y(pts, y0, y1):   # (x,z) 다각형을 y 로 늘임
    h = m3.Manifold.hull_points([(x, y, z) for x, z in pts for y in (y0, y1)]); return h
def hull(*a): return m3.Manifold.batch_hull(list(a))
def text(s, h, deep=1.0):      # 새김 글자 (가운데 정렬, z 0 ~ deep)
    from matplotlib.textpath import TextPath; from matplotlib.font_manager import FontProperties
    q = [a[:-1] for a in TextPath((0, 0), s, size=h/.73, prop=FontProperties(family='DejaVu Sans', weight='bold')).to_polygons()]; c = m3.CrossSection(q, m3.FillRule.EvenOdd); b = c.bounds()
    return m3.Manifold.extrude(c.translate([-(b[0]+b[2])/2, -(b[1]+b[3])/2]), deep)
def mir(m): return m.mirror([0, 1, 0])
def save(m, path, ax=None, k=0):
    t = tm(m.simplify(k) if k else m)
    if ax is not None:
        t.vertices = t.vertices @ np.array(ax, float).T
        t.vertices -= t.bounds[0]
    if not t.is_watertight or t.volume <= 0 or np.linalg.det(np.array(ax) if ax is not None else np.eye(3)) < 0: raise SystemExit(f'나쁜 메시 {path}')
    t.export(path); q = trimesh.load(path)
    if not (q.is_watertight and q.is_winding_consistent) and k < 1e-2: return save(m, path, ax, {0: 1e-3, 1e-3: 3e-3, 3e-3: 1e-2}[k])      # 12-24: STL 반올림으로 안 닫히면 조금 정리해서 다시
    if not (q.is_watertight and q.is_winding_consistent): raise SystemExit(f'저장한 STL 이 안 닫힘 {path}')      # 12-25: 전에는 그냥 지나갔음
    print(f'{path.name:44s}', np.round(t.extents, 1), f'{t.volume/1000:8.2f} cm3')
def save_safe(m, path):      # 저장했다 다시 읽어도 닫혀 있게 (STL 반올림)
    for k in (0, 1e-3, 3e-3, 1e-2, 2e-2):
        _tm(m.simplify(k) if k else m).export(path); q = trimesh.load(path)
        if q.is_watertight and q.is_winding_consistent and q.body_count == 1 and q.volume > 0: print(path.name, q.extents.round(1), round(q.volume/1000, 2), 'cm3'); return
    raise SystemExit(f'나쁜 메시 {path}')
def one_solid(f):
    """덩어리들을 합침. 모서리만 맞닿아 면 4장이 만나는 곳은 0.04 mm 굵기로 메움 (부피 0.01 mm3 쯤)."""
    m = add(*[man(q) for q in trimesh.load(f).split(only_watertight=False) if abs(q.volume) > 1])
    for _ in range(3):
        t = _tm(m); e, n = np.unique(np.sort(t.edges, axis=1), axis=0, return_counts=True); e = e[n > 2]
        if not len(e): break
        m = add(m, *[m3.Manifold.hull_points([tuple(t.vertices[i]+np.array(d)*.02) for i in q for d in np.ndindex(3, 3, 3) for d in [np.array(d)-1]]) for q in e])
    return m
def clean_copy(f, g):
    """06·10 = 겹치거나 모서리만 맞닿은 덩어리 -> 합침. 나머지 = 삼각형 그대로, 두께 0 덩어리만 버리고 면 방향만 바깥으로."""
    if f.name[:3] in ('06_', '10_'): return save(one_solid(f), g)
    c = [q for q in trimesh.load(f).split(only_watertight=False) if abs(q.volume) > 1]
    for q in c: q.volume < 0 and q.invert()
    t = trimesh.util.concatenate(c); assert t.is_watertight and t.is_winding_consistent and t.volume > 0, f.name; t.export(g); print(f.name, '정리')
UP_R = [[0, 0, 1], [1, 0, 0], [0, 1, 0]]     # 오른쪽 날개 조각: y(바깥) -> 출력 Z, 뿌리가 베드
UP_L = [[1, 0, 0], [0, 0, 1], [0, -1, 0]]    # 왼쪽: -y -> 출력 Z
UP_X = [[0, 1, 0], [0, 0, 1], [1, 0, 0]]     # 블록: 붐 축 x -> 출력 Z

DN_X = [[0, 0, 1], [0, 1, 0], [-1, 0, 0]]    # 꼬리 쪽(+x)이 베드

def design(p, src=None):
    X, Z, Y, BZ = p['sparX'], p['sparZ'], p['boomY'], p['boomZ']
    W_OUT = (Y+W_OUT_D[0], Y+W_OUT_D[1]); sy0 = trimesh.load(next((src or SRC).glob('04_*+Y*'))).bounds[0][1]; s0, s1 = sy0+SIG_END[0], sy0+SIG_END[1]
    rs, rb, hl, hw = p['sparD']/2, p['boomD']/2, p['jointLen']/2, p['boomD']/2+p['jointWall']
    a, b = p['oA'], p['oB']
    d = {}
    # 바깥 관: 페이지는 비틀림 때문에 0.2도 기울어 있어 곧은 Al 봉이 0.43 mm 어긋남 -> 안쪽 관과 한 줄로 폄 (상반각 0 일 때만)
    assert p['dih'] == 0, '상반각이 있으면 꺾인 봉이 필요함'
    E = p['sparEnd']+0.5; k = 1/math.cos(math.pi/N); rI, rO, rC = k*(p['sparD']+FIT)/2, k*(p['oSparD']+FIT)/2, k*RING_O[0]/2; yC = a[1]+RING_O[1]+.3
    bore = man(trimesh.creation.revolve([(0, 30), (rI, 30), (rI, E), (rC, E+rI-rC), (rC, yC), (rO, yC+rC-rO), (rO, b[1]+1), (0, b[1]+1)], sections=N))   # 굵기 바뀌는 곳은 45도 (세워 뽑을 때 처짐 없음)
    d['bores'] = add(bore.rotate([-90, 0, 0]).translate([X, 0, Z]),
                     cyl((CP['x'], 30, CP['z']), (CP['x'], CP['y0']+CP['L']+.8, CP['z']), CP['d']+PIN_FIT))
    # ---- 12-19 허브: 앞붐·뒤붐을 따로 잇는 덩어리. 옆으로 눕혀 (안쪽 면이 바닥) 뽑음 -> 층이 x-z 면 = 굽힘·고리 당김이 층을 안 가름
    def head(g, zlow):
        r = rs+FIT/2+RING+g; s = r*math.sqrt(2)
        arc = [(X+r*math.cos(t), Z+r*math.sin(t)) for t in np.linspace(math.pi/4, 3*math.pi/4, 33)]
        h = hl+g; z1 = min(Z, Z-(h-s))
        return arc+[(X+min(s, h), Z), (X-min(s, h), Z), (X+h, z1), (X-h, z1), (X+h, zlow), (X-h, zlow)]
    H = HUB; xa, xb, x0, x1 = hub_x(); rb = (p['boomD']+BOOM_FIT)/2; R = rb+H['t']; yin = Y-H['yin']; ztop = BZ+H['top']
    prism_x = lambda pts, a, b: m3.Manifold.hull_points([(x, Y+y, BZ+z) for y, z in pts for x in (a, b)])
    ring = [(R*math.cos(t), R*math.sin(t)) for t in np.linspace(-math.pi/2, math.pi/2, 49)]; e, c = H['ear'], 8.0
    barrel = prism_x(ring+[(-H['yin'], -R+c), (-H['yin'], H['top']), (-H['yin']+c, -R)], x0, x1)
    # 12-26 관을 막힌 구멍에 에폭시로 붙임 (조임 귀·틈·나사·관 고리 24 없앰): 나사를 300 N 만 조여도 귀 밑이 1 mm 칸 0.88 이고, 빠지는 힘은 조임 마찰뿐이었음. 보관은 허브 밖 접는 관절이 맡음
    yo = H['roof']+H['t']; ears = add(prism_x([(0, R), (0, -R), (R*.72, -R*.72), (yo, yo-R*1.44), (yo, R*1.44-yo), (R*.72, R*.72)], x0, x1), prism_x([(H['rail'][1]-2, -R), (H['rail'][1], -R-H['rail'][0]), (H['roof'], H['roof']-R*1.44), (H['rail'][1]-2, -R+5)], x0, x1))      # 관 지붕 (y +14.5) 밖 살 4.2 + 바닥 덧살과 잇는 빗면
    cm = prism_x([(-H['yin'], 0), (-H['yin'], -R+4), (-H['yin']+4, -R), (H['yin']-4, -R), (H['yin'], -R+4), (H['yin'], 0)], xa-8, xb+8)      # 선 방 둘레는 모서리를 채움 (얇은 끝이 안 생기게)
    rt, rh = H['rail']; barrel = add(barrel, *[prism_x([(-rh-rt, -R+rt), (-rh+rt, -R-rt), (rh, -R-rt), (rh, -R+rt)], a, b) for a, b in ((x0, xa), (xb, x1))])
    rk = H['lip'][1]; barrel = add(barrel, *[prism_x([(-rh-rt, -R+rt), (-rh+rk-rt, -R-rk), (rh, -R-rk), (rh, -R+rt)], a, b) for a, b in ((x0, x0+H['lip'][0]), (x1-H['lip'][0], x1))],      # 12-26 입구: 쐐기 홈 밑에 바닥을 둠 (예전은 밑으로 뚫려 홈 끝에서 바닥이 y 로 벌어짐: 1 mm 칸 1.50)
                 )
    barrel = (barrel+ears+cm) - box(x0-1, x1+1, Y-60, Y+60, ztop, ztop+60)
    body = add(barrel, box(x0, x1, yin, Y+hw, BZ+2, ztop), prism_y(head(0, BZ+2), yin, Y+hw))
    for xe in H['esc']:
        for s in (-1, 1): body += prism_y([(xe+s*H['tie'][0]+q, z) for q, z in ((-5.5, BZ-10), (5.5, BZ-10), (5.5, BZ-H['pad']), (-5.5, BZ-H['pad']))], yin, Y+H['tie'][1])     # ESC 받침 턱 (타이 길이 지나감, ESC 와 허브 사이 공기 틈)
    k = 1/math.cos(math.pi/N); rr = rb*k; yc = H['roof']; tear = [(rr*math.cos(t), rr*math.sin(t)) for t in np.linspace(math.pi/4, 2*math.pi-math.pi/4, 97)]+[(yc, rr*math.sqrt(2)-yc), (yc, -rr*math.sqrt(2)+yc)]      # 위로 오는 쪽 (바깥) 은 45도 지붕
    cut = [cyl((X, Y-60, Z), (X, Y+60, Z), p['sparD']+FIT), prism_x(tear, x0-1, xa), prism_x(tear, xb, x1+1)]
    cw = H['cav']; y0_, y1_ = H['tent']; from shapely.geometry import Polygon      # 선 방: 관과 같은 45도 지붕 (받침 없이 뽑힘) + 밑으로 내려가는 구멍. 양 끝 턱에 관이 닿아 멈춤
    plan = Polygon([(xa, -cw), (xb, -cw), (xb, y0_), (xb-(y1_-y0_), y1_), (xa+(y1_-y0_), y1_), (xa, y0_)]).buffer(-H['fil'], quad_segs=12).buffer(H['fil'], quad_segs=12)      # 구멍 천장도 양 끝에서 45도 -> 평평한 다리 12.5 mm (예전 32)
    q0 = math.pi/4; yt = H['roof']-1.5; cut += [prism_x([(cw*math.cos(q), cw*math.sin(q)) for q in np.linspace(q0, 2*math.pi-q0, 97)]+[(yt, cw*math.sqrt(2)-yt), (yt, -cw*math.sqrt(2)+yt)], xa-1, xb+1),
            m3.CrossSection([[(float(a), float(b)) for a, b in plan.exterior.coords[:-1]][::1 if plan.exterior.is_ccw else -1]]).extrude(40).translate([0, Y, BZ-40])]
    for xe in H['esc']:
        for s in (-1, 1): xt = xe+s*H['tie'][0]; cut.append(box(xt-2.7, xt+2.7, Y-60, Y+60, BZ-H['pad']+H['slot'][0], BZ-H['pad']+H['slot'][1]))
    d['block'] = body-add(*cut)
    d['pocket'] = add(prism_y(head(GAP, 30), yin-GAP, Y+hw+GAP), box(x0-GAP, x1+GAP, yin-GAP, Y+hw+GAP, 30, ztop+GAP))        # 밑으로 뚫림 -> 허브를 밑에서 올려 넣음
    def nook(g, r): return add(*[box(*sorted((x-e*1., x+e*r)), yin-g-1, yin-g+r, 0, 120)-cyl((x+e*r, yin-g+r, -1), (x+e*r, yin-g+r, 121), 2*r) for x, e in ((x0-g, 1), (x1+g, -1))])
    def slant(g, z): u = HUB_SLANT+g*(2-math.sqrt(2)); return m3.Manifold.hull_points([(x, y, h) for x, y in ((x1+g+1, yin-g-1), (x1+g-u-1, yin-g-1), (x1+g+1, yin-g+u+1)) for h in (z, 120)])      # 뒤 안쪽 모서리를 45도로 (접착 틈은 모든 면에서 g)
    d['pocket'] -= nook(GAP, HUB_R); d['block'] -= nook(0, HUB_R-GAP)      # 12-26 안쪽 앞뒤 세로 모서리 (x 131·315, y 335.6) 를 둥글림: 네모 주머니 모서리에서 날개 층이 벌어짐 (1 mm 칸 1.60, 문턱 1.7). 허브도 같은 중심으로 깎아 틈은 그대로
    d['pocket'] -= slant(GAP, -1); d['block'] -= slant(0, BZ+12.5)      # 12-26 날개 밑 껍질의 힘이 주머니 뒤 모서리에서 한 점으로 돌지 않게 비스듬한 접착면으로 넘김. 허브는 날개에 닿는 높이만 깎음
    d['block'] -= add(*[box(a_, b_, Y-8.85, Y+2.4, BZ-20, BZ-6.8) for a_, b_ in ((xa-.01, xa+1.2), (xb-1.2, xb+.01))])      # 12-26 관 구멍 끝과 전선 길의 둥근 모서리가 스쳐 남던 0~0.3 mm 날 (thin_check)
    d['block'] -= add(box(x0-1, HUB_FREE, Y-60, Y+60, HUB_FREE_Z, 120), *[box(x0-1, HUB_FREE, a_, b_, HUB_FREE_Z-3, 120) for a_, b_ in ((yin-1, yin+1.8), (Y+hw-2.2, Y+hw+5))])      # 12-26 h9: 날개 앞 코는 허브에 안 붙임 (코를 붙이면 붐 휨이 짧은 코 끝 접착에 벗김으로 몰림). 틈 2 = 에폭시가 못 건너고, 풀이 칸 1.5 mm 까지 갈라짐 (칸 기준점 (160.05, 335.6, 66.4): 칸 크기 + 잔 칸 둘 만큼 필요)
    d['collars'] = d['collars_L'] = {}      # 12-26 없앰 (관을 허브에 붙임)
    d['hub'] = dict(xa=xa, xb=xb, x0=x0, x1=x1, screws=[], sy=Y+H['sy'], seat=BZ-H['seat'], boom=((p['boomX0'], xa), (xb, p['boomX1'])))
    d['groove'] = cyl((0, Y, BZ), (500, Y, BZ), p['boomD']+2*GROOVE)
    def nose(x, z, w): t = np.linspace(0, math.pi, 33); return m3.Manifold.hull_points([(x+w/2*math.cos(q), W_OUT[0]+.01-b*w*math.sin(q), h) for q in t for h, b in ((55, NOSE), (63, NOSE), (z, .5))])      # 12-26 창 앞 끝: 밑면에서는 길고 (NOSE x 폭) 관 중심 높이에서는 반원인 비스듬한 끝. 네모 끝은 1 mm 칸 전단 포함 0.69 (문턱 1.7)
    def out(x, z, w): return add(box(x-w/2, x+w/2, W_OUT[1]-(ztop+GAP-64), yin-GAP+.01, 55, ztop+GAP), nose(x, z, w), m3.Manifold.hull_points([(a, y, h) for a in (x-w/2, x+w/2) for y, h in ((W_OUT[0], 55), (W_OUT[1], 55), (W_OUT[1], 64), (W_OUT[1]-(z-64), z), (W_OUT[0], z))]))   # 위쪽은 45도. 천장 = 관 중심, 폭 -0.4 = 관 옆면과 겹치는 면이 없게 (STL 이 안 닫힘) (12-26: z+1 이면 관 옆구리에 턱이 생김)
    (px, pz, pd), (sx, sz, sd) = W_PWR, W_SIG
    d['wires'] = add(cyl((px, 60, pz), (px, Y+W_PWR_END, pz), pd), cyl((sx, 70, sz), (sx, s1, sz), sd), *[out(a, b, c-.4) for a, b, c in (W_PWR, W_SIG)], box(sx, 242, s0, s1, 69.9, 77.3))      # 12-20: 신호 길은 y 70 부터 (그 앞은 커넥터 뒤 빈 곳). y 60 부터면 커넥터 꽂이 나사 (x 240, y 57~67) 가 길로 뚫림
    d['wireY'] = dict(out=W_OUT, pwr=Y+W_PWR_END, sig=(s0, s1))
    d['pocketY'] = (yin-GAP, Y+hw+GAP)
    return d

def clamp():
    """오른쪽 클램프 3부품 (닫힌 자리): 받침 (몸통 벽에 접착), 턱, 레버"""
    X, Z, e, rc = CP['x'], CP['z'], CP['e'], CP['rc']; d = -CP['drop']; A = Z+d; yj = CP['g1']-.1; y0 = 32.8
    B = lambda u0, u1, y0, y1, v0, v1: box(X+u0, X+u1, y0, y1, Z+v0, Z+v1); Y = lambda u, v, r, y0, y1: cyl((X+u, y0, Z+v), (X+u, y1, Z+v), 2*r)
    hexa = m3.Manifold.hull_points([(X+5.7/2/math.cos(math.pi/6)*math.cos(a), y, A+5.7/2/math.cos(math.pi/6)*math.sin(a)) for a in np.linspace(0, 2*math.pi, 7)[:6] for y in (46.6, 50)])   # M3 너트 (5.5) 는 벽 쪽에서 넣고 접착 때 갇힘
    plate = prism_y([(X-13, Z-36), (X+13, Z-36)]+[(X+u, z-.1) for u, z in CP['roof']], CP['g1'], 49.4)      # 윗면 = 천장에서 0.1 아래 -> 위로 밀어 붙이면 각도가 맞음
    # 멈춤 턱: 레버 팔 밑면이 -5도에서 닿음
    t = math.radians(CP['stop']); low = lambda u: d-4/math.cos(t)+u*math.tan(t)
    stop = prism_y([(X+12.4, Z-41), (X+16.2, Z-41), (X+16.2, Z+low(16.2)), (X+12.4, Z+low(12.4))], 37.3, 49.4)+B(8, 16.2, CP['g1'], 49.4, -41, -30)
    body = add(plate, stop, B(-9, -5.4, 38.9, CP['g1'], -12.6, -1), B(5.4, 9, 38.9, CP['g1'], -12.6, -1), B(-9, 9, 38.9, 40.95, -12.6, -7.5))
    body -= add(Y(0, 0, CP['d']/2+PIN_FIT/2, 30, 60), Y(0, d, 1.65, 30, 60), hexa)
    # 턱: 위는 핀 홈에 걸리는 포크 (원뿔 면이 핀 끝 쪽 턱을 안으로 당김), 아래는 편심이 도는 네모 고리. 고리 천장은 2.2 mm 판 = 용수철 (위에 0.6 틈)
    vc = d+e; top = vc+rc-CP['pre']; bot = vc-rc-CP['slack']-CP['pre']; s1 = top+2.2; s2 = s1+.6; hw = 9.5; h1 = s2+3.2
    jaw = add(B(-hw-2.2, hw+2.2, 41.1, yj, bot-2.6, h1), B(-5.1, 5.1, 41.1, yj, h1-1, -1.2))-B(-hw, hw, 30, 60, bot, top)-hull(Y(-hw+.3, (s1+s2)/2, .3, 30, 60), Y(hw-.3, (s1+s2)/2, .3, 30, 60))
    k = CP['cone']; yc = lambda r: CP['g0']+k*(5-r); cone = man(trimesh.creation.revolve([(0, 30), (5+.45/k, 30), (5+.45/k, yc(5+.45/k)), (3, yc(3)), (0, yc(3))], sections=N+6)).rotate([-90, 0, 0]).translate([X, 0, Z+CP['lift']])
    jaw -= add(cone, Y(0, CP['lift'], CP['gd']/2+.3, 30, 60), Y(0, -jaw_dz(CP['ang'], True)-.2, CP['d']/2+.25, 30, 60),
               B(-6, 6, 30, CP['g0']+.75, -3.3, 5),                                        # 옆쪽은 안 닿게: 아래쪽 원호만 당김 (안 그러면 옆이 먼저 물림)
               hull(Y(0, CP['lift'], 5.4, 45.0, 60), Y(0, 4, 5.4, 45.0, 60)))             # 핀 홈의 날개 쪽 벽과 틈 0.5
    # 레버: 팔은 뚜껑 구멍 안쪽 (y 32.8~36.8), 닫으면 꼬리 쪽으로 눕고 위로 115도 들어 올리면 풀림. 볼트 머리는 레버 겉면에 그대로 -> 볼트 끝이 벽에서 0.7
    lev = add(Y(0, vc, rc, 40.5, yj-.1), Y(0, d, 7.6, y0, 40.95), B(0, CP['arm'], y0, 36.8, d-4, d+4), Y(CP['arm'], d, 4, y0, 36.8), B(0, 15, y0, 40.95, d-4, d+4))      # 안쪽 15 mm 는 두껍게: 벽 쪽 멈춤 턱 (y 37.3~) 에 닿는 자리
    lev -= Y(0, d, 1.65, 20, 60)
    return body, jaw, lev

def aileron(src):
    """오른쪽 에일러론 (안쪽, 바깥쪽) 조각. v2 파일은 면 방향이 섞여 있어 먼저 바로잡음 (모양은 그대로)."""
    t = trimesh.load(next(src.glob('03_*+Y*'))); t.merge_vertices(); t.fix_normals(); a = man(t); y, r, h = AIL['y'], AIL['d']/2/math.cos(math.pi/N), AIL['deep']
    rod = man(trimesh.creation.revolve([(0, -h-r), (r, -h), (r, h), (0, h+r)], sections=N)).rotate([-90, 0, 0])    # 끝은 45도 원뿔 -> 세워 뽑을 때 뜬 천장 없음
    a -= add(*[rod.translate([x, y, z]) for x, z in AIL['rods']])
    return a ^ box(0, 600, 0, y, -50, 200), a ^ box(0, 600, y, 2000, -50, 200)

def loft(p, w, x0=-1e9, x1=1e9, hold=None):
    """페이지 몸통 단면을 w mm 안으로 줄인 덩어리. w = 숫자 또는 x 의 함수. hold = (xc, +-1): xc 에서 그 방향 (+1 꼬리 쪽) 으로는 xc 단면 그대로 곧게."""
    I = p['insets']; R = p['rings']; xs = np.array([r[0] for r in R]); A = np.array([r[1] for r in R])   # [x, w, 점, (y,z)]
    f = w if callable(w) else (lambda x: w)
    q = sorted({float(x) for x in xs if x0 < x < x1} | {max(x0, xs[0]), min(x1, xs[-1])})
    if hold and max(x0, xs[0]) < hold[0] < min(x1, xs[-1]): q = sorted(set(q) | {float(hold[0])})
    if callable(w): q = sorted(set(q) | {float(v) for v in np.arange(max(x0, xs[0]), min(x1, xs[-1]), 0.5)})
    V = []
    for x in q:
        xo = hold[0] if hold and (x-hold[0])*hold[1] > 0 else x; i = min(max(int(np.searchsorted(xs, xo)), 1), len(xs)-1); t = (xo-xs[i-1])/(xs[i]-xs[i-1]); B = A[i-1]*(1-t)+A[i]*t
        j = min(max(int(np.searchsorted(I, f(x))), 1), len(I)-1); u = (f(x)-I[j-1])/(I[j]-I[j-1]); c = B[j-1]*(1-u)+B[j]*u
        V += [(x, y, z) for y, z in c]
    n = A.shape[2]; m = len(q); F = [[a, b+0, c] for i in range(m-1) for k in range(n) for a, b, c in
        [(i*n+k, i*n+(k+1) % n, i*n+n+k), (i*n+(k+1) % n, i*n+n+(k+1) % n, i*n+n+k)]]
    for e, s in ((0, 1), (m-1, -1)):
        c = len(V); V.append(tuple(np.mean(V[e*n:e*n+n], 0))); F += [[c, e*n+(k+1) % n, e*n+k][::s] for k in range(n)]
    for FF in (np.array(F), np.array(F)[:, ::-1]):
        g = m3.Manifold(m3.Mesh(np.array(V, np.float32), np.array(FF, np.uint32)))
        if g.status() == m3.Error.NoError and g.volume() > 0: return g
    raise SystemExit(f'단면 잇기 실패 {g.status()}')
def collar(p, xc, a, b, hold, t=2.0): return loft(p, lambda x: 3.15+.02*((x-xc)*hold > 0), xc-a, xc+b, (xc, hold))-loft(p, 3.15+t, xc-a-1, xc+b+1, (xc, hold))      # 12-25 이음고리: 이음 입구 (xc) 에서 몸통이 넓어지는 쪽은 입구 단면 그대로 곧게 (좁은 입구를 지나가게)
# ---- 12-23 배터리 윗뚜껑 (LID). 좌표 = 비행기 자리 (페이지 x, 실제 mm)
def _rr(x0, x1, h, r):      # 평면 둥근 네모 (shapely)
    from shapely.geometry import box as sb
    return sb(x0, -h, x1, h).buffer(-r, join_style=1, quad_segs=12).buffer(r, join_style=1, quad_segs=12)
def _pr(g, z0=-20.0, z1=160.0):      # 평면 도형 (x, y) -> z0~z1 기둥
    rings = []
    for q in getattr(g, 'geoms', [g]):
        if q.is_empty or q.geom_type != 'Polygon' or q.area < 1e-3: continue
        rings += [[(float(a), float(b)) for a, b in q.exterior.coords[:-1]]]+[[(float(a), float(b)) for a, b in r.coords[:-1]] for r in q.interiors]
    return m3.Manifold.extrude(m3.CrossSection(rings, m3.FillRule.EvenOdd), z1-z0).translate([0, 0, z0])
SCARF = float(__import__('os').environ.get('VTOL_SCARF', 0))      # 12-25: 이음고리 1-2 지붕 끝과 뚜껑 테두리 끝을 비스듬히 겹침 (길이 mm, 0 = 예전 맞댐). 두께 합은 그대로
FL12, FL23 = (float(os.environ.get(k, 0)) for k in ('VTOL_FL12', 'VTOL_FL23'))      # 12-26 준비만 (기본 0 = 안 씀): 이음 1-2 고리 뒤쪽 가운데 바닥 (|y| < 24) / 이음 2-3 입술 바닥 (z < 15) 의 겹침을 더 길게 (mm)
def scarf(p, dw, hy=36.9, tip=None):
    """고리 양 끝에서 SCARF 만큼, 속으로 들어가는 비탈보다 더 안쪽 덩어리 (테두리에서 뺄 자리 / dw = 틈 만큼 안쪽 = 고리 혀)."""
    c1 = BCUT[1]; x0, x1 = c1-RING12['a'], c1+RING12['b']; L = SCARF; o = []
    w = lambda x: (lambda t: 3.03+dw+(2.9/L*t if t < L else 2.9+1.43*(t-L)))(max(0.0, x0-x, x-x1))
    for a, b in ((x0-(tip or L+6), x0+.3), (x1-.3, x1+(tip or L+6))): o.append(loft(p, w, a, b, (c1, 1)) ^ box(a, b, -hy, hy, 60, 130))
    return add(*o).simplify(.02)
def lid_shapes():
    """Lp = 윗면을 자르는 자리, C = 뚫린 자리, band = 테두리 판 (옆·뒤, 고리 자리 뺌), side = 세운 테두리 (옆만)."""
    from shapely.geometry import box as sb
    L = LID; Lp = _rr(L['xf'], L['xb'], L['hy'], L['r']); C = _rr(L['cf'], L['cb'], L['chy'], L['cr']); ring = sb(L['ring'][0], -200, L['ring'][1], 200)
    if Q4:      # 12-26: 자른 자리 앞 모서리 R14, 앞 45 mm 는 반폭 33.5 (접시 머리가 가장자리에서 떨어지게) → 30.5. 뚫린 자리 앞 모서리 R6 (배터리 귀가 지나감), 반폭 23.5 → 26.5. 두 선 사이 턱은 앞까지 한 바퀴 끊김 없음
        from shapely.geometry import Polygon as Pg; bl = lambda a, b, u, v: (lambda x: a+(b-a)*(1-math.cos(math.pi*min(1, max(0, (x-u)/(v-u)))))/2); sh = lambda x0, x1, h, u, v: (lambda q: Pg(q+[(x, -y) for x, y in q[::-1]]))([(x, h(x)) for x in [x0, *np.linspace(u, v, 25), x1]])
        rnd = lambda g, a: g.buffer(-a, join_style=1, quad_segs=24).buffer(a, join_style=1, quad_segs=24); fr = sb(-99, -99, 15, 99); bk = sb(15, -99, 999, 99); C = rnd(sh(L['cf'], L['cb'], bl(23.5, L['chy'], 20, 40), 20, 40), 6.); Lp = sh(L['xf'], L['xb'], bl(33.5, L['hy'], 18, 45), 18, 45); Lp = (rnd(Lp, 14.) & fr) | (rnd(Lp, 6.) & bk)
        import shapely; C, Lp = (shapely.set_precision(g, 1e-3).simplify(1e-3) for g in (C, Lp))
    Ce = C.buffer(.02, join_style=1, quad_segs=12)      # 뚫린 자리 벽과 면이 겹치지 않게 0.02 띄움
    band = (Lp.buffer(L['band'], join_style=1, quad_segs=12)-Ce).intersection(sb(L['cf']+1, -200, 1000, 200))-ring      # 앞 = 혀가 잡음. 테두리 판은 뚫린 자리 앞 끝 +1 부터 (뚜껑을 앞 위 모서리로 돌려 들 때 앞 아래가 앞으로 나와 걸림, 12-23 검사)
    if Q4: q_ = Pg([(-12.8, 33.), (6., 39.), (18, 39.), (45, 36.5), (999, 36.5), (999, -36.5), (45, -36.5), (18, -39.), (6., -39.), (-12.8, -33.)]); band = ((Lp.buffer(L['band'], join_style=1, quad_segs=24) & q_) | (q_ & sb(-99, -99, 6, 99)))-Ce-ring-sb(-99, -10, 10, 10)      # 가운데 |y| < 10 은 코 플러그 길이라 비움 (남겨도 0.6 mm 뿐)
    side = (C.buffer(L['coam'][0], join_style=1, quad_segs=12)-Ce).intersection(sb(L['cf']+(10.0 if Q4 else L['cr']), -200, L['cb']-(6.0 if Q4 else L['cr']), 200))-ring
    return Lp, C, band, side
def _outer(src=None): return man(max(trimesh.load(next((src or SRC).glob('01_*'))).split(only_watertight=False), key=lambda t: abs(t.volume)))
def _ztop(m, x, y): return (m ^ box(x-.05, x+.05, y-.05, y+.05, 30, 200)).bounding_box()[5]      # 그 자리 가장 높은 z
LIDSOLID = [(3., 17., 23., 35., 60., 73.), (157., 170., 16., 30., 76., 85.)] if LS else []      # 뚜껑 나사 받침 속을 꽉 채우는 자리 (x0, x1, |y| 안·밖, z0, z1). make_3mf 와 해석이 같이 씀
def lid_scr(p, outer=None):
    """배터리 뚜껑 나사 4개: [(x, y, 머리 윗면 z, 앉는 면 z)]. 축은 z 로 곧고, 비스듬한 지붕에서는 머리 자리를 낮은 쪽 가장자리에 맞춰 파서 머리가 겉으로 안 나옴."""
    outer = outer or _outer(); q = LID['sc']; o = []
    for x, y in LID['scr']:
        zh = min(_ztop(outer, x+q[0]/2*math.cos(a), y+q[0]/2*math.sin(a)) for a in np.linspace(0, 2*math.pi, 17))
        o += [(x, s*y, zh, zh-q[5]) for s in (1, -1)]
    return o
def lid_mag(p):
    """자석 자리: [(x, y, 속면 z)]. 뚜껑 자석 = z-1 ~ z+2 (뚜껑에 2 mm 묻히고 1 mm 나옴), 몸통 자석 = z-4.2 ~ z-1.2 (틈 0.2)."""
    d, h, mx, my, mi, mg = LID['mag']; cv = loft(p, p['wall'], mx-3, mx+3); return [(mx, s*my, _ztop(cv, mx, s*my)) for s in (1, -1)]
def magnets(p):      # (뚜껑 쪽 2개, 몸통 쪽 2개) 원판 (검사·보기용)
    d, h, mx, my, mi, mg = LID['mag']; q = lid_mag(p)
    return add(*[cyl((x, y, z-(h-mi)), (x, y, z+mi), d) for x, y, z in q]), add(*[cyl((x, y, z-(h-mi)-mg-h), (x, y, z-(h-mi)-mg), d) for x, y, z in q])
def lid_body(p, plug_air, outer):
    """몸통에서 뺄 것, 더할 것. plug_air = 비행기 자리 코 플러그 (조각 1 뒤에서 밀어 넣는 길은 비워 둠)."""
    L = LID; W = p['wall']; Lp, C, band, side = lid_shapes(); x0, x1 = L['xf']-30, L['xb']+30
    cav = loft(p, W, x0, x1)
    cut = add(_pr(Lp, L['zin']-20)-loft(p, W+.01, x0, x1), _pr(C, L['zin']))      # 속면 0.01 아래까지 (면이 겹치지 않게, 뚜껑 밑과 0.01 틈)                                                  # 윗면 껍질 (Lp 안) + 뚫린 자리 안쪽 (z 66 위)
    in_ = lambda f, c: add(loft(p, f, x0-1, 20), loft(p, c, 19, x1+1)) if Q4 else loft(p, c, x0-1, x1+1)      # 앞 20 mm 만 깊이가 변함
    top = loft(p, W-.5, x0, x1)      # 껍질 속으로 0.5 겹쳐 붙임 (면이 겹치지 않게). 뚜껑 자리 위는 마지막에 LC 로 잘림
    frame = (top-in_(lambda x: W+max(.01, min(L['ft'], x+12.8)), W+L['ft'])) ^ _pr(band, L['zin']-20)                                  # 테두리 판: 껍질 밑에 붙음 (자른 자리 밖 6 mm 보강 + 안쪽 4 mm 받침)
    if LS:      # 앞 나사 받침: 테두리를 x 로 서서히 (1:2) 두껍게, 옆으로는 고르게 (단차 없음)
        from shapely.geometry import box as sb; x_, y_ = L['scr'][0]; e = L['sc'][7]; ef = e+.8; frame += (top-loft(p, lambda x: W+max(.01, min(ef, ef-(abs(x-x_)-4.37)/2.14)), x_-20, x_+20)) ^ _pr((Lp.buffer(3)-C.buffer(.031, join_style=1, quad_segs=12)) & (sb(x_-14.4, 12, x_+14.4, 99) | sb(x_-14.4, -99, x_+14.4, -12)), L['zin']-20)
        x_, y_ = L['scr'][1]; frame += (top-loft(p, lambda x: W+max(.01, min(e, L['ft']+(x-L['cb'])*.8)), x_-8, x_+7)) ^ _pr((sb(L['cb']+.02, 12, x_+6, 32) | sb(L['cb']+.02, -32, x_+6, -12)), L['zin']-20)      # 뒤 나사 받침: 스파 통 앞 45도 살까지 비탈로 이음
    co = (top-in_(lambda x: W+min(L['coam'][1], L['ft']+max(0, x-5.4)/2), W+L['coam'][1])) ^ _pr(side, L['coam'][2])                  # 세운 테두리 (옆, 깊이 8, z 68 위)
    b = plug_air.bounding_box(); sw = m3.Manifold.batch_hull([plug_air.translate([dx, dy, dz]) for dx in (0.0, BCUT[1]+10-b[0]) for dy, dz in ((0, 0), (.3, 0), (-.3, 0), (0, .3), (0, -.3))])
    gain = add(frame, co)-(sw ^ box(-100, BCUT[1], -100, 100, -50, 200))-cyl((p['sparX'], -300, p['sparZ']), (p['sparX'], 300, p['sparZ']), 21.0)      # 스파 Ø20 지나는 길 (+0.5 씩) 은 비움
    if SCARF: gain -= scarf(p, 0.0)
    holes = []
    if LS: sq = lid_scr(p, outer); holes = [q for x, y, zh, zs in sq for q in (cyl((x, y, zs-.02), (x, y, zs+20), L['sc'][6]+.6) ^ _pr(Lp.buffer(-.05), 30), cyl((x, y, zs-14), (x, y, zs+1), L['sc'][4]))]
    else:
        d, h, mx, my, mi, mg = L['mag']; holes = []
        for x, y, z in lid_mag(p): holes += [cyl((x, y, z-(h-mi)-mg), (x, y, z+6), d+.6), cyl((x, y, z-(h-mi)-mg-h-.1), (x, y, z-(h-mi)-mg+.01), d+.2)]      # 몸통: 뚜껑 자석이 들어오는 자리 Ø6.6 + 자석 Ø6.2
    rw, rl, rd = L['rec']; xb = L['xb']; z0, z1 = _ztop(outer, xb, 0), _ztop(outer, xb+rl, 0)
    rec = hull(box(xb-1, xb, -rw, rw, z0-rd, z0+10), box(xb+rl, xb+rl+.01, -rw, rw, z1, z1+10))       # 손가락 홈: 뚜껑 뒤 끝에서 깊이 3 -> 8 mm 뒤 0
    return add(cut, *holes, rec), gain
HANDK = 10.6      # 손나사 머리 (Ø10) 가 앉는 평평한 자리 지름
def battery_lid(p, src=None, outer=None, hand=int(__import__('os').environ.get('VTOL_LIDH', 0))):
    """배터리 윗뚜껑 (비행기 자리). 겉 = 몸통 겉모양 그대로 (틈 0.3), 밑에 옆 턱 2개 + 앞 혀 + 뒤 자석 구멍 2개."""
    from shapely.geometry import box as sb
    L = LID; W = p['wall']; Lp, C, band, side = lid_shapes(); x0, x1 = L['xf']-30, L['xb']+30; outer = outer or _outer(src)
    cav = loft(p, W, x0, x1)
    skin = (outer ^ _pr(Lp.buffer(-L['gap'], join_style=1, quad_segs=12), L['zin']-20))-cav
    g, t, dep = L['lip']; lg = (C.buffer(-g, join_style=1, quad_segs=12)-C.buffer(-g-t, join_style=1, quad_segs=12)).intersection(sb(L['cf']+(10 if Q4 else 1), -200, L['cb']-1, 200))
    top = loft(p, W-.5, x0, x1)      # 뚜껑 껍질 속으로 0.5 겹쳐 붙임
    lip = (top-loft(p, W+dep, x0-1, x1+1)) ^ _pr(lg, L['zin']-20)
    tx, tg, tt, tw = L['tg']; xl = L['xf']+L['gap']
    tongue = add((loft(p, W+tg, x0-1, x1+1)-loft(p, W+tg+tt, x0-1, x1+1)) ^ box(tx, xl+(3 if Q4 else 1), -tw, tw, L['zin']-20, 160), (top-loft(p, W+tg+tt+.2, x0-1, x1+1)) ^ box(xl, L['cf']+.5, -tw, tw, L['zin']-20, 160) ^ _pr(Lp.buffer(-L['gap']-(.03 if Q4 else 0), join_style=1, quad_segs=12), L['zin']-20))
    if LS and hand:      # 12-26 준비만: 손으로 여는 뚜껑. 앞 = 가운데 혀 (|y| < 9.6, 껍질 밑으로 4.9 들어감), 뒤 = 손나사 M3 두 개가 지금 있는 인서트에. 몸통은 나사 뚜껑과 똑같음 → 두 뚜껑을 바꿔 낄 수 있음
        q = L['sc']; tw = 9.6; tongue = add((loft(p, W+tg, x0-1, x1+1)-loft(p, W+tg+tt, x0-1, x1+1)) ^ box(tx, xl+3, -tw, tw, L['zin']-20, 160), (top-loft(p, W+tg+tt+.2, x0-1, x1+1)) ^ box(xl, L['cf']+.5, -tw, tw, L['zin']-20, 160) ^ _pr(Lp.buffer(-L['gap']-.03, join_style=1, quad_segs=12), L['zin']-20)); sq = lid_scr(p, outer)[2:]
        pad = add(*[cyl((x, y, zs), (x, y, zs+9), q[6]) for x, y, zh, zs in sq]) ^ _pr(Lp.buffer(-L['gap'], join_style=1, quad_segs=12)-C.buffer(-L['lip'][0], join_style=1, quad_segs=12), L['zin']-20) ^ loft(p, 1., x0, x1)
        return clean(add(skin, lip, tongue, pad)-add(*[cyl((x, y, zs-1), (x, y, zh+1), q[3])+cyl((x, y, zh-.4), (x, y, zh+20), HANDK) for x, y, zh, zs in sq]), 5)
    if LS:
        q = L['sc']; sq = lid_scr(p, outer); body = Lp.buffer(-L['gap'], join_style=1, quad_segs=12); pad = add(*[cyl((x, y, zs), (x, y, zs+9), q[6]) for x, y, zh, zs in sq]) ^ _pr(body-C.buffer(-L['lip'][0], join_style=1, quad_segs=12), L['zin']-20) ^ loft(p, 1., x0, x1)
        ho = add(*[m3.Manifold.revolve(m3.CrossSection([[(0, zs-1), (q[3]/2, zs-1), (q[3]/2, zh-q[2]), (q[1]/2, zh), (q[0]/2, zh), (q[0]/2, zh+20), (0, zh+20)]]), 64).translate([x, y, 0]) for x, y, zh, zs in sq])
        return clean(add(skin, lip, pad)-ho, 5)
    d, h, mx, my, mi, mg = L['mag']; pk = add(*[cyl((x, y, z-1), (x, y, z+mi), d+.2) for x, y, z in lid_mag(p)])      # 자석 Ø6 x 3: 뚜껑에 2 mm, 1 mm 나옴 (몸통 구멍에 끼어 자리도 잡음)
    return clean(add(skin, lip, tongue)-pk, 5)
RCR = float(__import__('os').environ.get('VTOL_RCR', 0))      # 12-25: 뒤 뚜껑 뒤쪽 두 모서리의 둥글기 mm (0 = 다른 모서리와 같은 8)
def hatch_shapes():
    """뒤 뚜껑: Lp = 자르는 자리, C = 뚫린 자리, band = 몸통 테두리."""
    from shapely.geometry import box as sb, Polygon
    H = HATCH; q = H['seam']; Lp = Polygon(list(q)+[(x, -y) for x, y in q[::-1]]).buffer(-H['r'], quad_segs=16).buffer(2*H['r'], quad_segs=16).buffer(-H['r'], quad_segs=16)
    if RCR: rd = lambda r: Polygon(list(q)+[(x, -y) for x, y in q[::-1]]).buffer(-r, quad_segs=24).buffer(r, quad_segs=24); Lp = Lp.intersection(rd(RCR).union(sb(0, -99, 355, 99)))      # 뒤 두 모서리만 더 크게 둥글림
    a, b, h, r = H['clear']; C = _rr(a, b, h, r).intersection(_rr(a-60, b, h, H['rr'])); c0, c1, cy_ = H['clampx']; band = Lp.buffer(H['band'], join_style=1, quad_segs=12)-C-sb(c0, cy_, c1, 200)-sb(c0, -200, c1, -cy_)-Polygon(H['open'])-Polygon([(x, -y) for x, y in H['open']]); return Lp, C, band
def scr_axis(outer, m, x, y):      # 뒤 뚜껑 나사 자리: 자기 좌표 (축 = z, 겉면 z 0) 모양을 겉면 기울기대로 눕혀 놓음. 뚜껑 구멍·몸통 받침·인서트가 모두 이 축 하나를 씀
    s = _ztop(outer, x+3, y)-_ztop(outer, x-3, y); return m.rotate([0, -math.degrees(math.atan(s/6)), 0]).translate([x, y, _ztop(outer, x, y)])
RCH = float(__import__('os').environ.get('VTOL_RCH', 0))      # 12-25: 뒤 뚜껑이 앉는 턱의 바닥 모서리 (x 338 뒤) 를 45도로 메우는 크기 mm (날카로운 안쪽 모서리에 꼬리 굽힘이 몰림). 뚜껑 아래 모서리는 그만큼 더 깎음. 0 = 예전
def hatch_scr(): return [(x, s*y) for x, y in HATCH['scr'] for s in ((1, -1) if y else (1,))]      # 뒤 뚜껑 나사 자리 전부 (가운데 것은 하나)
RF = 3.0      # 12-26 힘길 검사: 뒤 뚜껑 턱 안쪽 모서리를 둥글기 3 으로 (45도 메움은 바닥과 각지게 만났음)
def seat_fillet(p, Lp, g=0.):
    """턱 바닥과 벽에 모두 매끈하게 닿는 R3. 벽까지 거리 d, 바닥에서 높이 h 의 띠 24개 (어긋남 약 0.1 mm). g = 뚜껑 쪽 틈 (같은 가운데, 반지름 RF-g, 끝은 비스듬히 0 으로). 앞 끝은 비탈."""
    from shapely.geometry import box as sb
    n = 24; T = [math.pi/2*i/n for i in range(n+1)]; r = RF-g; bx = Lp.buffer(1).bounds; a, b = 330, bx[2]+3
    q = [(RF-r*math.cos(v), RF-r*math.sin((u+v)/2)) for u, v in zip(T, T[1:])]+([(g*(1-k/8), RF+.25*k) for k in range(8)] if g else [])
    return add(*[(loft(p, p['wall']-min(h, RF-.05), a, b)-loft(p, p['wall']+.6, a-1, b+1)) ^ _pr((Lp.buffer(2 if g else .5)-Lp.buffer(-d, quad_segs=24)).intersection(sb(338+1.5*h-(1. if g else 0), -99, 420, 99)).simplify(.003), 40) for h, d in q])
def seat_wedge(p, Lp, dw=0., dz=0.):
    if Q4: return seat_fillet(p, Lp, .35 if dw else 0.)
    n = 12 if Q4 else 6; h = RCH/n; bx = Lp.buffer(1).bounds; q = __import__('shapely.geometry', fromlist=['box']).box(338-dw, -99, 420, 99); a, b = 330, bx[2]+3
    return add(*[(loft(p, p['wall']-(i+1)*h-dz, a, b)-loft(p, p['wall']+.6, a-1, b+1)) ^ _pr((Lp.buffer(.5 if not dw else 2)-Lp.buffer(-(max(RCH-i*h, 3.-2.1*i*h if Q4 else 0)+dw), quad_segs=12)).intersection(q).simplify(.004 if Q4 else 0), 40) for i in range(n)])
HR = int(__import__('os').environ.get('VTOL_HR', 0))
def hatch_body(p, outer=None):
    """몸통에서 뺄 것, 더할 것 (테두리 + 나사 받침)."""
    from shapely.geometry import Polygon; outer = outer or _outer()
    H = HATCH; W = p['wall']; Lp, C, band = hatch_shapes(); a, b = H['seam'][0][0]-12, H['seam'][-1][0]+12; f0, f1 = H['seam'][0][0]-H['band'], H['seam'][-1][0]+H['band']
    ramp = lambda k: (lambda x: W+max(0.01, min(k, x-f0, f1-x)))      # 앞뒤 끝은 45도 (세워 뽑을 때 처짐 없음)
    cut = add(_pr(Lp, 40)-loft(p, W+.01, a, b), _pr(C, 40)-loft(p, W+25, a, b)); top = loft(p, W-.5, a, b); cut = cut-seat_wedge(p, Lp) if RCH else cut
    low = lambda k: top-top.translate([0, 0, -k-.5]); d, dep = H['boss']      # 천장에서 아래로 k mm 만 (옆벽을 타고 내려가지 않게)
    xr, tr_ = H['ftr']; frame = (low(H['ft']+tr_+3)-loft(p, lambda x: W+max(0.01, min(H['ft']+min(tr_, max(0, x-xr)), x-f0, f1-x)), a-1, b+1)) ^ _pr(band, 30)
    if HR:      # 12-26 뒤 뚜껑 바로 뒤 지붕 (382, 24, 62.8): 힘이 뚜껑 밑 턱으로 내려가며 휘는 자리 → 테두리 뒤 비탈을 45도에서 1:2 로 길게, HR 2 는 뒤 테두리를 2 mm 더 두껍게
        from shapely.geometry import box as sb; e = H['ft']+tr_+(2. if HR == 2 else -.03); a2, b2, xk = 356., 404., 378.2; t2 = loft(p, W-.5, a2, b2); bd = band.intersection(sb(a2, -99, 379., 99)).union(Lp.buffer(20, quad_segs=12).intersection(sb(378.5, -30.5, b2, 30.5)))
        frame = add(frame, ((t2-t2.translate([0, 0, -e-3.5]))-loft(p, lambda x: W+max(.01, min(e, x-(362.-e), e-(x-xk)/2)), a2-1, b2+1)) ^ _pr(bd, 30))
    if Q4:      # 12-26: 뒤 테두리 덧살 (|y| 24.3 바깥, 두께 9) 이 가운데 껍질 (4.6) 로 뚝 끊기던 자리 (382, 24) → 안쪽 y 14 까지 비탈로 이어 자른 선 뒤 두께를 고르게
        frame = add(frame, both(m3.Manifold.hull_points([(377.5, 25, 60.5), (377.5, 25, 53.9), (394.3, 25, 53.9), (401, 25, 60.5), (377.5, 13, 60.5), (377.5, 14, 58.1), (394, 14, 58.1), (394, 13, 60.5)])), m3.Manifold.hull_points([(x, y, z) for y in (-24.6, 24.6) for x, z in ((377.5, 60.5), (377.5, 51.), (378.4, 50.9), (393.2, 58.3), (393.2, 60.5))]))      # 뒤 것 = 받침 판 뒤 비탈 1:2 (예전 45도)
    r0, r1, rt = H['rib']; frame = add(frame, (low(H['ft']+3)-loft(p, lambda x: W+H['ft']+max(.01, min(rt, x-r0, r1-x)), r0-2, r1+2)) ^ _pr(band.intersection(Polygon([(r0, -44.4), (r1, -44.4), (r1, 44.4), (r0, 44.4)])), 30))      # 클램프 둘레 두꺼운 테두리, 앞뒤 45도
    bos = low(dep) ^ add(*[scr_axis(outer, cyl((0, 0, -20), (0, 0, 20), d), x, y) for x, y in hatch_scr()])
    gain = add(frame, bos, j23_block(p))-cyl((CP['x'], -80, CP['z']), (CP['x'], 80, CP['z']), CP['d']+1.2)-cyl((p['sparX'], -300, p['sparZ']), (p['sparX'], 300, p['sparZ']), 21.0)-both(box(198.6, 243.4, 30, 60, 66.9, 79.2)+box(198.6, 242.2, 30, 60, 79.1, 84.1))      # 클램프 핀·스파 길, 날개 뿌리 커넥터 꽂이 자리와 안에서 밀어 넣는 길은 비움
    return add(cut, *[scr_axis(outer, cyl((0, 0, -14), (0, 0, 10), H['ins']), x, y) for x, y in hatch_scr()]), gain
def rear_lid(p, src=None, outer=None):
    """뒤 뚜껑 (비행기 자리). 겉 = 몸통 겉모양 그대로 (틈 0.3), 접시머리 M3x8 로 몸통 테두리 인서트에. 옆 턱이 닫힌 클램프 레버를 막음."""
    from shapely.geometry import box as sb
    H = HATCH; W = p['wall']; Lp, C, band = hatch_shapes(); a, b = H['seam'][0][0]-12, H['seam'][-1][0]+12; outer = outer or _outer(src); g, t, dep, x0, x1 = H['lip']
    skin = (outer ^ _pr(Lp.buffer(-H['gap'], join_style=1, quad_segs=12), 30))-loft(p, W, a, b); lg = (C.buffer(-g, join_style=1, quad_segs=12)-C.buffer(-g-t, join_style=1, quad_segs=12)).intersection(sb(x0, -200, x1, 200))
    top = loft(p, W-.5, a, b); lip = (top-top.translate([0, 0, -dep-.5])) ^ _pr(lg, 30); D, h = H['head']; o = []
    for x, y in hatch_scr():
        m = m3.Manifold.revolve(m3.CrossSection([[(0, -30), (H['hole']/2/math.cos(math.pi/64), -30), (H['hole']/2/math.cos(math.pi/64), -h), (D/2, 0), (D/2, 6), (0, 6)]]), 64); o.append(scr_axis(outer, m, x, y))      # 겉면 기울기에 맞춘 접시 자리
    if RCH: skin = skin-seat_wedge(p, Lp, .5, .25)
    return clean(add(skin, lip)-add(*o), 5)
def strap_legs(p):
    """배터리 끈 다리 (끈이 지나는 굴): x-z 단면 = 위 판 + 45도 다리 2개, y 로 +-24. 밑면 = 몸통 속면에서 0.1 (접착)."""
    S = STRAP; out = []; tw = S['w']/2+1; a = tw+S['leg']; H = S['top']+10; zt, zb = S['top'], S['top']-S['t']
    for c in S['x']:
        o = prism_y([(c-a-H, zt-H), (c-a, zt), (c+a, zt), (c+a+H, zt-H)], -S['hy'], S['hy']); i = prism_y([(c-tw-H, zb-H), (c-tw, zb), (c+tw, zb), (c+tw+H, zb-H)], -S['hy']-1, S['hy']+1)
        c1, R_ = BCUT[1], RING12; q = (o-i) ^ loft(p, p['wall']+.1, c-a-H, c+a+H); q = q-(box(c1-R_['a']-.3, c1+R_['b']+.3, -60, 60, -5, 40)-loft(p, 3.15+R_['t']+.1, c1-R_['a']-1, c1+R_['b']+1, (c1, 1))); out.append(max(q.decompose(), key=lambda t: t.volume()))      # 뒤 다리 발은 이음고리 1-2 위에 얹힘
    return out
def battery_stop(p):
    """배터리 뒤 멈춤 (비행기 자리): 받침 1개, 꽂는 판 (맨 앞 칸 자리) 1개."""
    B = BSTOP; L = TRIM['L']; f = [x+L for x in TRIM['stops']]; x0 = f[0]-1.5; y0, y1, z0 = B['y0'], B['y1'], B['z0']; g = B['gap']
    base = add(box(x0, B['x1'], -y1, y1, z0, z0+B['pt']), both(box(x0, B['x1'], y0, y1, z0, B['zt'])))
    base -= add(*[both(box(x-g/2, x+B['t']+g/2, y0-1, B['yb']+g, z0+B['pt'], 60)) for x in f])
    base -= both(box(153.0, 162.0, 24.4, 40.0, 0, 18.0))      # 폰 받침 기둥 (z 17.6 까지) 비킴
    x = f[TRIM['stops'].index(TRIM['x'])]; zb = z0+B['pt']+.1; blade = add(box(x, x+B['t'], -B['yb'], B['yb'], zb, zb+B['h']), both(box(x, x+B['t'], B['tab'][0], B['tab'][1], zb, B['tab'][2])))-both(box(x-1, x+B['t']+1, 24.2, 40.0, 0, 18.1))      # 아래 모서리도 기둥 비킴
    return base, blade
def tail_wire(p):
    """꼬리 페어링 본체 (15) 에 더 파는 선 길. 페이지 것 = 관 뒤끝 (x 840) -> 45도 Ø9 -> 서보 뒤 8 x 7 홈. 플러그 하나 + 먼저 지나간 선이 같이 지나가게 아래로 5 mm, win = 길에서 아래 (엘리베이터) 서보 주머니로, slot = 두 서보 주머니 사이를 폭 8.6 으로 (플러그 폭 8 통과)."""
    TW = tw(p['tail']); (x0, z0), (x1, z1), d, w = TW['a'], TW['b'], TW['d'], TW['w']; n = np.array([z1-z0, -(x1-x0)])/math.hypot(x1-x0, z1-z0)      # n = 길에 수직, 아래뒤쪽
    c = [cyl((x0+n[0]*q, 0, z0+n[1]*q), (x1+n[0]*q, 0, z1+n[1]*q), d) for q in (0, w)]
    return add(hull(*c) ^ box(TW['x0'], x1+1.2, -10, 10, 30, 90), box(*TW['win']), box(*TW['slot']))
def both(m): return add(m, mir(m))
def clean(m, v=60):      # 부스러기 (60 mm3 아래) 버림
    return add(*[c for c in m.decompose() if c.volume() > v])

EARO = dict(x=(104.5, 300.5), y=37., top=11., ins=6.)      # 12-24 밤 다리 바깥 나사 자리: 조각 2 바닥 덩이 + 인서트 (예전: 안에 에폭시로 붙이던 받침 35 + 너트)
EAR = dict(x=(137.5, 267.5), y=30., post=5.98, top=16.6, ins=9.5)      # 12-24 다리 귀 나사 자리 (legs2 와 같은 값): 타공판 구멍을 그냥 지나 몸통 바닥 모서리 덩이의 인서트에. post = 타공판 윗면까지 내려온 기둥 밑, ins = 인서트가 앉는 턱 (밑은 Ø3.4)
J23 = dict(x=(298.5, 331.0), x0=281., z=57., y=38., rod=(46.5, 65.0), hx=(295.5, 326.0), D=4.3, L=29.0)      # 12-25 이음 2-3 위쪽: 덩이 + 맞춤 봉 카본 Ø4 x 29 (좌우 하나씩, 에폭시). 꼬리가 아래로 처지는 착지에서 뚜껑 테두리 모서리의 맞댄 접착이 1.55 였음 (살만 늘리면 1.8 그대로 → 봉이 당김을 넘김). 양 끝 45도 (서포트 없음). 뒤쪽이 짧은 까닭 = 뚜껑 나사 인서트 (x 330.5). 12-25 밤: 덩이 뒤 끝 326.5 → 331 (뚜껑 나사 x 330.5 받침과 붙임. 전에는 나사 구멍이 덩이 뒤 비스듬한 면을 뚫어 칼날 모서리에서 안전율 0.42)
SOLID23 = (290.0, 334.5, 37.5, 55.0, 76.0)      # 덩이 속을 꽉 채우는 자리 (x0, x1, 안쪽 y, z0, z1). make_3mf 와 fea_body 가 같이 씀
LIPCUT = 2.0      # 12-25 밤: 입술 위 끝과 덩이 밑면 사이를 2 mm 띄움. 전에는 0.2 mm 틈에 접착이 들어가 두께 2 mm 끝면만 잡아떼는 힘 (한쪽 약 73 N) 을 받아 0.77
WROOT = dict(top=.4, solid=(235., 290., 40., 55.7), wall=(225., 300., 40., 125., 2))      # 날개 1 뿌리 (12-25): 뿌리 면 껍질 mm (0.2 의 배수), 꽉 채울 상자 (x0, x1, y0, y1) 또는 None, 벽 줄을 늘릴 상자 (.., 줄 수) 또는 None. make_3mf 와 fea_local wside 가 같이 씀
CONNPAD = (203.0, 246.0, 48.0, 62.0, 88.0)      # 12-25 밤: 옆벽 커넥터 창 둘레 (x0, x1, 안쪽 y, z0, z1) 를 꽉 채움 + 벽 4줄. make_3mf 와 fea_body 가 같이 씀
# 12-25 밤 옆벽·모서리 안쪽 덧댐 [(x0, x1, |y| 아래 끝, z0, z1, 두께)]: 속면에서 안으로 두께만큼, 앞뒤 끝은 45도 (세워 뽑을 때 받침 없음). 겉모양은 그대로. VTOL_PADS = 견줌용
PADS = [tuple(map(float, q.split(':'))) for q in os.environ.get('VTOL_PADS', '').split(',') if q]
PADF = float(os.environ.get('VTOL_PADF', '.15')); padzone = lambda: [(a, b, y, z0, z1) for a, b, y, z0, z1, t in PADS]      # 덧댄 자리의 살 전체: 벽 3줄, 채움 PADF. make_3mf 와 fea_body 가 같이 씀
def pads(p):
    W = p['wall']; o = [(loft(p, W-.3, a, b)-loft(p, lambda x, a=a, b=b, t=t: W+max(.01, min(t, x-a, b-x)), a-.5, b+.5)) ^ both(box(a, b, y, 70, z0, z1)) for a, b, y, z0, z1, t in PADS]
    ex = lambda a, b, z0, z1: m3.Manifold.extrude(m3.CrossSection([[(a, 30), (b+19.5, 30), (b, 49.5), (b, 60), (a, 60)]]), z1-z0).translate([0, 0, z0])      # 뒤쪽 (인쇄 때 위) 은 다시 45도로 시작
    return add(*o)-both(ex(198.43, 243.63, 66.77, 84.27))      # 커넥터 꽂이가 들어오는 길은 비움 (클램프 받침 자리는 채움: 받침이 덧댄 면에 붙음)
# 12-25 밤 안 C: 몸통 2 바닥 모서리에 앞뒤로 심는 카본 봉 Ø4 [(|y|, z, x 시작, x 끝)] 좌우 하나씩, 에폭시. 층 사이로 당기는 힘을 봉이 받음. 뒤 (이음 2-3) 에서 밀어 넣음, 앞 끝은 막힌 구멍 + 공기 구멍 Ø1.6 (안쪽 옆, 전장판 45 를 피함). VTOL_RODS = 견줌용
RODS = [tuple(map(float, q.split(':'))) for q in os.environ.get('VTOL_RODS', '').split(',') if q]; RODD = (4.0, 4.3, 7.4)      # 봉, 구멍, 둘레 살 지름
SEATSOLID = (244., 284., 44., 48., 90.) if Q4 else (248., 284., 44., 56., 90.)      # 클램프 받침 뒤 옆벽을 꽉 채우는 자리 (x0, x1, 안쪽 y, z0, z1), 덧댐이 있을 때만
def rod_ribs(p):
    r = RODD[2]/2; o = []
    for y, z, a, b in RODS: o.append(m3.Manifold.batch_hull([cyl((a, y, z), (b, y, z), 2*r), cyl((a-r, y, z), (a-r+.1, y, z), .2), box(a+2, b, y-4, y-1.8, 10.5, 11.8)]))
    return both(add(*o)) ^ loft(p, .8, 85, BCUT[2])
def rod_holes(): return both(add(*[add(cyl((a, y, z), (b+2, y, z), RODD[1]), cyl((a+.9, y, z), (a+.9, y-6, z), 1.6)) for y, z, a, b in RODS]))
def j23_block(p):
    (a, b), z, y = J23['x'], J23['z'], J23['y']; k = 95-z; return both(prism_y([(a-k, 95), (a, z), (b, z), (b+k, 95)], y, 60)) ^ loft(p, p['wall']-.5, J23['x0'], b+25)
def j23_rods(D=None, x=None): y, z = J23['rod']; x = x or J23['hx']; return both(cyl((x[0], y, z), (x[1], y, z), D or J23['D']))
def rib23(p, xc, h):      # 이음 2-3 앞 안쪽 테 (옆벽·바닥에 붙은 세모 단면, 양쪽 45도 = 서포트 없음)
    W = p['wall']; return (loft(p, W-.3, xc-h, xc+h)-loft(p, lambda x: W+max(.01, h-abs(x-xc)), xc-h-.5, xc+h+.5)) ^ box(100, BCUT[2], -60, 60, 2, 62)
BOSS = int(__import__('os').environ.get('VTOL_BOSS', 0))
EARUP = (5.0, 3.0) if Q4 else (3.6, 0.)      # 앞 / 뒤 안쪽 나사 덩이를 위로 높이는 양 (구멍 위 가장자리를 굽힘에서 멀리)
EARSOLID = [(x-7., x+8., 25.5, 38., 9.4, z) for x, z in zip(EAR['x'], (22., 20.))] if Q4 else []      # 안쪽 나사 구멍 둘레를 꽉 채움 (x0, x1, |y| 안·밖, z0, z1). make_3mf 와 fea_body 가 같이 씀
POCK = dict(x=(123.2, 281.45), y=38., z=9.55, r=tuple(map(float, os.environ.get('VTOL_PKE', '16:16').split(':'))), c=3.0)      # 타공판이 들어가는 홈: 네 세로 모서리 = 앞뒤로 긴 타원 (x 반지름, y 반지름). 12-26 힘길 검사: R4.5 에서 앞뒤 판 사이 위아래 전단이 몰림. 타공판도 같은 타원 (legs2.plate_mod), 앞뒤 천장 모서리 45도 c (판 윗면 5.9 위라 안 닿음). 12-26 R16 확정. 뒤 벽 281.75 → 281.45: 판 뒤 끝 (281.25) 과 틈 0.5 → 0.2 (남은 틈은 조립 때 에폭시로 채움, 몸통 쪽 이형 필름)
LEGPAD = dict(D=11.0, z=0.10, c=1.5)      # 07 과 틈 0.2 를 일부러 남김 = 조립 때 에폭시 + 랩으로 07 에 맞춰 굳힘 (남는 틈 0.03 까지만 됨, a95). 12-26: 배가 둥글어 07 윗면 (z -0.1) 과 바깥 나사 둘레가 0.13~0.54 떠 있었음 → 나사를 조이면 07 이 휨. 나사 네 자리에만 밑면이 평평한 받침 (07 에 다 덮임). 앞쪽 (출력 때 아래) 은 45도 비탈. 07 쪽을 높이면 07 은 윗면이 베드라 못 뽑고 앞뒤 틈이 달라 두 가지가 됨
def leg_pads(p):
    r, z, c = LEGPAD['D']/2, LEGPAD['z'], LEGPAD['c']; o = add(*[both(m3.Manifold.batch_hull([cyl((x, EARO['y'], z), (x, EARO['y'], z+.01), 2*r), cyl((x-c, EARO['y'], z+c), (x-c, EARO['y'], z+c+1), 2*r), cyl((x, EARO['y'], z+c), (x, EARO['y'], z+c+1), 2*r)])) for x in EARO['x']])
    return o-loft(p, 1.5, 90, BCUT[2])      # 껍질 속으로 1.5 겹침
def pocket_fill(p):
    q = POCK; o = []; (rx, ry), c, e = q['r'], q['c'], .4; X = q['x']
    for x, d in zip(X, (1, -1)):
        arc = [(x+d*rx*(1-math.cos(u)), q['y']-ry*(1-math.sin(u))) for u in np.linspace(0, math.pi/2, 25)]
        if d < 0: arc = [(x-.2-rx+(rx+.2)*math.cos(u), 37.5-ry+(ry+.2)*math.sin(u)) for u in np.linspace(0, math.pi/2, 25)]+[(x-rx-8., q['y']+e)]      # 뒤 모서리: 판 모서리 (끝 281.25, y 37.5) 와 같은 가운데 → 둘레 틈이 고르게 0.2, 옆벽 (틈 0.5) 까지 8 mm 비탈
        for s in (1, -1):
            pl = [(a, s*b) for a, b in arc[1:-1]+[arc[-1] if d < 0 else (x+d*rx, q['y']+e), (x-d*e, q['y']+e), (x-d*e, q['y']-ry)]]; a = sum(pl[i][0]*pl[(i+1) % len(pl)][1]-pl[(i+1) % len(pl)][0]*pl[i][1] for i in range(len(pl))); o.append(m3.Manifold.extrude(m3.CrossSection([pl if a > 0 else pl[::-1]]), q['z']+e+1).translate([0, 0, -1]))
        o.append(prism_y([(x-d*e, q['z']+e), (x+d*(c+e), q['z']+e), (x+d*c, q['z']), (x-d*e, q['z']-c-e)], -q['y']-e, q['y']+e))
    o.append(box(X[1], X[1]+.9, -q['y']+ry-.5, q['y']-ry+.5, -1, q['z']+e))      # 뒤 벽을 앞으로 0.3
    o += [both(m3.Manifold.hull_points([(a, b, z) for a in (X[0]-e, X[1]+e) for b, z in ((q['y']+e, q['z']+e), (q['y']-c-e, q['z']+e), (q['y']-c, q['z']), (q['y']+e, q['z']-c-e))]))]      # 천장과 옆벽 사이 45도 (판 윗면 5.9 위 1 mm 넘게)
    return add(*o) ^ loft(p, .03, X[0]-5, X[1]+5)      # 바닥 겉면까지 (예전에는 z 0.6 부터라 밑에 각진 턱이 남았음)
def ear_blocks():
    """바닥 안쪽 모서리 덩이 4개 + 타공판까지 내려온 기둥. 전에는 귀 나사가 두께 6 타공판에만 걸려 몸통까지 20 mm 외팔보였음 (끌리는 착지에서 판 안전율 약 1.1). 조각 2 는 코 쪽이 바닥 -> 코 쪽 면은 45도. 꼬리 쪽은 길게 비스듬히 낮춤 (딱 끊으면 옆벽 x 283 에 힘이 몰려 1.0)."""
    a = EAR; o = []; c = []
    for x in a['x']:
        for s in (1, -1):
            y, t = s*a['y'], a['top']; x0, x1, xt = x-5.5, x+(6 if x < 200 else 7.5), x+(19 if x < 200 else 24.2); y0, y1 = sorted((s*(a['y']-3.8), s*(a['y']+22)))
            o.append(m3.Manifold.hull_points([(X, Y_, Z_) for Y_ in (y0, y1) for X, Z_ in ((x0-(t-11.9), 11.9), (x0, t), (x1, t), (xt, 12.), (xt, 9.6), (x0-(t-11.9), 9.6))])); o.append(m3.Manifold.batch_hull([cyl((x, y, a['post']), (x, y, a['post']+.2), 9), cyl((x, y, 9.8), (x, y, 10), 9), cyl((x-4.2, y, 9.8), (x-4.2, y, 10), 9)]))
            c.append(cyl((x, y, a['post']-1), (x, y, a['ins']+.1), D_CLR)+cyl((x, y, a['ins']), (x, y, t+(5 if BOSS and x < 200 else 1)+(1.4 if Q4 and x < 200 else 3.4 if Q4 else 0)), D_INS))
            if BOSS:      # 기둥 뿌리 둥글기 3.5 (바닥 z 9.6 과 만나는 모서리), 앞 인서트 구멍 둘레 살을 위로 3.6 mm 높임 (인서트를 위에서 넣으므로 구멍은 위로 뚫림). 코 쪽 45도, 꼬리 쪽 비스듬히
                r = 3.5; z9 = a['post']+r+.1; pr = [(0., a['post']+.05), (4.7, a['post']+.05)]+[(4.5+r*(1-math.cos(u)), a['post']+.1+r*math.sin(u)) for u in np.linspace(.5, math.pi/2, 8)]+[(4.5+r, z9+.4), (0., z9+.4)]
                o.append(m3.Manifold.revolve(m3.CrossSection([pr]), 64).translate([x, y, 0]) ^ box(x-20, x+20, *sorted((s*(a['y']-3.8), s*60)), 0, 40))
                up = EARUP[x > 200]; tc = t+up
                if up: o.append(m3.Manifold.hull_points([(X, Y_, Z_) for Y_ in (s*(a['y']-3.8), s*42.) for X, Z_ in (((x0-up, t-1), (x0-up, t), (x0, tc), (x1, tc), (x1+11, t), (x1+11, 11.5), (x0-up, 11.5)) if x < 200 else ((x0-(tc-12), 12.), (x0, tc), (x1, tc), (x1+17, 12.), (x1+17, 11.5), (x0-(tc-12), 11.5)))]))
    return add(*o), add(*c)
def ear_outer(p):
    """바깥 나사 덩이 4개: 몸통 바닥·옆벽에 붙은 턱. 코 쪽 면 45도 (조각 2 는 코 쪽이 바닥 → 서포트 없이), 꼬리 쪽은 비스듬히 낮춤. 이음고리·이음선은 비킴."""
    a = EARO; o = []; c = []; t = a['top']
    for x in a['x']:
        xe = min(x+18, BCUT[2]-.5)
        for s in (1, -1):
            y0, y1 = sorted((s*(a['y']-7), s*(a['y']+20))); o.append(m3.Manifold.hull_points([(X, Y_, Z_) for Y_ in (y0, y1) for X, Z_ in ((x-5.5-(t-2), 2.), (x-5.5, t), (x+min(8, xe-x-8), t), (xe, 2.))])); c.append(cyl((x, s*a['y'], -5), (x, s*a['y'], a['ins']+.1), D_CLR)+cyl((x, s*a['y'], a['ins']), (x, s*a['y'], t+1), D_INS))
    for q in ([(101.5, 3.), (109.5, 11.), (119.5, 16.6), (123., 16.6), (123., 3.)] if Q4 else [(112., 3.), (112., 11.), (117.6, 16.6), (123., 16.6), (123., 3.)], [(122.9, 9.6), (122.9, 16.6), (143.5, 16.6), (143.5, 9.6)], [(284., 2.), (284., 13.), (291.6, 12.), (296., 11.), *([(304., 11.), (311., 3.), (311., 2.)] if PADS or BOSS else [(296., 2.)])]):      # 12-25 안쪽·바깥 덩이를 하나로 (사이 바닥 2.4 mm 가 뒤로 끌릴 때 1.43 이었음)
        o += [prism_y(q, *sorted((s*(EAR['y']-3.8), s*55))) for s in (1, -1)]
    return (add(*o) ^ box(BCUT[1]+RING12['b']+.4, BCUT[2], -60, 60, 0, 30)) ^ loft(p, .8, 85, BCUT[2]), add(*c)
def fuselage(p, src):
    """속 빈 몸통 4조각 + 이음 고리 2개 + 플러그. 음수 05 까지 뺀 것."""
    X, Z = p['sparX'], p['sparZ']; W = p['wall']
    comps = sorted(trimesh.load(next(src.glob('01_*'))).split(only_watertight=False), key=lambda t: -abs(t.volume))
    old = lambda c: c.bounds[0][2] > 50 and c.bounds[0][0] > 214 and c.bounds[1][0] < 383      # 12-24: 예전 뒤 뚜껑 자리 (턱·받침·자른 자리) 는 HATCH 가 대신
    outer = man(comps[0]); inside = add(*[man(c) for c in comps[1:] if abs(c.volume) > 1 and not old(c)])
    neg = add(*[man(c) for c in trimesh.load(next(src.glob('05_*'))).split(only_watertight=False) if not old(c)])
    import rootconn as RC; neg = neg-both(RC.old_holes())      # 예전 XT60·6핀 구멍 대신 12-19 자동 커넥터 자리
    x0 = p['rings'][0][0]; XS = X_SOLID
    cav = loft(p, lambda x: min(9.0, W+max(0.0, x-(XS-6))), x0, XS)
    cav += loft(p, W, x0, x0+1).translate([-0.9, 0, 0])              # 코 입술 쪽 열기 (스피너·모터)
    # 스파 통 (양 옆벽을 이음) + 천장까지 45도 받침 (조각 2 는 코 쪽이 바닥)
    r = p['sparD']/2+FIT/2+SLV; s = r*math.sqrt(2); top = 30
    arc = [(X+r*math.cos(t), Z+r*math.sin(t)) for t in np.linspace(0, 2*math.pi, 96, endpoint=False)]
    sleeve = prism_y(arc, -70, 70)+prism_y([(X-r/math.sqrt(2), Z-r/math.sqrt(2)), (X+r/math.sqrt(2), Z+r/math.sqrt(2)), (X-s-top, Z+top), (X, Z+top)], -70, 70)
    liner = prism_y([(109.4, .4), (121, 12), (121, .4)], -41, 41)                                 # 바닥 홈 앞벽을 45도로 받침 (조각 2 는 코 쪽이 바닥, 서포트 없이)
    body = outer-(cav-add(inside, sleeve, liner))
    rb = (p['sparD']+FIT)/2; q2 = rb/math.sqrt(2); fl = rb+0.6     # 눕혀 뽑히는 구멍이라 꼬리 쪽을 45도 지붕 + 짧은 다리로 (서포트 없이)
    roof = prism_y([(X+q2, Z-q2), (X+q2, Z+q2), (X+fl, Z+rb*math.sqrt(2)-fl), (X+fl, Z-rb*math.sqrt(2)+fl), (X, Z-1), (X, Z+1)], -80, 80)
    bores = [cyl((X, -80, Z), (X, 80, Z), p['sparD']+FIT), roof, cyl((CP['x'], -80, CP['z']), (CP['x'], 80, CP['z']), CP['d']+PIN_FIT)]
    # 코: 플러그 나사 (옆 2 + 위아래 2), 식힘 구멍 (예전 자리 x 0.75)
    plug = man(trimesh.load(next(src.glob('19_*')))); bb = plug.bounding_box(); xm = (bb[0]+bb[3])/2; H = p['trZ']; D = p['plugDX']
    bores += [cyl((xm+D, -60, H), (xm+D, 60, H), D_CLR), cyl((xm+D, 0, -10), (xm+D, 0, 110), D_CLR)]
    q = lambda v: v*0.75
    cool = both(add(box(q(5-85), q(20-85), q(6), q(16), q(30), q(62)), box(q(18), q(40), q(40), q(80), q(28), q(38))))
    c3 = BCUT[3]; tz = (neg ^ box(600, 610, -20, 20, 0, 90)).bounding_box(); tz = (tz[2]+tz[5])/2; boss = cyl((c3-10, 0, tz), (c3+4, 0, tz), 28.6)
    tail = m3.Manifold.batch_hull([cyl((c3-12, 0, tz), (700, 0, tz), TAIL_D), cyl((c3-14.6, 0, tz), (c3-14.5, 0, tz), TAIL_D-3)]) if Q4 else cyl((c3-14, 0, tz), (700, 0, tz), TAIL_D)           # 꼬리관 길을 한 번에 (칸막이·천장·고리 모두). 12-26: 관 앞끝 (454.2) 앞은 30도 원뿔 (전에는 천장을 0.6 직각으로 파서 모서리 1.31)
    body = body-add(neg, tail, *bores, both(RC.body_cut()))-cool
    # 플러그 나사 자리 4곳에 몸통 속면까지 (틈 0.15) 닿는 받침 -> 나사가 3 mm 벽을 안으로 당기지 않음
    reach = loft(p, W+NOSEB+0.15, xm+D-7.5, xm+D+7.5).translate([-D, 0, 0]); rx = lambda y0, y1, z0, z1: reach ^ box(bb[0], bb[3], y0, y1, z0, z1)
    h = PAD_W/2; cy, cz = (bb[1]+bb[4])/2, (bb[2]+bb[5])/2
    plug = add(plug, rx(bb[4]-3, 60, H-h, H+h), rx(-60, bb[1]+3, H-h, H+h), rx(-h, h, bb[5]-3, 120), rx(-h, h, -20, bb[2]+3))
    if NOSEB:      # 몸통 쪽 덧살: 뒤 끝 2 mm 는 45도 (뽑을 때 뒤가 바닥이라 처마가 됨), 뚜껑 앞 혀 (x -13.2) 와 0.3 띄움
        xa_, xb_ = xm+D-7.5, xm+D+7.25; sh_ = loft(p, W-.3, xa_, xb_)-loft(p, lambda x: W+max(.01, min(NOSEB, xb_-x)), xa_-1, xb_+1)
        body = (body+((sh_ ^ add(box(-99, 99, -60, 60, H-h, H+h), box(-99, 99, -h, h, -20, 120)))-add(*bores[-2:]))).simplify(.02)
    at = (reach ^ box(xm-.1, xm+.1, -60, 60, H-2, H+2)).bounding_box(); up = (reach ^ box(xm-.1, xm+.1, -2, 2, -20, 120)).bounding_box()
    plug = plug-add(*[cyl((xm, s_*(at[4]-8), H), (xm, s_*(at[4]+3), H), D_INS) for s_ in (1, -1)], cyl((xm, 0, up[2]-3), (xm, 0, up[2]+8), D_INS), cyl((xm, 0, up[5]-8), (xm, 0, up[5]+3), D_INS))
    LC, LG = lid_body(p, plug.translate([p['plugDX'], 0, 0]), outer); HC, HG = hatch_body(p, outer); body = (body+LG+HG)-add(LC, HC); import nose_mount as NM; plug = NM.plug(plug, H, D)      # 12-24 모터 구멍은 실물 AT3520 (Ø25 원, 막힌 축 구멍, 바람·전선 창), 겉모양 그대로 -> 몸통 1 그대로. 12-23 배터리 윗뚜껑: 윗면 자름 + 테두리 턱 (코 플러그를 밀어 넣는 길은 비움)
    seat = RC.wing_cut()    # 날개 쪽 커넥터 자리 (12-19 전: 05 에 있던 XT60·6핀)
    # 이음: 조각 2 -> 3 은 조각 2 에 붙은 입술, 1|2 와 3|4 는 둘 다 바닥 면이라 따로 뽑는 고리
    # 꼬리 칸막이를 조각 3 바닥까지 두껍게 (안 하면 4.5 mm 떠서 뽑힘), 고리 들어갈 홈은 남김
    body += loft(p, 5.3, c3-5, c3, (c3, -1))-cyl((c3-9, 0, tz), (c3+9, 0, tz), 22.4)
    c2 = BCUT[2]; lid = box(200, 400, -47.6, 47.6, 52, 120)
    lip = (loft(p, W-0.3, c2-9, c2-0.05)+loft(p, 3.15, c2-2, c2+8))-loft(p, lambda x: W+min(2.15, max(-0.2, x-(c2-7.87))), c2-9.5, c2+9)
    if FL23: lip += (loft(p, 3.15, c2+6, c2+8+FL23)-loft(p, W+2.15, c2+5, c2+9+FL23)) ^ box(c2+6, c2+8+FL23, -100, 100, -20, 15)
    lip = lip-neg-lid-add(HG, HG.translate([0, 0, -.3]), both((HG ^ box(200, 400, 0, 80, 0, 150)).translate([0, .3, 0])), box(c2, c2+9, -60, 60, J23['z']-LIPCUT, J23['z']+5))      # 12-24 뒤 뚜껑 테두리가 조각 3 에도 있어 그 자리 입술은 뺌
    body += rib23(p, *RIB23).simplify(.05)-add(neg, HC)      # 정리 = STL 반올림에서 안 닫히던 실금 없애기
    if PADS: body += (pads(p)-add(neg, HC, LC, tail, *bores, both(RC.body_cut()))-cool).simplify(.05)
    eb, ec = ear_blocks(); bs_ = box(BSTOP['x1']-14.3, 170, -BSTOP['y1']-.5, BSTOP['y1']+.5, 12, 30); eb -= bs_; body = (body+(eb ^ loft(p, .8, 100, 300)))-(ec ^ box(100, 300, -40, 40, 0, 40)); body = body+(eb ^ box(100, 300, -40.5, 40.5, 5, 9.7))-ec; ob, oc = ear_outer(p); body = body+((ob+rod_ribs(p) if RODS else ob)-bs_)-oc-ec      # ec 다시: 12-25 안쪽·바깥 덩이를 이은 살이 안쪽 인서트 구멍을 메우지 않게
    body -= add(*[cyl((x, s*30., 9.4), (x, s*30., 17.6), D_INS) for x in (157.5, 247.5) for s in (1, -1)])      # 타공판 장착 구멍 4개: 귀 덩이가 메운 것을 다시 뚫음 (12-24 출력 검사)
    if Q4: body += pocket_fill(p)-ec-oc
    if Q4: body += leg_pads(p)-ec-oc      # 12-26 다리 받침 07 바깥 나사 밑 평평한 받침
    body -= j23_rods()
    if RODS: body -= rod_holes()
    c1 = BCUT[1]; w1, w3 = c1+RING12['b']+(.9 if SCARF else .4), c3-4.4      # 12-25 출력 파일 검사: 몸통이 이음 뒤 (1-2) / 앞 (3-4) 로 넓어져 고리 끝이 좁은 입구를 못 지나갔음 (모서리 0.72 mm) -> 넓어진 만큼 몸통 속에 살을 채워 고리 길이만큼 곧게 (접착 틈 0.15 그대로)
    body += ((loft(p, W-.5, c1, w1)-loft(p, W+.02, c1-1, w1+1, (c1, 1)))-LC-(box(c1-1, w1+1, -LID['hy'], LID['hy'], 60, 120) if Q4 else m3.Manifold()))+((loft(p, W-.5, w3, c3)-loft(p, W+.02, w3-1, c3+1, (c3, -1)))-tail)      # 0.02 = 면이 겹치지 않게 (고리도 그쪽은 0.02 더 안쪽)
    body += ((loft(p, W-.5, c3-TAILX, c3-8)-loft(p, lambda x: W+min(TAILTOP, max(.3, x-(c3-TAILX+1))), c3-TAILX-1, c3-7)) ^ box(c3-TAILX, c3-8, -24.6 if Q4 else -24, 24.6 if Q4 else 24, 50, 80))-tail      # 12-25: 꼬리관 통 바로 앞 지붕 (순간 하중 1.38): 꼬리가 아래로 휘청일 때 층 사이 당김. 안쪽으로 두껍게, 앞은 45도
    if FL12: body += (loft(p, W-.5, w1-1, w1+FL12)-loft(p, W+.02, w1-2, w1+FL12+1, (c1, 1))) ^ box(w1-1, w1+FL12, -24.6, 24.6, -20, 20)
    P = [body ^ box(BCUT[i], BCUT[i+1], -100, 100, -50, 150) for i in range(4)]
    P[1] = P[1]+lip
    col1 = collar(p, c1, RING12['a'], RING12['b'], 1, RING12['t'])-LC      # 바닥까지 한 바퀴 (끈 다리는 고리 위에 붙음)
    if SCARF: col1 = (loft(p, lambda x: 3.15+.02*(x > c1), c1-RING12['a'], c1+RING12['b'], (c1, 1))+scarf(p, .15, 36.2, .56*SCARF))-loft(p, 3.15+RING12['t'], c1-40, c1+40, (c1, 1))-LC      # 속은 한 번에 비움 (겹친 면이 안 생기게)
    if FL12: e_ = c1+RING12['b']; col1 += (loft(p, 3.17, e_-1, e_+FL12, (c1, 1))-loft(p, 3.15+RING12['t'], e_-2, e_+FL12+1, (c1, 1))) ^ box(e_-1, e_+FL12, -24, 24, -20, 20)
    col2 = collar(p, c3, 4, 8, -1)-cyl((c3-10, 0, tz), (c3+9, 0, tz), 28.6)-tail      # 12-25: 꼬리관 통 자리를 고리 끝까지 비움 (뒤 4 mm 가 이어져 있어 통에 걸려 안 들어갔음)
    if CLW: import clamp_seat as CS; P[1] = man(tm(CS.wall(p, clean(P[1]), CLW)))      # 메시로 한 번 바꿔 정리 (안 하면 STL 로 저장할 때 안 닫힘)
    return [clean(m) for m in P], [clean(col1), clean(col2)], plug, seat

def main():
    src = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else SRC     # 12-19: 몸통 원본은 v3_src (코 한 곡선). v2 를 쓰면 겉 (옛 코) 과 속 (지금 페이지) 이 어긋남
    dst = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else OUT
    dst.mkdir(exist_ok=True)
    p = v3_params.read(); D = design(p, src)
    for f in sorted(src.glob('*.stl')):
        if f.name[:3] in ('04_', ): shutil.copy2(f, dst/f.name)
        elif f.name[:3] in ('06_', '07_', '08_', '09_', '10_'): continue      # 12-24 타공판·다리·짐판: 아래 legs2 가 만듦 (레일 09 는 없앰)
        elif f.name[:3] not in ('01_', '02_', '03_', '05_', '19_')+TAIL_OLD: clean_copy(f, dst/f.name)      # 12-20 검사: 면 방향이 안쪽·두께 0 면·겹친 덩어리 -> 한 덩어리로 정리 (모양은 그대로)
    save_safe(rear_lid(p, src), dst/'10_뚜껑_x0.75.stl')      # 12-24 나사로 묶는 뒤 뚜껑 (비행기 자리)
    vtail_save(dst)      # 12-23 V 꼬리 (원본의 11~18 ㅗ 꼬리는 안 씀)
    raw = man(trimesh.load(next(src.glob('02_*+Y*'))))
    FP, COL, plug, seat = fuselage(p, src)
    import legs2 as L2; L2.save_all(dst, p, add(*FP), COL[0])
    wing = clean(raw-add(D['bores'], D['pocket'], D['groove'], D['wires'], seat, loft(p, -ROOT_GAP, 100, 450), loft(p, -ROOT_GAP-ROOT_REL[1], ROOT_REL[0], 450), *([loft(p, -ROOT_GAP-ROOT_CON[1], 100, ROOT_CON[0])] if ROOT_CON[1] else [])))
    import pitot as PI; pc = PI.cuts(raw)      # 12-19 피토관: 오른쪽 날개만 팜
    save(wing-pc, dst/'02_날개_오른쪽(+Y)_한덩어리_참고용_구멍있음_x0.75.stl')
    save(mir(wing), dst/'02_날개_왼쪽(-Y거울)_한덩어리_참고용_구멍있음_x0.75.stl')
    servo = man(trimesh.load(next(src.glob('04_*+Y*'))))
    cuts = [c or D['pocketY'][1] for c in CUTS]; ys = [0]+cuts+[2000]
    rods = add(*[rodhole(_midz(raw, c), c) for c in cuts])
    w2 = wing-servo-rods
    for i in range(5):
        c = w2 ^ box(0, 600, ys[i], ys[i+1], -50, 200)
        a, b = (UP_L, UP_R) if i in TIP_DOWN else (UP_R, UP_L)        # 조각 1·5 는 날개 끝 쪽이 바닥
        save(clean(c-pc), dst/f'02_날개조각_오른쪽_{i+1}of5_세움_x0.75.stl', a)
        save(mir(c), dst/f'02_날개조각_왼쪽_{i+1}of5_세움_x0.75.stl', b)
    up, dn = PI.holder(); save(up, dst/'26_피토_꽂이_위_PLA100.stl', np.eye(3)); save(dn, dst/'26_피토_꽂이_아래_PLA100.stl', [[1, 0, 0], [0, -1, 0], [0, 0, -1]]); save(PI.cover(raw), dst/'27_피토칸_덮개_PLA100.stl', [[0, 0, 1], [1, 0, 0], [0, 1, 0]])      # 꽂이는 가른 면이 바닥, 덮개는 세움
    import rootconn as RC; save(RC.holder_body(), dst/'28_뿌리커넥터_꽂이_몸통_PLA100_같은것2개.stl', UP_R); save(RC.holder_wing(), dst/'28_뿌리커넥터_꽂이_날개_PLA100_같은것2개.stl', UP_L)
    for m, n, a, b in zip(aileron(src), ('안쪽', '바깥쪽'), (UP_L, UP_R), (UP_R, UP_L)):      # 둘 다 자른 면이 바닥
        save(m, dst/f'03_에일러론조각_오른쪽_{n}_세움_x0.75.stl', a); save(mir(m), dst/f'03_에일러론조각_왼쪽_{n}_세움_x0.75.stl', b)
    save(D['block'], dst/'20_붐날개_허브_오른쪽_PLA100_x0.75.stl', UP_R); save(mir(D['block']), dst/'20_붐날개_허브_왼쪽_PLA100_x0.75.stl', UP_L)
    for s, q in (('오른쪽', D['collars']), ('왼쪽', D['collars_L'])):
        for n, m in q.items(): save(m, dst/f"24_붐관_고리_{s}_{'앞' if n[0] == 'F' else '뒤'}_{n}_PLA100.stl", DN_X if n[0] == 'R' else UP_X)      # 쐐기가 위, 글자는 옆
    for i, (m, ax) in enumerate(zip(FP, (DN_X, UP_X, DN_X, UP_X))):
        save(m, dst/f"01_몸통조각_{i+1}of4_{('앞코', '가운데', '뒤', '꼬리쪽')[i]}_세움_x0.75.stl", ax)
    import coupons as CO; CO.save_all(dst)      # 12-25 재료 시편
    import test_pieces as TP; TP.save_all(dst, p, src, FP[2], rear_lid(p, src))      # 12-24 먼저 뽑는 시험 조각
    save(COL[0], dst/'01_몸통_이음고리_조각1-2_x0.75.stl', UP_X); save(COL[1], dst/'01_몸통_이음고리_조각3-4_x0.75.stl', UP_X)
    save(plug, dst/'19_코_모터받침플러그_PETG_인서트구멍추가_x0.75.stl', DN_X)      # 12-24: 뒤 (배터리 쪽 막힌 벽) 가 바닥 -> 축 구멍·인서트 구멍이 위로 열림, 서포트 없이
    import nose_mount as NM; H_ = p['trZ']; save(NM.adapter(H_), dst/'32_모터어댑터_AT3520_PETG.stl', UP_X); save(NM.ring(H_, p['plugDX']), dst/'33_코_연장고리_PLA.stl', DN_X)
    save(battery_lid(p, src), dst/'29_배터리뚜껑_PLA.stl', DN_X)      # 12-23: 뒤 끝이 바닥 (세움), 서포트 없이
    for m, n in zip(strap_legs(p), ('앞', '뒤')): save(m, dst/f'30_배터리끈다리_{n}_PLA.stl', UP_R)      # 끈 굴 단면이 바닥
    for m, n, a in zip(battery_stop(p), ('받침', '꽂는판'), (np.eye(3), UP_X)): save(m, dst/f'31_배터리뒤멈춤_{n}_PLA.stl', a)      # 받침 = 바닥판이 바닥, 판 = 눕힘
    bu = man(trimesh.creation.annulus(BUSH[1]/2, BUSH[0]/2, BUSH[2], sections=96)); save(bu, dst/'21_스파부싱_PETG_같은것2개_x0.75.stl', np.eye(3))
    # 클램프 6개: 왼쪽은 거울. 출력 자세: 받침·턱은 벽 쪽(+y)이 바닥, 레버는 팔 안쪽 면이 바닥
    if CLW: import clamp_seat as CS; r_ = CS.receiver(CLW); save(r_, dst/'22_날개볼트_받침_오른쪽_PETG.stl', [[1, 0, 0], [0, 0, 1], [0, -1, 0]]); save(mir(r_), dst/'22_날개볼트_받침_왼쪽_PETG.stl', [[1, 0, 0], [0, 0, -1], [0, 1, 0]])      # 벽 쪽 면이 바닥
    for n, m, ax in () if CLW else zip(('받침', '턱', '레버'), clamp(), ([[1, 0, 0], [0, 0, 1], [0, -1, 0]], [[1, 0, 0], [0, 0, 1], [0, -1, 0]], [[0, 0, 1], [1, 0, 0], [0, 1, 0]])):
        am = [[0, 0, 1], [1, 0, 0], [0, 1, 0]] if n != '레버' else [[1, 0, 0], [0, 0, 1], [0, -1, 0]]
        save(m, dst/f'22_날개클램프_{n}_오른쪽_PETG100_x0.75.stl', ax); save(mir(m), dst/f'22_날개클램프_{n}_왼쪽_PETG100_x0.75.stl', am)
    # 클램프 시험대 (오른쪽): 몸통 조각 2 의 옆벽·천장 한 토막 + 날개 뿌리 한 토막
    big = lambda m: max(m.decompose(), key=lambda c: c.volume())
    save(big(FP[1] ^ box(247, 282, 39, 60, 28, 95)), dst/'23_시험대_몸통벽_오른쪽_x0.75.stl', UP_X)
    save(big(w2 ^ box(243, 291, 40, 78, 50, 100)), dst/'23_시험대_날개토막_오른쪽_x0.75.stl', UP_L)
    p = {k: v for k, v in p.items() if k != 'rings'}
    q = dict(p, cuts=cuts, rod=ROD, pocketY=D['pocketY'], fit=FIT)
    json.dump(q, open(sys.argv[3], 'w'), indent=1) if len(sys.argv) > 3 else None
TAIL_OLD = ('11_', '12_', '13_', '14_', '15_', '16_', '17_', '18_')      # 12-23: 예전 ㅗ 꼬리 (원본 폴더에만 남김)
VT_FILES = {'V 꼬리 가운데 블록': '11_V꼬리_가운데블록_PLA.stl'}
for s_, n_ in (('오른쪽', '오른쪽'), ('왼쪽', '왼쪽')):
    VT_FILES.update({f'V 판 {s_} 고정 뿌리': f'12_V판_{n_}_고정_1of2_뿌리_세움.stl', f'V 판 {s_} 고정 끝': f'12_V판_{n_}_고정_2of2_끝_세움.stl',
                     f'러더베이터 {s_} 뿌리': f'13_러더베이터_{n_}_1of2_뿌리_세움.stl', f'러더베이터 {s_} 끝': f'13_러더베이터_{n_}_2of2_끝_세움.stl'})
def vtail_local():      # 출력 자세: 판 조각은 판 자리 (u, v, w) 그대로 (w = 판 길이 = 출력 Z, 이음 쪽이 바닥). 왼쪽은 v 거울 (진짜 왼쪽 판과 같은 모양)
    import vtail as VTL; out = {'V 꼬리 가운데 블록': (VTL.block(), DN_X)}
    for side, n_ in ((1, '오른쪽'), (-1, '왼쪽')):
        F, R = VTL.panel_fixed(side), VTL.rudder(side); f = (lambda m: m) if side > 0 else (lambda m: m.mirror([0, 1, 0]))
        for k_, m_ in (('고정', F), ('러더베이터', R)):
            a_, b_ = f(m_ ^ box(0, 2000, -100, 100, -10, VTL.SPLIT)), f(m_ ^ box(0, 2000, -100, 100, VTL.SPLIT, 1000))
            if k_ == '고정': out[f'V 판 {n_} 고정 뿌리'], out[f'V 판 {n_} 고정 끝'] = (a_, np.eye(3)), (b_, np.eye(3))
            else: out[f'러더베이터 {n_} 뿌리'], out[f'러더베이터 {n_} 끝'] = (a_, np.eye(3)), (b_, np.eye(3))
    return out
def vtail_save(dst):
    for k, (m, ax) in vtail_local().items(): save(m, dst/VT_FILES[k], ax)
def _midz(raw, y):
    s = raw ^ box(ROD[0]-.2, ROD[0]+.2, y-.2, y+.2, 0, 200); b = s.bounding_box(); return (b[2]+b[5])/2
if __name__ == '__main__': main()
