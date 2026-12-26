"""출력 폴더 (make_v3.OUT) 의 STL -> Bambu Studio 프로젝트 3mf (P1S 0.4, Textured PEI). 쓰는 법: python tools/make_3mf.py <v3 폴더> <작업 폴더> [파일 이름 일부]
사용자 프리셋 (비행기 위아래2, PLA 비행기 213) 은 읽기만 함. 슬라이스는 Bambu Studio CLI (창 없음), 프린터로는 아무것도 안 보냄."""
import sys, os, json, zipfile, pathlib, subprocess, math, re, uuid
from concurrent.futures import ThreadPoolExecutor
import numpy as np, trimesh, manifold3d as m3
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M
BBL = pathlib.Path('C:/Program Files/Bambu Studio/resources/profiles/BBL'); EXE = 'C:/Program Files/Bambu Studio/bambu-studio.exe'
USER = pathlib.Path(os.environ['APPDATA'])/'BambuStudio/user/3291177364'
BED, STRIDE, BRIM = 256.0, 256.0*1.2, 9.0

def merge(base, top):      # 'nil' 은 부모 값
    out = dict(base)
    for k, v in top.items():
        if isinstance(v, list) and 'nil' in v:
            b = base.get(k, v); b = b if isinstance(b, list) else [b]; v = [b[min(i, len(b)-1)] if x == 'nil' else x for i, x in enumerate(v)]
        out[k] = v
    return out
def system(kind, name):
    d = json.load(open(BBL/kind/f'{name}.json', encoding='utf-8')); b = system(kind, d['inherits']) if d.get('inherits') else {}
    for i in d.get('include', []): b = merge(b, system(kind, i))
    return merge(b, d)
def preset(kind, f):
    d = json.load(open(USER/kind/f'{f}.json', encoding='utf-8')); return merge(system(kind, d['inherits']), d)
def flat(d, name, typ):
    d = dict(d); d.update(name=name, type=typ); d['from'] = 'system'; d.pop('include', None); d.pop('instantiation', None); d.pop('setting_id', None); inh = d.pop('inherits', ''); return d

# ---- 부품 설정. 값이 없는 것은 사용자 프리셋 그대로 (벽 1 · 자이로이드 5 % · 바깥벽 0.5 · 브림 9)
SOL = dict(sparse_infill_density='100%', sparse_infill_pattern='zig-zag')
def w(n, f=None): return dict(wall_loops=str(n), **({} if f is None else dict(SOL) if f == 100 else dict(sparse_infill_density=f'{f}%')))
SUP = dict(enable_support='1'); SU2 = dict(SUP, support_threshold_angle='20', support_on_build_plate_only='1'); SU3 = dict(SU2, support_threshold_angle='30')     # 예전 출력본 값 (몸통·날개·뚜껑 20도, 꼬리 30도). 다리·레일은 프리셋 45도
SH = dict(top_shell_layers='6', bottom_shell_layers='4')      # PETG 힘받는 부품은 위 6 · 아래 4 겹 (블록 무게를 잰 설정)
SH8 = dict(top_shell_layers='8', bottom_shell_layers='8')      # 12-26 다리 모서리 08: 벽 4줄 1.7 mm·위아래 8겹 1.6 mm, 나머지 15 % (fea_leg56 이 이 채움으로 풂)
ROT = dict(tipdown=[[1, 0, 0], [0, 0, 1], [0, -1, 0]], side=[[0, 0, 1], [1, 0, 0], [0, 1, 0]], flip=[[1, 0, 0], [0, -1, 0], [0, 0, -1]], xdown=[[0, 1, 0], [0, 0, 1], [1, 0, 0]], xup=[[0, 0, 1], [0, 1, 0], [-1, 0, 0]])
# (STL 이름 앞부분, 설정, 높이 범위 [(아래, 위, 설정)], 돌리기, 덩어리 고르기)
def P(stl, cfg=None, rng=(), rot=None, pick=None, mods=None): return dict(stl=stl, cfg=cfg or {}, rng=list(rng), rot=rot, pick=pick, mods=mods)
# ---- 부분 보강 (수정자 볼륨). 비행기 좌표 (오른쪽), 왼쪽은 거울. 채움만 바꿈 -> 겉벽이 안 끊김.
#   껍질 = 구멍 둘레 100 % 동심원 채움 (벽을 1줄 / 2줄 더한 것과 같은 두께), 채움 = 힘이 들어오는 자리의 속 채움
SX, SZ, PX, PZ = 182.556, 77.707, M.CP['x'], M.CP['z']      # 스파, 클램프 핀
HX0, HX1 = M.hub_x()[2:]       # 허브 주머니 앞뒤 (12-19)
W1, W2 = 1.1, 1.5                # 구멍 가장자리에서 껍질 바깥까지 (구멍 보정 0.1 + 벽 0.5 + 0.45 / 0.9)
SHELL = dict(sparse_infill_density='100%', sparse_infill_pattern='concentric'); fill = lambda n: dict(sparse_infill_density=f'{n}%')
def cy(x, z, d, e, y0, y1): return M.cyl((x, y0, z), (x, y1, z), d+2*e)
def bx(x0, x1, y0, y1, z0=0, z1=150): return M.box(x0, x1, y0, y1, z0, z1)
def wingmods(i):     # 'rods' = 조각 맞춤 봉 구멍 둘레 (자르는 y), 'screws' = 커넥터 나사 구멍 둘레, 'pocket' = 블록 주머니 둘레 -> modmesh 에서 만듦
    full = lambda y0, y1, n: (bx(0, 600, y0, y1, -50, 200), fill(n))         # 단면 전체 띠
    # 12-19: 붐 쪽 자리는 손값 대신 블록 주머니 (a ~ c = 조각 2|3 경계) 와 안쪽 스파 끝 E 에서 계산 (예전 a 305.7, c 339.3, E 375 -> 값은 그대로)
    D = M.design(params()); a, c = D['pocketY']; E = params()['sparEnd']
    if i == 1: return [('뿌리 전체 채움', *full(41, 124, 15)), ('커넥터 자리 채움', bx(197, 248, 30, 60), fill(15)),
                       ('뿌리 스파 채움', bx(SX-15, SX+15, 30, 82), fill(15)), ('핀 채움', bx(PX-11, PX+11, 30, 125), fill(15)),
                       ('뿌리 스파 껍질', cy(SX, SZ, 20.4, W1, 30, 124), SHELL), ('핀 껍질', cy(PX, PZ, 10.3, W1, 30, 125), SHELL),
                       ('커넥터 나사 껍질', ('screws',), SHELL), ('맞춤 봉 껍질', ('rods', 193.5), SHELL),
                       *([('뿌리 겉면 안쪽 한 줄 더', ('skin', *M.WROOT['wall'][:4], .5+.45*(M.WROOT['wall'][4]-1)), SHELL)] if M.WROOT['wall'] else []), *([('뿌리 면 꽉 채움', bx(*M.WROOT['solid']), dict(SOL))] if M.WROOT['solid'] else [])]      # 12-25 옆힘 (fea_local wside, A3W2): 뿌리 판이 몸통 옆벽에 눌림. 겉벽은 안 끊고 속에 한 줄 (concentric)
    if i == 2: return [('이음 띠 2-3', *full(c-10, c+5.7, 20)), ('블록 주머니 채움', bx(HX0-6, HX1+6, a-7.7, c+5.7), fill(25)), ('스파 껍질', cy(SX, SZ, 20.4, W1, a-15.7, a+.3), SHELL),
                       ('블록 주머니 껍질', ('pocket',), SHELL), ('맞춤 봉 껍질', ('rods', 193.5, c), SHELL),
                       *[('전선 창 앞 끝 밑면 채움', bx(x-w_/2-5, x+w_/2+5, params()['boomY']+M.W_OUT_D[0]-M.NOSE*w_-5, params()['boomY']+M.W_OUT_D[0]+6, 60, 73.), fill(100)) for x, _, w_ in (M.W_PWR, M.W_SIG)]]
    if i == 3: return [('이음 띠 2-3', *full(c-5.3, c+10, 20)), ('주머니 옆 채움', bx(HX0-6, HX1+6, c-4.3, c+4.7), fill(25)), ('관 바뀌는 곳 채움', bx(SX-15, SX+15, E-11, E+17), fill(15)),
                       ('주머니 옆 스파 껍질', cy(SX, SZ, 20.4, W1, c-4.3, c+5.7), SHELL), ('안쪽 관 끝 껍질', cy(SX, SZ, 20.4, W1, E-15, E+6), SHELL),
                       ('바깥 관 끝 고리 껍질', cy(SX, SZ, M.RING_O[0], W1, E+3.5, E+3.75+M.RING_O[1]+1), SHELL), ('바깥 관 시작 껍질', cy(SX, SZ, 14.4, W1, E+1, E+25), SHELL), ('맞춤 봉 껍질', ('rods', c, M.CUTS[2]), SHELL)]
    if i == 4: return [('피토 칸 둘레', bx(144, 182, 588, 672), fill(40))]      # 12-19 오른쪽만: 덮개 나사·꽂이 자리
    return []
def wall3(k):      # 12-24 구조 해석에서 약한 곳만 벽 3줄 (make_v3.WALL3 = fea_body 와 같은 자리). k = 몸통 조각 번호
    a, b = M.BCUT[k-1], M.BCUT[k]; return [(f'벽 3줄 {i+1} (12-24 구조 해석)', bx(max(x0, a), min(x1, b), -60, 60, z0, z1), w(3)) for i, (x0, x1, _, z0, z1) in enumerate(M.WALL3) if min(x1, b)-max(x0, a) > 1]
def solid23(k): a, b, y, c, d = M.SOLID23; x = (max(a, M.BCUT[k-1]), min(b, M.BCUT[k])); return [(f'이음 2-3 위쪽 덩이 {n} (꽉 채움, 맞춤 봉 자리)', bx(*x, *sorted((s*y, s*60)), c, d), w(3, 100)) for n, s in (('오른쪽', 1), ('왼쪽', -1))]
def padmods(k):      # 옆벽 덧댐 (make_v3.PADS) 자리
    a, b = M.BCUT[k-1], M.BCUT[k]+(8 if k == 2 else 0); return [(f'덧댐 {i+1} {n}', bx(max(x0, a), min(x1, b), *sorted((s*y, s*70)), z0, z1), w(3, round(100*M.PADF))) for i, (x0, x1, y, z0, z1) in enumerate(M.padzone()) if min(x1, b)-max(x0, a) > 1 for n, s in (('오른쪽', 1), ('왼쪽', -1))]
def rodmods():      # 안 C: 카본 봉 둘레 살, 클램프 받침 뒤 옆벽 (꽉 채움)
    S = M.SEATSOLID; return [(f'카본 봉 둘레 {i+1} {n}', bx(a-4, b, *sorted((s*(y-4.2), s*(y+4.2))), z-5.5, z+5.5), w(4, 100)) for i, (y, z, a, b) in enumerate(M.RODS) for n, s in (('오른쪽', 1), ('왼쪽', -1))]+([(f'클램프 받침 뒤 옆벽 {n} (꽉 채움)', bx(S[0], S[1], *sorted((s*S[2], s*60)), S[3], S[4]), w(4, 100)) for n, s in (('오른쪽', 1), ('왼쪽', -1))] if M.PADS else [])
def lidmods(k): return [(f'배터리 뚜껑 나사 받침 {i+1} {n} (꽉 채움)', bx(a, b, *sorted((s*c, s*d)), e, f), w(3, 100)) for i, (a, b, c, d, e, f) in enumerate(M.LIDSOLID) if M.BCUT[k-1] < a < M.BCUT[k] for n, s in (('오른쪽', 1), ('왼쪽', -1))]      # 12-26
def connpad(): a, b, y, c, d = M.CONNPAD; return [(f'커넥터 창 둘레 {n} (벽 4줄, 꽉 채움)', bx(a, b, *sorted((s*y, s*60)), c, d), w(4, 100)) for n, s in (('오른쪽', 1), ('왼쪽', -1))]
def band23(k): J = M.BCUT[2]; a, b = (J-9 if k == 2 else J-.1), J+8.5; return [('이음 2-3 띠 (꽉 채움)', bx(a, b, -60, 60, -10, 120), w(3, 100))]      # 12-25: 안쪽 테·입술·맞댄 벽. 해석은 속이 찬 것으로 풀었는데 입술 (두께 1.45) 이 55 % 만 차 있었음
def vmods(): import vtail as VTL; return [('관 구멍 둘레 (꽉 채움)', VTL.rodfill(), w(3, 100))]
def bodymods():      # 몸통 조각 2: 스파 통 (x 164~200) 과 클램프 자리 (x 252~281) 는 단면 전체 벽 2줄 15 % (예전 높이 범위와 같음)
    return [('스파 통 띠', bx(164, 200, -60, 60, -10, 120), w(2, 15)), ('이음고리 띠 (12-24, 껍질 3 mm 가 거의 속이 참: 고리 힘을 안·바깥 벽에 같이 넘김)', bx(M.BCUT[1]-.1, M.BCUT[1]+20, -60, 60, -10, 120), w(3)), ('뚜껑 띠 (12-24, 튀는 착지 15.6 g)', bx(M.BCUT[1]+20, 164, -60, 60, -10, 120), w(2)), ('클램프 띠', bx(252, 281, -60, 60, -10, 120), w(2, 15))]+wall3(2)+padmods(2)+lidmods(2)+solid23(2)+[(f'다리 나사 덩이·배 밑 바닥 {i+1} (벽 4줄 40 %)', bx(max(a, M.BCUT[1]), min(b, M.BCUT[2]+8), -60, 60, c, d), w(4, 40)) for i, (a, b, c, d) in enumerate(M.LEGBOX)]+[(f'다리 안쪽 나사 구멍 둘레 {i+1} {n} (꽉 채움)', bx(a, b, *sorted((s*c, s*d)), e, f), w(4, 100)) for i, (a, b, c, d, e, f) in enumerate(M.EARSOLID) for n, s in (('오른쪽', 1), ('왼쪽', -1))]+band23(2)+connpad()+rodmods()+[('이음고리 1-2 겹친 자리 (꽉 채움)', bx(M.BCUT[1]-.1, M.BCUT[1]+M.RING12['b'], -60, 60, -10, 120), w(3, 100))]
def wing(s, i): return P(f'02_날개조각_{s}_{i}of5', dict(SU2, top_shell_layers=str(max(2, round(M.WROOT['top']/.2)))) if i == 1 else None, mods=(wingmods, i, s) if i < 4 or (i == 4 and s == '오른쪽') else None)
CL = dict(w(6, 100)); JAW = dict(CL, xy_hole_compensation='0')     # 턱은 구멍 보정을 끔 (용수철 판 두께·틈이 바뀌지 않게)
clampset = lambda s: [P(f'22_날개볼트_받침_{s}', CL)] if M.CLW else [P(f'22_날개클램프_받침_{s}', CL), P(f'22_날개클램프_턱_{s}', JAW), P(f'22_날개클램프_레버_{s}', CL)]
HUB = lambda s: P(f'20_붐날개_허브_{s}', dict(w(4, 100), brim_width='5')); RINGS = [] and [P('24_붐관_고리_'+n, dict(w(4, 100), brim_width='5')) for n in ('오른쪽_앞', '오른쪽_뒤', '왼쪽_앞', '왼쪽_뒤')]; BUSH = P('21_', w(4, 100))
JOBS = {
 'PLA_0_먼저_시험조각3': ('PLA', [('1 뒤 뚜껑 나사 자리 (뚜껑 + 몸통) · 2 카본관 맞춤 · 3 다리 모서리 이음 1 + 마개 1', [P('40_시험1_뚜껑', dict(SU2, **w(3, 15))), P('40_시험1_몸통', dict(w(3, 15), brim_width='5')), P('40_시험2', dict(w(4, 15), brim_width='4')), P('08_', dict(w(4, 15), **SH8, brim_width='5')), P('36_', dict(w(4, 100), brim_width='5'))])]),
 'PLA_0_먼저_재료시편': ('PLA', [('층 사이 5 (세움) · 층 안 3 (눕힘)', [P('41_시편1', dict(w(4, 100), brim_width='6'))]*5+[P('41_시편2', dict(w(4, 100), brim_width='3'))]*3), ('접착 5쌍 (갈래 5 + 혀 5)', [P('41_시편3_접착_갈래', dict(w(3, 100), brim_width='3'))]*5+[P('41_시편3_접착_혀', dict(w(3, 100), brim_width='3'))]*5)]),
 'PLA_0_클램프시험대': ('PLA', [('시험대', [P('23_시험대_몸통벽', dict(w(2, 15), brim_width='5')), P('23_시험대_날개토막', dict(w(2, 15)))])]),
 'PLA_1_몸통': ('PLA', [('몸통 1 앞코 (서포트, 12-23 윗뚜껑 앞 끝)', [P('01_몸통조각_1of4', SU2, [(0, M.RING12['a'], w(3, 100)), (M.RING12['a'], 18, w(3)), (18, 24, w(2))], mods=(lambda: wall3(1)+lidmods(1), None, 1))]), ('몸통 2 가운데 (서포트)', [P('01_몸통조각_2of4', SU2, mods=(bodymods, None, '오른쪽'))]),
                      ('몸통 3 뒤 (서포트, 벽 2줄: V 꼬리 하중에서도 한계 안, vtail_strength)', [P('01_몸통조각_3of4', dict(SU2, **w(2)), mods=(lambda: wall3(3)+padmods(3)+solid23(3)+band23(3)+[('꼬리 쪽 끝 띠 (꽉 채움)', bx(M.TAILB, M.BCUT[3]+.1, -60, 60, -10, 120), w(3, 100))], None, 3))]), ('몸통 4 (12-23 V 꼬리 벽 3줄) + 이음고리 2', [P('01_몸통조각_4of4', w(3), [(0, 8, w(3, 100))]), P('01_몸통_이음고리_조각1-2', w(3)), P('01_몸통_이음고리_조각3-4', w(3))]),
                      ('배터리 윗뚜껑 + 끈 다리 2 (12-23)', [P('29_배터리뚜껑', dict(w(3, 15) if M.LS else w(2), brim_width='8')), P('30_배터리끈다리_앞', w(3, 15)), P('30_배터리끈다리_뒤', w(3, 15)), P('31_배터리뒤멈춤_받침', w(4, 100)), P('31_배터리뒤멈춤_꽂는판', w(4, 100))])]),      # 12-23 사용자 A안
 'PLA_2_날개': ('PLA', [(f'날개 {i} 오른쪽+왼쪽'+(' (서포트)' if i == 1 else ''), [wing('오른쪽', i), wing('왼쪽', i)]) for i in (1, 2, 3, 5)]+[('날개 4 오른쪽 (피토)', [wing('오른쪽', 4)]), ('날개 4 왼쪽', [wing('왼쪽', 4)])]),      # 12-20: 5 는 좌우 따로 (오른쪽은 피토 칸)
 'PLA_3_에일러론_꼬리': ('PLA', [('에일러론 4조각', [P(f'03_에일러론조각_{s}_{n}', dict(brim_width='5')) for s in ('오른쪽', '왼쪽') for n in ('안쪽', '바깥쪽')]),
                             ('V 꼬리 고정판 4조각 (12-23, 뿌리 조각 아래 30 mm = 혀 홈·나사·플러그 자리만 벽 3줄 25 %, 나머지는 날개처럼 프리셋)', [P(f'12_V판_{s}_고정_{k}', None, [(0, 30, w(3, 25))] if k.startswith('1') else ()) for s in ('오른쪽', '왼쪽') for k in ('1of2', '2of2')]),
                             ('러더베이터 4조각 (12-23)', [P(f'13_러더베이터_{s}_{k}', dict(brim_width='5')) for s in ('오른쪽', '왼쪽') for k in ('1of2', '2of2')]),
                             ('V 꼬리 가운데 블록 (서포트, 벽 3줄 15 %: 관 구멍·혀)', [P('11_V꼬리_가운데블록', dict(SU3, **w(3, 15)), mods=(vmods, None, 'V'))])]),
 'PLA_4_뚜껑_타공판_다리': ('PLA', [('뒤 뚜껑 (서포트, 12-24 벽 3줄 15 %) + 타공판', [P('10_', dict(SU2, **w(3, 15)), (), 'side'), P('06_', w(4, 50))]), ('다리: 받침 2 + 모서리 이음 4 (눕힘) + 발 4 (발과 마개 한 조각, 꽉 채움, 서포트 없이)', [P('07_', dict(w(5, 15), brim_width='4', bottom_shell_layers='5'))]*2+[P('08_', dict(w(4, 15), **SH8, brim_width='5'))]*4+[P('36_', dict(w(4, 100), brim_width='5'))]*4), ('짐판 (12-24, 짐 달 때만)', [P('34_', w(4, 100))])]),
 'PLA_6_코고리': ('PLA', [('코 연장 고리 (12-24)', [P('33_', dict(w(3, 15), brim_width='5'))])]),
 'PETG_0_먼저_클램프오른쪽': ('PETG', [('클램프 오른쪽', clampset('오른쪽'))]),
 'PETG_1_나머지': ('PETG', [('클램프 왼쪽 + 부싱 2', clampset('왼쪽')+[BUSH, BUSH]), ('코 플러그 + 모터 어댑터 (12-24)', [P('19_', dict(w(5, 40), **SH)), P('32_', dict(w(5, 100), brim_width='5'))])]),
 'PLA_5_붐허브': ('PLA', [('허브 오른쪽', [HUB('오른쪽')]+RINGS[:2]), ('허브 왼쪽', [HUB('왼쪽')]+RINGS[2:]),      # 12-20: 허브를 하나씩 따로 뽑게
                             ('커넥터 꽂이 4 (JX-9)', [P('28_뿌리커넥터_꽂이_몸통', w(4, 100)), P('28_뿌리커넥터_꽂이_몸통', w(4, 100)), P('28_뿌리커넥터_꽂이_날개', w(4, 100)), P('28_뿌리커넥터_꽂이_날개', w(4, 100))]), ('피토 꽂이 2 + 칸 덮개 (날개 4 와 함께 바뀔 수 있음 → 나중에)', [P('26_피토_꽂이_위', w(4, 100)), P('26_피토_꽂이_아래', w(4, 100)), P('27_', w(4, 100))])]),      # 12-19 앞·뒤 붐을 잇는 허브 (이음 블록 20, 붐 배선 24·25 대신)
}
def overhang(t):
    n = t.face_normals[:, 2]; return float(t.area_faces[(n < -math.cos(math.radians(45))-1e-3) & (t.triangles_center[:, 2] > t.bounds[0][2]+.05)].sum())
def solid(src, part):
    """STL 하나를 닫힌 덩어리로 (겹친 덩어리는 합침, 두께 0 면은 버림), 세우고 바닥에 놓음."""
    f = sorted(src.glob(part['stl']+'*.stl')); assert len(f) == 1 and '음수' not in f[0].name and '참고용' not in f[0].name, (part['stl'], f)
    t = trimesh.load(f[0]); c = [M.man(q) for q in t.split(only_watertight=False) if abs(q.volume) > 1]
    m = M.add(*c)
    if part['pick']:       # 꼬리: 움직이는 판 (엘리베이터·러더) 을 따로 세움
        D = sorted(m.decompose(), key=lambda q: -q.volume()); assert len(D) == 2, len(D); m = D[0 if part['pick'] == '고정' else 1]
    t = M.tm(m); r = part['rot']
    if not t.is_watertight: g = m.to_mesh(); t = trimesh.Trimesh(g.vert_properties[:, :3].astype(float), g.tri_verts, process=False)      # 모서리만 맞닿은 곳: 점을 합치지 않으면 닫힘
    cand = {'fair': ('xdown', 'xup'), 'lid': ('tipdown', 'side')}.get(r, (r,) if r else ())
    if cand:
        best = None
        for k in cand:
            q = t.copy(); q.vertices = q.vertices @ np.array(ROT[k], float).T; s = overhang(q)
            if best is None or s < best[0]-1: best = (s, q, k)
        t = best[1]
    t.vertices -= [*t.bounds.mean(0)[:2], t.bounds[0][2]]; assert t.is_watertight and t.volume > 0, part['stl']
    return f[0].stem+(f"_{part['pick']}" if part['pick'] else ''), t
def modmesh(src, part, t):
    """수정자 볼륨을 조각의 출력 자리로 옮김 (save() 와 같은 축 바꿈 + 같은 이동)."""
    if not part['mods']: return []
    fn, i, s = part['mods']; L = fn(i) if i else fn()
    if i:
        ref = M.man(trimesh.load(next(src.glob('02_날개_오른쪽*참고용*')))); D = M.design(params()); ys = [0]+[c or D['pocketY'][1] for c in M.CUTS]+[2000]
        def special(k):
            if k[0] == 'pocket': return M.add(*[D['pocket'].translate([a, 0, c]) for a, c in [(W2*math.cos(q), W2*math.sin(q)) for q in np.linspace(0, 2*math.pi, 17)[:16]]])^bx(0, 600, D['pocketY'][0]-2.7, D['pocketY'][1])
            if k[0] == 'rods': return M.add(*[cy(M.ROD[0], M._midz(ref, c), M.ROD[1], W1, c-M.ROD[2]-2, c+M.ROD[2]+2) for c in k[1:]])
            if k[0] == 'skin':      # 겉면에서 t mm 안쪽까지의 띠 (x0, x1, y0, y1): 겉벽 0.5 + 한 줄 0.45
                x0, x1, y0, y1, t_ = k[1:]; q = ref ^ bx(x0-5, x1+5, y0, y1, -50, 200); I = q
                for a_ in np.linspace(0, 2*math.pi, 17)[:16]: I = I ^ q.translate([t_*math.cos(a_), 0, t_*math.sin(a_)])
                return ((q-I) ^ bx(x0, x1, y0, y1, -50, 200)).simplify(.02)
            if k[0] == 'screws':      # 뿌리 커넥터 자리의 작은 나사 구멍 (단면에서 찾음)
                from shapely.geometry import Polygon
                import rootconn as RC; t0 = M.tm(ref ^ bx(0, 600, 30, 80, -50, 200)); y = RC.FB+4; h = [Polygon(e[:, [0, 2]]) for e in t0.section([0, 1, 0], [0, y, 0]).discrete]      # 12-20: 꽂이 나사 2개 (예전 XT60·6핀 4개)
                h = [(q.centroid.x, q.centroid.y, 2*math.sqrt(q.area/math.pi)) for q in h if q.area < 6]; assert len(h) == 2, h
                return M.add(*[cy(x, z, d, W1, RC.FB-1, RC.FB+9) for x, z, d in h])
        L = [(n, special(m) if isinstance(m, tuple) else m, c) for n, m, c in L]
        ref = ref ^ bx(0, 600, ys[i-1], ys[i], -50, 200); tip = i-1 in M.TIP_DOWN; ax = (M.UP_L if tip else M.UP_R) if s == '오른쪽' else (M.UP_R if tip else M.UP_L)
        if s == '왼쪽': ref = M.mir(ref); L = [(n, M.mir(m), c) for n, m, c in L]
        r = M.tm(ref)
    elif s == 'V': m_, ax = M.vtail_local()['V 꼬리 가운데 블록']; r = M.tm(m_)
    else: ax = M.DN_X if s in (1, 3) else M.UP_X; r = None      # 몸통 1·3 = 꼬리 쪽이 바닥, 2 = 코 쪽이 바닥
    A = np.array(ax, float); out = []
    if r is not None: q = r.vertices@A.T; off = -np.array([*(q.min(0)+q.max(0))[:2]/2, q[:, 2].min()])
    else: off = np.array([0, -(t.extents[1]/2+.0), -M.BCUT[1]]); off[1] = -t.extents[1]/2-BODYZ
    if r is None and s in (1, 3): zb = (M._outer() ^ bx(M.BCUT[s-1], M.BCUT[s], -100, 100, -50, 200)).bounding_box()[2]; off = np.array([-t.extents[0]/2-zb, 0, M.BCUT[s]])
    if r is not None: assert np.allclose(np.ptp(q, 0), t.extents, atol=.02), (np.ptp(q, 0), t.extents)
    for n, m, c in L:
        k = M.tm(m); k.vertices = k.vertices@A.T+off; h = M.man(k)^M.box(-200, 200, -200, 200, -1, t.extents[2]+1); k = M.tm(h); assert k.is_watertight, n; hit = (h^M.man(t)).volume(); assert hit > 5, n; out.append((n, k, c, hit))
    return out
BODYZ = 0.0192      # 몸통 조각 2 의 가장 낮은 점 (z)
_P = []
def params():
    if not _P: import v3_params; _P.append(v3_params.read())
    return _P[0]
def layout(parts):     # 큰 것부터 줄 세우기. 앞왼쪽 18x28 (P1S 못 쓰는 자리) 은 피함
    gap = 8; it = []
    for i, (n, t, p) in enumerate(parts):
        b = float(p['cfg'].get('brim_width', BRIM)); e = t.extents[:2]; r = e[0] < e[1]; it.append((i, (e[1] if r else e[0])+2*b, (e[0] if r else e[1])+2*b, r))
    it.sort(key=lambda a: -a[1]*a[2]); pos = {}; x = y = 0; rowh = 0; W = 246; rows = []; cur = []
    for i, a, b, r in it:
        if cur and x+a > W: rows.append((cur, rowh)); cur = []; x = 0; rowh = 0
        cur.append((i, x+a/2, a, b, r)); x += a+gap-4; rowh = max(rowh, b)
    rows.append((cur, rowh)); H = sum(h for _, h in rows)+4*(len(rows)-1); assert H <= 250, H
    y = (BED-H)/2+(0 if H > 215 else 0)
    for c, h in rows:
        wd = c[-1][1]+c[-1][2]/2
        for i, cx, a, b, r in c: pos[i] = (cx+(BED-wd)/2, y+h/2, r)
        y += h+4
    return pos
def rangexml(objs):
    s = ['<?xml version="1.0" encoding="utf-8"?>', '<objects>']
    for k, p in objs:
        if p['rng']:
            s.append(f' <object id="{k}">')
            for a, b, c in p['rng']:
                s.append(f'  <range min_z="{a}" max_z="{b}">'); [s.append(f'   <option opt_key="{o}">{v}</option>') for o, v in dict(c, extruder='0', layer_height='0.2').items()]; s.append('  </range>')
            s.append(' </object>')
    return '\n'.join(s+['</objects>'])
def build(src, out, plates, proj):
    """손으로 쓴 프로젝트 3mf (CLI 가 읽고 다시 내보냄)."""
    n = len(plates); cols = math.ceil(math.sqrt(n)); res = []; items = []; cfg = []; pl = []; rng = []; info = []; k = 0
    for j, (pname, parts) in enumerate(plates):
        S = [(*solid(src, p), p) for p in parts]; pos = layout(S); ox, oy = (j % cols)*STRIDE, -(j//cols)*STRIDE; inst = []
        for i, (name, t, p) in enumerate(S):
            k += 1; cx, cyy, r = pos[i]; ML = modmesh(src, p, t); V, F = t.vertices, t.faces; mid, oid = 100*k-99, 100*k; assert len(ML) < 99; H = float(t.extents[2]); p = dict(p, rng=[(a, min(b, math.ceil(H*5+1)/5), c) for a, b, c in p['rng']])
            mesh = lambda q, V, F: f'<object id="{q}" type="model"><mesh><vertices>'+''.join(f'<vertex x="{a:.5f}" y="{b:.5f}" z="{c:.5f}"/>' for a, b, c in V)+'</vertices><triangles>'+''.join(f'<triangle v1="{a}" v2="{b}" v3="{c}"/>' for a, b, c in F)+'</triangles></mesh></object>'
            res.append(mesh(mid, V, F)+''.join(mesh(mid+1+q, m.vertices, m.faces) for q, (_, m, _, _) in enumerate(ML))+f'<object id="{oid}" type="model"><components>'+''.join(f'<component objectid="{mid+q}" transform="1 0 0 0 1 0 0 0 1 0 0 0"/>' for q in range(len(ML)+1))+'</components></object>')
            items.append(f'<item objectid="{oid}" transform="{"0 1 0 -1 0 0" if r else "1 0 0 0 1 0"} 0 0 1 {cx+ox:.4f} {cyy+oy:.4f} 0" printable="1"/>')
            cfg.append(f'<object id="{oid}"><metadata key="name" value="{name}"/><metadata key="extruder" value="1"/>'+''.join(f'<metadata key="{a}" value="{b}"/>' for a, b in p['cfg'].items())+f'<part id="{mid}" subtype="normal_part"><metadata key="name" value="{name}"/><metadata key="matrix" value="1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1"/></part>'+''.join(f'<part id="{mid+1+q}" subtype="modifier_part"><metadata key="name" value="{n}"/><metadata key="matrix" value="1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1"/>'+''.join(f'<metadata key="{a}" value="{b}"/>' for a, b in c.items())+'</part>' for q, (n, _, c, _) in enumerate(ML))+'</object>')
            inst.append(f'<model_instance><metadata key="object_id" value="{oid}"/><metadata key="instance_id" value="0"/><metadata key="identify_id" value="{100+k}"/></model_instance>'); rng.append((k, p)); info.append(dict(plate=j+1, id=k, name=name, H=H, cfg=p['cfg'], rng=p['rng'], mods=[dict(name=n, cfg=c, vol=round(v)) for n, _, c, v in ML]))
        pl.append(f'<plate><metadata key="plater_id" value="{j+1}"/><metadata key="plater_name" value="{pname}"/><metadata key="locked" value="false"/>'+''.join(inst)+'</plate>')
    with zipfile.ZipFile(out, 'w', zipfile.ZIP_DEFLATED) as z:
        z.writestr('[Content_Types].xml', '<?xml version="1.0" encoding="UTF-8"?><Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="model" ContentType="application/vnd.ms-package.3dmanufacturing-3dmodel+xml"/></Types>')
        z.writestr('_rels/.rels', '<?xml version="1.0" encoding="UTF-8"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Target="/3D/3dmodel.model" Id="rel-1" Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/></Relationships>')
        z.writestr('3D/3dmodel.model', '<?xml version="1.0" encoding="UTF-8"?><model unit="millimeter" xml:lang="en-US" xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02" xmlns:BambuStudio="http://schemas.bambulab.com/package/2021"><metadata name="Application">BambuStudio-02.05.00.66</metadata><metadata name="BambuStudio:3mfVersion">1</metadata><resources>'+''.join(res)+'</resources><build>'+''.join(items)+'</build></model>')
        z.writestr('Metadata/project_settings.config', json.dumps(proj, ensure_ascii=False, indent=1)); z.writestr('Metadata/model_settings.config', '<?xml version="1.0" encoding="UTF-8"?><config>'+''.join(cfg)+''.join(pl)+'</config>')
        if any(p['rng'] for _, p in rng): z.writestr('Metadata/layer_config_ranges.xml', rangexml(rng))
    return info
def cli(args, cwd): return subprocess.run([EXE, *args], cwd=cwd, capture_output=True, creationflags=0x08000000 | 0x4000)     # 창 없음, 낮은 우선순위
def project(mat, d):
    """프리셋을 풀어 프로젝트 설정 하나로: CLI 로 작은 상자를 슬라이스해 그 설정 묶음을 씀."""
    (d/'m.json').write_text(json.dumps(flat(system('machine', 'Bambu Lab P1S 0.4 nozzle'), 'Bambu Lab P1S 0.4 nozzle', 'machine'), ensure_ascii=False), encoding='utf-8')
    pr = flat(preset('process', '비행기 위아래2'), '비행기 위아래2', 'process'); (d/'p.json').write_text(json.dumps(pr, ensure_ascii=False), encoding='utf-8')
    fl = flat(preset('filament', 'PLA 비행기 213'), 'PLA 비행기 213', 'filament') if mat == 'PLA' else flat(system('filament', 'Bambu PETG HF @BBL P1S 0.4 nozzle'), 'Bambu PETG HF @BBL P1S 0.4 nozzle', 'filament')
    fl['filament_settings_id'] = [fl['name']]; (d/f'f_{mat}.json').write_text(json.dumps(fl, ensure_ascii=False), encoding='utf-8'); trimesh.creation.box((20, 20, 2)).export(d/'b.stl')
    r = cli(['--slice', '0', '--arrange', '1', '--curr-bed-type', 'Textured PEI Plate', '--load-settings', 'm.json;p.json', '--load-filaments', f'f_{mat}.json', '--export-3mf', f'b_{mat}.3mf', 'b.stl'], d)
    if not (d/f'b_{mat}.3mf').exists(): raise SystemExit('설정 묶음 실패 '+(r.stdout+r.stderr)[-600:].decode('utf8', 'replace'))
    c = json.loads(zipfile.ZipFile(d/f'b_{mat}.3mf').read('Metadata/project_settings.config'))
    c.update(print_settings_id='비행기 위아래2', filament_settings_id=[fl['name']], printer_settings_id='Bambu Lab P1S 0.4 nozzle', curr_bed_type='Textured PEI Plate'); return c, pr, fl
def main():
    src, d = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]).resolve(); d.mkdir(parents=True, exist_ok=True); pat = sys.argv[3] if len(sys.argv) > 3 else ''; todo = []
    PR = {m: project(m, d)[0] for m in ('PLA', 'PETG')}
    for name, (mat, plates) in JOBS.items():
        if pat not in name: continue
        info = build(src, d/f'{name}.in.3mf', plates, PR[mat]); (d/f'{name}.json').write_text(json.dumps(dict(mat=mat, plates=[q[0] for q in plates], info=info), ensure_ascii=False, indent=1), encoding='utf-8'); todo.append(name); print(name, '판', len(plates), flush=True)
    def go(n):
        o = d/f'{n}.3mf'; o.unlink(missing_ok=True); r = cli(['--slice', '0', '--arrange', '0', '--orient', '0', '--export-3mf', o.name, f'{n}.in.3mf'], d); (d/f'{n}.log').write_bytes(r.stdout+r.stderr); return n, r.returncode, o.exists() and o.stat().st_size
    with ThreadPoolExecutor(2) as ex:
        for r in ex.map(go, todo): print(*r, flush=True)
if __name__ == '__main__': main()
