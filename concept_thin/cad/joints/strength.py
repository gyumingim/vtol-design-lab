"""출력물·접착·나사 손 검산 -> out/strength.json. 하중은 layout.json loads.joint_loads (착지 3.6 km/h 가 합격선, 7.2 km/h 는 참고). python strength.py
세기 (가정, 시험 아님, concept_thin/joints.py 와 같음): PLA 20 MPa, 층 사이 전단 11.4, 에폭시-PLA 5 에 반만 붙고 가장자리 2배 = 1.25. 고리 휨 0.16 F R.
바깥 날개 휨은 비행 3.8 g (y 411 에서 12.7 N·m, 감사 값) 이 착지보다 커서 그것을 씀. 다른 자리의 3.8 g 하중은 1.245배 해도 착지보다 작음.
합격선: PLA 평벽 1.5 / 뿌리 1.7 / 구멍 1.8 / 접착 2.0 / 카본 2.0"""
import json, pathlib, datetime, numpy as np
H = pathlib.Path(__file__).resolve().parent; JL = json.load(open(H.parents[1]/'layout.json', encoding='utf8'))['loads']['joint_loads']; C = json.load(open(H/'params.json', encoding='utf8')); JL['3.6']['outer'] = max(JL['3.6']['outer'], 10.4*12.7/10.2); PLA, SH, EP, CB = 20., 11.4, 1.25, 200.; R = []
def a(part, what, f, lim, need, note=''):      # f(하중) -> MPa 또는 N, N·m (한계와 같은 단위)
    s, s2 = f(JL['3.6']), f(JL['7.2']); R.append(dict(part=part, check=what, load=round(float(s), 2), limit=round(lim, 2), sf=round(lim/s, 2), need=need, ok=bool(lim/s >= need), sf72=round(lim/s2, 2), note=note))
ring = lambda F, d, t, L: .16*F*(d+t)/2/(L*t*t/6)
r0, r1 = C['hub']['rings']; Lr = r0[1]-r0[0]; sp = np.mean(r1)-np.mean(r0); Fb = lambda D: D['boom']*1e3/sp
a('C3', f'붐관 (덧관 겉) 접착, 고리 {Lr:.0f} mm 2개, 간격 {sp:.0f}', lambda D: 2*Fb(D)/(np.pi*25*Lr), EP, 2.); a('C3', '붐 고리 벽 3.35 (Ø28.3 → 35)', lambda D: ring(Fb(D), 28.3, 3.35, Lr), PLA, 1.8)
a('C3', '안쪽 스파 고리 벽 3.2, 길이 26', lambda D: ring(D['boom']*1e3/79+60, 20, 3.2, 26), PLA, 1.8, '79 = layout 의 받침 간격'); a('C3', '바깥 스파 접착 (길이 65, 휨을 길이 안 짝힘으로)', lambda D: 6*D['outer']*1e3/(65**2*16)/2, EP, 2.); a('C3', '바깥 스파 고리 벽 3.15, 길이 30', lambda D: ring(D['outer']*1e3/136+40, 16, 3.15, 30), PLA, 1.8, 'layout 의 간격 136')
# 이음면: 넓이 A (겉 테두리 안), 실제 살 넓이 N, 둘레 4 mm 가운데 넓이, 앞뒤 끝까지 r. 막는 면이 단단한 판 (꽉 채운 0.8 mm 이상, y 355·391) 이면 풀이 면 전체로 돌림을 받음: tau = T r / Jp
import sys; from jwing import wsec
from shapely.geometry import Polygon
def secp(y): p, q = wsec(y); return Polygon(np.vstack([p[:, [0, 2]], q[::-1][:, [0, 2]]]))
def jp(p): x0, z0, x1, z1 = p.bounds; X, Z = np.meshgrid(np.arange(x0, x1, .5), np.arange(z0, z1, .5)); import shapely; k = shapely.contains_xy(p, X, Z); cx, cz = p.centroid.x, p.centroid.y; r2 = (X[k]-cx)**2+(Z[k]-cz)**2; return r2.sum()*.25, r2.max()**.5, np.abs(X[k]-cx)[X[k] > cx].sum()*.25, z1-z0
Vh = {'C2/C3 y 355': (116., 22.75), 'C3 두 쪽 y 391': (116., 22.75)}      # y 391 은 붐 몸통까지 이어져 더 두꺼움: y 355 값을 그대로 (안전한 쪽)
for n, k, y, t, net in (('C1/C2 y 155', 'T', 155., .4, None), ('C2/C3 y 355', 'T', 355., .8, (7.26e6, 115.2)), ('C3 두 쪽 y 391', 'T', 391., .8, (1.67e7, 148.)), ('C3/날개 y 411', 'outer', 411., .4, None)):
    p = secp(y); Am = p.buffer(-2).area; J, rm, S, hh = jp(p); J, rm = net or (J, rm); note = '비틀림만. 굽힘은 스파가 받음. 면 전체에 풀칠해야 함'
    if t < .5: a(n, '맞댐 접착: 둘레 4 mm 띠만 셈', lambda D, k=k, Am=Am: D[k]*1e3/(2*Am)/4., EP, 2., note); a(n, '막는 면 (두 층 0.4) 면 안 전단', lambda D, k=k, Am=Am, t=t: D[k]*1e3/(2*Am)/t, SH, 1.5)
    else: a(n, f'맞댐 접착: 면 전체 (막는 면 꽉 채운 0.8 mm, 출력물 단면에서 잰 Jp)', lambda D, k=k, J=J, rm=rm: D[k]*1e3*rm/J, EP, 2., note+f'. 둘레 4 mm 띠만 세면 {EP/(JL["3.6"][k]*1e3/(2*Am)/4):.2f}'); V, h = Vh[n]; a(n, '막는 면 0.8 의 세로 전단 (겉껍질이 위아래 살)', lambda D, k=k, V=V, h=h, t=t: 1.1*V*D[k]/28.3/(h*t), SH, 1.5, '스파·봉 둘레 덩어리 밖에서 가장 큰 곳, 출력물 단면을 따라 훑은 값')
    if '391' not in n: a(n, '맞춤 봉 Ø4 만 (접착 없다고 봄, 간격 130, 물림 12)', lambda D, k=k: D[k]*1e3/130/(4*12), PLA, 1.8, 'y 411 은 봉 1개 + 스파' if '411' in n else '')
a('C3/날개 y 411', '3.8 g 휨 12.7 N·m 이 겉벽 접착으로도 갈 때: 감사의 안전율 1.5 (벽 1.0) 를 벽 2.0 mm 로 늘림', lambda D: 1., 1.5*2, 2., '감사 값에서 비례로 셈'); A1, A2 = secp(155.).buffer(-.5).area, secp(355.).buffer(-.5).area
a('C1', '껍질 두 줄 1.0 mm 비틀림 전단', lambda D: D['T']*1e3/(2*A1), SH, 1.5); a('C2', '껍질 두 줄 1.0 mm 비틀림 전단 (가장 얇은 y 355)', lambda D: D['T']*1e3/(2*A2), SH, 1.5); a('C2', '껍질 전단 접힘 (받침 간격 35)', lambda D: D['T']*1e3/(2*A2), 5.35*np.pi**2*2700/12/(1-.36**2)*(1/35)**2, 1.5)
Fp = lambda D: D['T']*1e3/79; a('C2', '핀 Ø14 접착 (C1+C2 y 116~238, 길이 121, 휨 짝힘)', lambda D: 6*Fp(D)*18.5/(121**2*14)+Fp(D)/(14*121)*2, EP, 2.); a('C2', '핀 고리 벽 2.65, 길이 89 가운데 50 만 셈', lambda D: ring(Fp(D)*1.21, 14, 2.65, 50), PLA, 1.8); a('C2', '바깥 스파 안쪽 끝 고리 벽 3.05, 길이 20', lambda D: ring(D['outer']*1e3/85+40, 16, 3.05, 20), PLA, 1.8)
a('리브', '카본 2 mm 핀 구멍 눌림', lambda D: Fp(D)*1.21/(14*2), CB, 2.); a('리브', '껍질 턱 접착 14x60, 위아래', lambda D: 2*Fp(D)*1.21/(2*14*60), EP, 2.)
a('C7', '(참고) 부싱 혼자 받으면: 핀 고리', lambda D: ring(Fp(D), 14, 3.3, 11.6), PLA, 0.); a('C7', '(참고) 부싱 혼자 받으면: 스파 고리', lambda D: ring(Fp(D), 20, 3.3, 11.6), PLA, 0., '힘은 카본 리브 (y 105) 가 받고 부싱은 자리만 잡음'); a('C7', '카본 리브에 접착 (잰 넓이 1160)', lambda D: 2*Fp(D)/1160, EP, 2.)
a('C7 잠금', '인서트 옆 눌림 3x5.7, 날개를 100 N 으로 당김', lambda D: 100/(3*5.7), PLA, 1.8, '손힘 가정'); a('C7 잠금', '핀 관 구멍 눌림 (벽 2, 위쪽만)', lambda D: 100/(3*2), CB, 2., '손힘 가정'); a('C7 잠금', '마개 접착 (길이 12)', lambda D: 2*100/(np.pi*9.7*12), EP, 2., '손힘 가정')
Ft = lambda D: D['tail']*1.03e3/70; sc = lambda F: F/4/(4.6*5.7)
a('C5', '관 둘레 접착 (길이 46, 둘레 70 %)', lambda D: 2*Ft(D)/(.7*np.pi*28*46), EP, 2.); a('C5', '볼 살 전단 (양쪽 13 x 46)', lambda D: 1.5*Ft(D)/(2*13*46), SH, 1.7); a('C5', 'M3 네 개 인서트 눌림', lambda D: sc(Ft(D)), PLA, 1.8)
a('C4', '관 둘레 접착 (길이 38)', lambda D: 2*Ft(D)/(np.pi*28*38), EP, 2.); a('C4', 'M3 네 개 인서트 눌림', lambda D: sc(Ft(D)), PLA, 1.8); a('C4', '볼 살 전단 (고리 벽 2.55 x 38 양쪽)', lambda D: 1.5*Ft(D)/(2*2.55*38), SH, 1.7)
M = 50*140.; a('C6', '꼬리관 접착 (길이 61) 비틀림', lambda D: 2*50*130/(np.pi*28**2/2*61), EP, 2., '손 50 N'); a('C6', '두 쪽 붙임면 (잰 넓이 3260 가운데 절반만 셈)', lambda D: 2*(M/42*1.5)/1630, EP, 2., '손 50 N'); a('C6', '꼬리관 접착 (길이 61) 휨: 미끄럼 관에 89 N + 마찰', lambda D: 6*(89*120+53.4*53)/61**2/(np.pi*14), EP, 2., '관 끝에서 고리 전단으로 넘어감'); a('C6', '봉 소켓: 반만 채움 (50 %, 세기 0.35배로 봄)', lambda D: 6*M/(10*42**2), PLA*.35, 1.8, '손 50 N, 0.35 는 가정 (밀도 1.5 제곱)'); a('C6', '맞춤 핀 Ø4 돌림 눌림 (팔 30, 물림 20)', lambda D: 50*100/30/(4*20)*2, PLA, 1.8, '손 50 N'); a('C6', 'V 판 빠짐: M3 구멍 눌림', lambda D: 50/(2*8*3), PLA, 1.8, '손 50 N')
# 꼬리 미끄럼 관 Ø10/8 하나 (가운데): 위로 89 N + 앞뒤 마찰 0.6 배 (나쁜 쪽). 나오는 자리 (960.2, 38) 에서 땅 (985, 0) 까지. 물림 23.5 중 온 둘레 20 만 셈
Ms = 89*24.8+53.4*38; Fs = np.hypot(89, 53.4); Zs = np.pi/32*(10**4-8**4)/10
a('C6 미끄럼 관', 'Ø10/8 카본관 휨 (나오는 자리)', lambda D: Ms/Zs, CB, 2., '마찰이 나쁜 쪽일 때'); a('C6 미끄럼 관', '구멍 PLA 눌림', lambda D: 6*(Ms+Fs*8)/(10*20**2)+Fs/(10*20), PLA, 1.8); a('C6 미끄럼 관', '접착, 축 힘', lambda D: 2*Fs/(np.pi*10*20), EP, 2.); a('C6 미끄럼 관', '속 끝을 껍질로 잇는 판 2.4 mm 전단', lambda D: (Ms+Fs*8)/13.3/(2*12*2.4), SH, 1.5)
N, mu = 500., .15; slip = mu*N*2*4*12.5/1e3
for c, m in (('손으로 옆으로 50 N, 프롭 높이 48', 50*.048), ('착지 7.2 km/h 14.1 g', .19*9.81*14.1*.048), ('자이로', .95)): a('모터 받침', '클램프가 관에서 도는 미끄럼 (마찰만, N·m): '+c, lambda D, m=m: m, slip, 2., f'볼트 {N:.0f} N, 마찰 {mu} 가정. 에폭시 막은 덤')
a('모터 받침', '카본 판 3 mm 휨 (추력 38 N + 손 2.4 N·m)', lambda D: (38/2*4.5+2400/34*4.5)/(41*9/6), CB, 2.); a('접이 관절', '휨 (N·m), 27 N·m 매달기 시험을 통과한다고 볼 때', lambda D: 5.9 if D is JL['3.6'] else 12.2, 27., 2., '27 은 시험할 값이지 제품 세기가 아님')
b = json.load(open(H/'out/boom_slot.json', encoding='utf8')); [R.append(dict(part='붐 선 구멍', check=q['case'], load=q['nominal_MPa'], limit=200., sf=q['sf_ellipse'], need=2., ok=q['sf_ellipse'] >= 2, sf72=None, note=f"5.8 을 그대로 곱하면 {q['sf_round']}")) for q in b['cases']['채택: 덧관 28/26 + 타원 22x7']]; R.append(dict(part='붐 덧관', check='접착 (한쪽 28 mm)', load=None, limit=None, sf=b['sleeve']['bond_sf'], need=2., ok=b['sleeve']['bond_sf'] >= 2, sf72=None, note=''))
json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), rows=R), open(H/'out/strength.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
for q in R: print('  ' if q['ok'] else '!!', q['part'], '|', q['check'], '|', q['load'], '/', q['limit'], '| SF', q['sf'], '>=', q['need'], '| 7.2:', q['sf72'])
