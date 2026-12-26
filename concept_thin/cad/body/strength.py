"""몸통 출력물 손 검산 -> out/strength.json. python strength.py
세기는 가정 (시험 아님, concept_thin/joints.py 와 같음): PLA 20 MPa, 층 사이 전단 11.4, 에폭시-PLA 1.25 (5 에 반만 붙고 가장자리 2배). 합격선: PLA 평벽 1.5 / 뿌리 1.7 / 구멍 1.8 / 접착 2.0"""
from body_lib import *; import datetime
P = json.load(open(HERE/'params.json', encoding='utf8')); N, B = P['nose'], P['body']; PLA, SH, EP = 20., 11.4, 1.25; R = []; m_ = lambda s: sum(i['m'] for i in LAY['items'] if s in i['n'])
def a(part, what, val, lim, need, note=''): R.append(dict(part=part, check=what, load=round(float(val), 2), limit=lim, sf=round(lim/val, 2), need=need, ok=bool(lim/val >= need), note=note))
H = 118.; bc = N['motor']['bolt_circle']; M = H*(108+N['motor_x']); r = bc/2/np.sqrt(2); f = M/(4*r); t = N['plate_t']      # 프롭 (x -108) 을 옆이나 위로 118 N
a('B4', f'모터 판 {t} mm 휨: 나사 하나 {f:.0f} N, 옆 살까지 4.7 mm, 폭 12 만 셈', 6*f*4.7/(12*t*t), PLA, 1.8, '프롭 자리를 손으로 118 N')
a('B4', '판과 옆볼 사이, 층 사이로 당겨짐: 레일 4개 (9.5×9.4), 위아래 간격 20', M/20/2/(9.5*9.4), SH, 1.7, '같은 하중'); a('B4', '모터 나사 머리 밑 눌림 (M3, 5.5-3.4)', f/(np.pi/4*(5.5**2-3.4**2)), PLA*2, 1.8, '눌림 40 MPa 가정')
W = m_('배터리 VEGA')*1e-3*9.81; Y = IF['keel']['y']-IF['keel']['t']/2
LC = LAY['loads']['landing']['cases']; G1, G2 = LC[0]['g'], LC[1]['g']
for g, nm in ((G1, f'착지 3.6 km/h {G1} g'), (G2, f'참고: 착지 7.2 km/h {G2} g')):
    F_ = W*g; need = 1.5 if g == G1 else 0.; a('B5', '바닥판 2 mm 휨 (배터리가 고르게 누른다고 봄, 창 두 개 뺀 폭 68)', F_*2*Y/8/(68*4/6), PLA, need, nm); a('B5', '너트 구멍 눌림 M3 6개, 두께 3.45', F_/6/(3*3.45), PLA, 1.8 if g == G1 else 0., nm)
a('B5', '멈춤턱 2.5 mm 휨 (배터리 앞뒤 3 g, 턱 두 개 11 mm, 높이 7)', 6*W*3/2*4.5/(11*2.5**2), PLA, 1.7, '3 g 가정. 끈은 안 셈')
Mb = H*(150+108); a('B1-B2', '이음 혀 접착: 배와 옆 둘레 240, 폭 12, 앞을 118 N 으로 듦, 높이 45', Mb/45/(240*12/2), EP, 2., '옆판이 없다고 본 값 (실제로는 옆판이 대부분 받음)')
q = .5*1.225*(100/3.6)**2; cp = 1.; w = q*cp*1e-6
def beam(b, n, h, L): A1, A2 = b*1., n*h; c = (A1*.5+A2*(1+h/2))/(A1+A2); I = b/12+A1*(c-.5)**2+n*h**3/12+A2*(1+h/2-c)**2; Mm = w*b*L*L/8; return Mm*(1+h-c)/I, 5*w*b*L**4/384/2700/I
s, d = beam(66., 2, 5., 170.); a('HB', f'100 km/h 에서 빨려 올라감 (Cp -{cp} 가정), 앞 나사와 뒤 혀로만 잡힘. 가운데 {d:.1f} mm 뜸', s, PLA, 1.5, '굽은 모양의 도움은 안 셈'); s, d = beam(35., 1, 3., 170.); a('CF', f'같음, 골 하나 폭 35. 가운데 {d:.1f} mm', s, PLA, 1.5, '옆 나사 도움은 안 셈')
n = 8; A = .185*.2; a('CF', '나사 머리 밑 1.5 mm 뜯김 (나사 8개, 하나에 두 배 몰림)', 2*q*A/n/(np.pi*6.6*1.5), SH, 1.8, f'덮개 전체 {q*A:.0f} N'); a('HB', '나사 하나가 반을 받음: 머리 밑 뜯김', q*.066*.17/2/(np.pi*6.6*1.5), SH, 1.8)
a('B0', '나사 4개 머리 밑 1.6 mm 뜯김, 덮개를 앞으로 50 N 당김 (구멍 눌림)', 50/4/(3*1.6), PLA, 1.8, '손힘 가정'); a('B3', '나사 2개 구멍 눌림, 뒤로 50 N 당김 (벽 2.1)', 50/2/(3*2.1), PLA, 1.8, '손힘 가정')
a('E7', '플러그 받침 판 2.4 mm 휨: 꽂는 힘 60 N 을 세모 살 두 줄 (3×9), 팔 15', 6*60*15/(2*3*9.**2), PLA, 1.7, '60 N 가정')
Lg = P['legs']; FT = Lg['foot']; SN, HN = LC[0]['screw_N'], LC[0]['foot_h_N']; nm = '착지 3.6 km/h (제안 값)'
a('B7', f'안장: 볼트에서 관까지 휨. 볼트 줄마다 속 찬 판 8×21 만 셈, 볼트 {SN} N, 팔 24', SN*24/(8*21**2/6), PLA, 1.7, nm); a('B8', '너트 밑 살 2.6 mm 뜯김 (가장 얇은 x 272)', SN/(np.pi*7*2.6), SH, 1.7, nm)
Zp = np.pi/32*(8**4-6**4)/8; hc = Lg['hoop']['foot_h']-FT['cap_h']; a('B10', f'가운데 카본 봉 Ø8/6 휨: 옆힘 {HN} N, 팔 {hc:.0f}', HN*hc/Zp, 200., 2., nm); a('B10', '봉 밑 물림 9 mm 눌림', 6*HN*14/(8*9**2), PLA, 1.8, nm); a('B10', '봉 위 물림 17 mm 눌림', 6*HN*hc/(8*17**2), PLA, 1.8, nm)
a('B11C', '멈춤 고리 접착 8 mm: 다리가 튕겨 펴질 때 100 N 가정', 2*100/(np.pi*14*8), EP, 2., '가정'); a('B11A', '아래 부싱 눌림: 봉 휨 / 간격 86', LC[0]['rod_Nm']*1e3/86/(14*8), PLA, 1.8, nm)
OUT.mkdir(exist_ok=True); json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), rows=R), open(OUT/'strength.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
for k in R: print('  ' if k['ok'] else '!!', k['part'], '|', k['check'], '|', k['load'], '/', k['limit'], '| SF', k['sf'], '>=', k['need'])
