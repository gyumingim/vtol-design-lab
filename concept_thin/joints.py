"""PLA 와 접착 손 검산. 하중 = 착지 모든 경우 (3도까지, 스프링 ±10 %, 양쪽 날개, 휨 증폭) 에서 자리마다 가장 큰 값.
세기 (가정, 시험 아님): PLA 20 MPa (층 사이 당김), 층 사이 전단 11.4, 에폭시-PLA 5. 접착은 50 % 만 붙고 가장자리 집중 2배로 봄. 관 두르는 고리는 자유 고리 휨 0.16 F R.
합격선: PLA 평벽 1.5 / 뿌리 1.7 / 구멍 둘레 1.8 / 접착 2.0 / 카본 2.0."""
import numpy as np, geom as G
PLA, SH, EP, TC = 20., 11.4, 5.*.5/2, 50.      # TC: 카본관 비틀림 전단 (가정)
def checks(p, D, skin_in, skin_out):
    R = []; T, Fp = D['T']*1e3, D['T']*1e3/(p['pin']['x']-p['spar'][0]); Mx, My, N = D['leg_twist']*1e3, D['leg_pitch']*1e3, D['foot_N']; Mt = D['tail']*1e3*1.03; Mo = D['outer']*1e3; dp = p['pin']['D']
    def a(part, what, load, s, lim, need): R.append(dict(part=part, check=what, load=load, MPa=round(float(s), 2), sf=round(float(lim/s), 1), need=need, ok=bool(lim/s >= need)))
    ring = lambda F, d, t, L: .16*F*(d+t)/2/(L*t*t/6)
    xs = np.arange(160, 331, 5.); h = np.array([G.zlim(x, p['boom_y'])[1]-G.zlim(x, p['boom_y'])[0] for x in xs]); A = np.trapezoid(h, xs); q = T/2/A; Lh = 170.
    a('붐 허브', '붐관 Ø25 접착 (170 mm 물림), 비틀림', f'{T/1e3:.0f} N·m', 6*T/25/Lh**2, EP, 2.); a('붐 허브', '붐관 접착, 다리 옆힘이 붐 축으로 도는 몫 (다리 2개)', f'{2*Mx/1e3:.0f} N·m', 2*Mx*2/(np.pi*25*25*Lh), EP, 2.)
    a('붐 허브', '스파 Ø20 두르는 고리, 벽 3.2 폭 36', f'{2*N:.0f} N', ring(2*N, 20, 3.2, 36), PLA, 1.8); a('붐 허브', '날개 모양 옆벽 2장 (각 2 mm) 전단', f'{T/1e3:.0f} N·m', q/2/2, SH, 1.7); a('붐 허브', '옆벽 플랜지 12 mm → 날개 껍질 접착', f'{T/1e3:.0f} N·m', q/2/12, EP, 2.)
    for ys_, skin, nm in ((230, skin_in, 'y 110~230'), (p['boom_y'], skin_out, 'y 230~411')):      # 넓이가 가장 작은 바깥 끝에서 셈
        le, c, tc = G.at(ys_); u, v = G.foil(ys_, tc); Am = np.trapezoid(u-v, G.U)*c*c*.92; ts = T/(2*Am*skin); a('날개 뿌리 껍질 '+nm, f'두 줄 {skin:.1f} mm, 비틀림 전단', f'{T/1e3:.0f} N·m', ts, SH, 1.5); a('날개 뿌리 껍질 '+nm, '전단 접힘, 받침 간격 35 mm 이하일 때', f'{T/1e3:.0f} N·m', ts, 5.35*np.pi**2*2700/12/(1-.36**2)*(skin/35)**2, 1.5)
    lv, ap = 18.5, 92-p['plate']['y']; Fb, Fw = Fp*(1+lv/ap), Fp*(1+lv/89)      # 핀: 몸통 (y 92 와 옆판) 과 날개 (y 129, 218) 가 함께 물어 가운데 (y 110) 에서 휨이 0 이라고 봄 (어림)
    a('뿌리 뒤 핀', f"핀 Ø{dp:.0f}/{p['pin']['d']:.0f} 휨", f'{Fp*lv/1e3:.0f} N·m', Fp*lv/(np.pi/32*(dp**4-p['pin']['d']**4)/dp), 200., 2.); a('뿌리 카본 리브 2 mm', '핀 구멍 눌림', f'{Fb:.0f} N', Fb/(dp*2), 200., 2.); a('뿌리 카본 리브 2 mm', '스파와 핀 사이 휨 (높이 22, 구멍 뺌)', f'{T/4e3:.0f} N·m', T/4/(2*(22**3-0)/6/22), 200., 2.)
    a('뿌리 카본 리브 2 mm', '리브 → 위아래 껍질 접착 (양쪽 턱 14 mm, 길이 60)', f'{Fb:.0f} N', Fb/(2*2*14*60)*2, EP, 2.); a('뿌리 뒤 핀', '카본 옆판 구멍 눌림', f'{Fp*lv/ap:.0f} N', Fp*lv/ap/(dp*2), 200., 2.)
    Ft = Mt/70; sc = lambda F: F/4/(4.6*8)      # 나사 M3 네 개 (양쪽 둘씩), 인서트 Ø4.6 x 8
    a('꼬리관 뒤 받침', '관 둘레 접착 (관을 다 감쌈, 길이 46)', f'{Ft:.0f} N', 2*Ft/(np.pi*28*46), EP, 2.); a('꼬리관 뒤 받침', '볼 (관 양옆 살) 전단', f'{Ft:.0f} N', 1.5*Ft/(2*46*13), SH, 1.7); a('꼬리관 뒤 받침', '카본 옆판에 M3 네 개, 인서트 눌림 (접착은 덤)', f'{Ft:.0f} N', sc(Ft), PLA, 1.8); a('꼬리관 앞 받침', '관 둘레 접착 (길이 38)', f'{Ft:.0f} N', 2*Ft/(np.pi*28*38), EP, 2.); a('꼬리관 앞 받침', '카본 옆판에 M3 네 개, 인서트 눌림', f'{Ft:.0f} N', sc(Ft), PLA, 1.8)
    Fo = Mo/136+40; a('바깥 스파 받침', '고리 벽 3 길이 30', f'{Fo:.0f} N', ring(Fo, p['outer']['D'], 3, 30), PLA, 1.8)
    r = 12.5; a('다리 클램프', '붐관 접착 36 mm, 붐 축 비틀림', f'{Mx/1e3:.1f} N·m', Mx/(np.pi*25*36*r), EP, 2.); a('다리 클램프', '붐관 물림 압력 (고리 PLA), 앞뒤로 젖힘', f'{My/1e3:.1f} N·m', 6*My/25/36**2, PLA, 1.8); a('다리 클램프', '다리관 Ø20 물림 압력 (고리 40 mm)', f'{max(Mx, My)/1e3:.1f} N·m', 6*max(Mx, My)/20/40**2, PLA, 1.8)
    a('다리 클램프', '두 고리 사이 살 36 x 37, 모서리 집중 3배', f'{Mx/1e3:.1f} N·m', 3*(Mx/(36*37**2/6)), PLA, 1.7); a('다리 관', 'Ø20/18 휨 (클램프 아래)', f'{max(Mx, My)/1e3:.1f} N·m', max(Mx, My)/(np.pi/32*(20**4-18**4)/20), 200., 2.); a('붐관', 'Ø25/23 비틀림 전단 (다리 ~ 허브, 한계 50 가정)', f'{Mx/1e3:.0f} N·m', Mx/(2*np.pi/4*24**2*1), TC, 2.)
    a('다리 스프링 뚜껑', '관 속 접착 10 mm', f'{N:.0f} N', N/(np.pi*18*10), EP, 2.); return R
