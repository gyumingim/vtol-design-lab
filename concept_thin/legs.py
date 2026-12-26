"""유리섬유 판다리로 내린 착지: 경우 묶음, 뼈대 하중, 넘어짐 한계, 발이 걸린 경우, 다리·뿌리 검산. 붐 허브 손 설계 (치수와 무게)."""
import numpy as np, geom as G, glass
RHO = 1.24e-3
def hub():      # 하나: 옆벽 2장 (날개 모양, 1.6), 붐 고리 2개, 붐 등뼈, 스파 고리 2개, 껍질에 붙는 턱 4줄
    xs = np.arange(162, 330, 4.); h = np.array([G.zlim(x, 391.)[1]-G.zlim(x, 391.)[0]-2.4 for x in xs]); A = np.trapezoid(np.maximum(h, 0), xs); hole = np.pi/4*(20.4**2+16.4**2)
    V = {'날개 모양 옆벽 2장 (1.6 mm)': 2*1.6*(A-hole), '붐 고리 Ø25, 벽 3, 길이 28 ×2': 2*np.pi*28.*3*28, '붐과 날개 사이 등뼈 2줄 (2×9×168)': 2*2*9*168., '안쪽 스파 고리 벽 3.2, 길이 26': np.pi*23.2*3.2*26, '바깥 스파 고리 벽 3, 길이 26': np.pi*19*3*26, '껍질 접착 턱 4줄 (10×1.2×168)': 4*10*1.2*168., '가운데 칸막이 3장 (1.6×22×22)': 3*1.6*22*22}
    g = {k: round(v*RHO, 1) for k, v in V.items()}; one = sum(g.values())+4+5      # 나사·인서트 4, 접착제 5
    return dict(parts_g=g, one_g=round(one, 1), total_g=round(2*one*1.05, 0), how='하나에 PLA '+str(round(sum(g.values())))+' g + 나사 4 + 접착제 5, 두 개, 5 % 더함 (다리 하중이 없어져 가벼워짐)')
HUB = hub()
S0 = dict(barstock=1055., laminate=1448., KF=.6, K10=.9)      # MPa: Gordon GC-67-UB 휨 153 ksi / GC-70-UL 210 ksi (제조사 표). 피로 0.6 (1만 번, S = 1 - 0.1 log N 어림), -10 %
GLUE, NYL = 30., 60.      # 구조용 에폭시 전단 (가정), 나일론 66 전단 세기 (가정)
DIR = [(-3., 0.), (3., 0.), (0., -3.), (0., 3.)]
def grid(tilts, mus, ks=(.9, 1., 1.1)): return [dict(pitch=a, roll=b, mu=m, vx=vx, vy=vy, ks=k) for a, b in tilts for m in mus for vx, vy in ([(0., 0.)] if m == 0 else DIR) for k in ks]
T3 = [(a, b) for a in (0., 3., -3.) for b in (0., 3., -3.)]; T5 = [(a, b) for a in (5., -5.) for b in (5., -5.)]
def dbl(q): return q
def plate(p, o, tg, x, pt):      # 옆판 휨: 앞쪽 (x<207) 은 앞 짐 + 앞다리, 뒤쪽은 뒤 짐 + 꼬리 + 뒷다리 + 핀이 미는 몫
    core = (tg == 'core') | (tg == 'tail') | (tg == 'leg'); X = pt[:,1]; z = .0735; front = x < 208
    if front: sel = core & (X < x/1e3) & ~((tg == 'leg') & (X > .1)); return glass.cut(o, sel, (0, 1), (x/1e3, 0, z))[0][:,:,1]
    leg = (tg == 'leg') & (X > .1); sel = (core & (tg != 'leg') & (X > x/1e3)) | leg; M = glass.cut(o, sel, (2, 3), (x/1e3, 0, z))[0][:,:,1]; w = (tg == 'wing') | (tg == 'boom'); Mw = glass.cut(o, w, (), (.207, 0, z))[0][:,:,1]; return M+Mw*(286-x)/79.
def run(p, pt, tg, cutset, parts_load):
    q = p['gleg']; LG = glass.legs(q); CS = [cutset(p, pt, tg, s)[1] for s in (1, -1)]; O, by, D, land_ = {}, [], {}, []; sf_g = lambda s, S=S0['laminate']: S*S0['KF']*S0['K10']/s; worst = {}
    from pack import plate_h
    hp = lambda x: plate_h(x, p['plate']['y'])[1]-plate_h(x, p['plate']['y'])[0]; ZW_ = 2*4*26**2/6; h2 = hp(207); I2 = 2*4*(h2**3-20.4**3)/12; h3 = hp(219); Z3 = 2*4*h3**2/6
    secs = [('카본 옆판 창·홈 자리 x 172 (덧판, 모서리 R5, 집중 1.8배)', 172., lambda M: 1.8*M/ZW_), ('카본 옆판 스파 구멍 x 207 (덧판, 구멍 둘레 2배)', 206., lambda M: max(M*h2/2/I2, 2*M*10.2/I2)), ('카본 옆판 스파 뒤 x 219 (덧판)', 219., lambda M: M/Z3)]
    def batch(name, cs, judged, **k):
        o = glass.fall(q, LG, pt, cs, T=.2, **k); st = glass.strip(o, LG); g = np.linalg.norm(o['A'], axis=2).max(0)/9.81; best = {}
        for side, C in zip((1, -1), CS):
            Ms = {n: glass.cut(o, c['sel'], (0, 1) if n.startswith('옆판') else (), c['at'])[0] for n, c in C.items()}
            if 1: s_ = C['옆판 (앞쪽 짐)']; s_ = (((tg == 'core') | (tg == 'leg')) & (pt[:,1] < .206)); Ms['옆판 (앞쪽 짐)'] = glass.cut(o, s_, (0, 1), (.207, 0, .0735))[0]
            Md = {n: glass.sdof(M, C[n]['fr'], o['dt']) if C[n].get('fr') else M for n, M in Ms.items()}
            for j in range(len(cs)):
                for MM in (Ms, Md):
                    M = {n: v[:,j] for n, v in MM.items()}; r = parts_load(M, p)
                    for n, v in r.items():
                        a = v.get('sf', v.get('sf_시험하중_27Nm', -v['Nm']))
                        if n not in best or a < best[n][0]: best[n] = (a, v, j)
                    if judged: h = lambda a, ax: float(np.hypot(*M[a][:,ax].T).max()); D.update(T=max(D.get('T', 0), float(np.abs(M['날개 뿌리 y 110'][:,1]).max())), tail=max(D.get('tail', 0), h('꼬리관 뿌리', [1, 2])), outer=max(D.get('outer', 0), h('바깥 스파 y 451', [0, 2])), boom=max(D.get('boom', 0), h('붐 앞 허브 끝', [1, 2]), h('붐 뒤 허브 끝', [1, 2])))
        for n, x, f in secs:
            M = plate(p, o, tg, x, pt); M = np.maximum(np.abs(M).max(0), np.abs(glass.sdof(M, CS[0]['앞 스파 y 25']['fr'], o['dt'])).max(0)); j = int(M.argmax()); s = f(M[j]*1e3); best[n] = (200/s, dict(Nm=round(float(M[j]), 1), MPa=round(float(s)), sf=round(float(200/s), 1)), j)
        O[name] = {n: v[1] for n, v in best.items()}; O[name]['_worst'] = {n: {k_: (v_ if np.isscalar(v_) else list(v_)) for k_, v_ in cs[v[2]].items()} for n, v in best.items()}
        s = {k_: max(a[k_] for a in st) for k_ in st[0]}; F = o['F']; ar = (o['f'][2:]+o['d'][:,:,2:])+o['c']-np.array([.257, 0, .035]); Mr = np.abs(np.cross(ar, F[:,:,2:]).sum(2)).max((0, 1)); af = (o['f'][:2]+o['d'][:,:,:2])+o['c']-np.array([-.018, 0, .03]); Mf = np.abs(np.cross(af, F[:,:,:2]).sum(2)).max((0, 1))
        sfm = min(v['sf'] for v in O[name].values() if isinstance(v, dict) and 'sf' in v); sl = np.array([abs(c.get('vx', 0)) > 0 for c in cs])
        by.append(dict(case=name, judged=judged, n=len(cs), g=round(float(g.max()), 1), stroke=round(float(o['stroke'].max())), sf=sfm, glass_MPa=round(s['sig']), glass_sf=round(sf_g(s['sig']), 2), glass_sf_low=round(sf_g(s['sig'], S0['barstock']), 2), tail_noslide_mm=round(float(o['clr'][~sl,1].min())) if (~sl).any() else None, sleeve_MPa=round(s['sl']), shear_MPa=round(s['tau'], 1), glue_MPa=round(s['glue'], 1), root_Nm=round(s['M0'], 1), root_side_Nm=round(s['Me'], 1), foot_h_N=round(s['Fh']), foot_N=round(float(o['N'].max())), prop_mm=round(float(o['clr'][~sl,0].min())) if (~sl).any() else None, prop_slide_mm=round(float(o['clr'][:,0].min())), tail_mm=round(float(o['clr'][:,1].min())), belly_mm=round(float(o['clr'][:,8:].min())), rear_block_Nm=[round(float(v)) for v in Mr], front_block_Nm=[round(float(v)) for v in Mf], touch=int(np.isfinite(o['hit']).sum()), snapped=int(o['brk'].any(1).sum()))); return o
    batch('착지 7.2 km/h, 수평', grid([(0., 0.)], (0., .2, .4)), 1); batch('착지 7.2 km/h, 3도', grid(T3[1:], (0., .2, .4)), 1); batch('착지 7.2 km/h, 3도, 미끄럼 한계 안', [dict(pitch=a, roll=b, mu=m, vx=u, vy=v, ks=k) for a, b in T3 for m in (.2, .4) for u, v in ((-2., 0.), (1., 0.), (0., -1.), (0., 1.)) for k in (.9, 1., 1.1)], 1); batch('착지 7.2 km/h, 5도 앞뒤+옆 (참고)', grid(T5, (0., .2, .4)), 0); batch('마찰 0.6~0.8, 3도까지 (참고)', grid(T3, (.6, .8)), 0)
    sn = lambda k: [10. if i == k else .4 for i in range(4)]; SC = [dict(mu=sn(k), vx=a*v, vy=b*v, ks=1.) for k in range(4) for a, b in ((1, 0), (-1, 0), (0, 1), (0, -1)) for v in (1., 3.)]
    batch('발 하나가 걸림 1~3 m/s, 신발 나사가 끊김 (참고)', SC, 0, fb=q['brk_N']*1.2); batch('발 하나가 걸림 1~3 m/s, 안 끊기면 (비교)', SC, 0)
    # 넘어짐
    VX = [-3., -2.5, -2., -1.5, -1., -.5, 0., .5, 1., 1.5, 2., 2.5, 3.]; TI = [(0., 0.), (3., 0.), (-3., 0.), (0., 3.), (3., 3.), (-3., 3.)]; RB = []; lim = {}
    for ax in ('vx', 'vy'):
        cs = [{'pitch': a, 'roll': b, 'mu': m, ax: v} for m in (.2, .4) for a, b in TI for v in VX]; o = glass.fall(q, LG, pt, cs, T=1.5, dt=6e-5, every=20)
        for j, c in enumerate(cs): n = int(np.ceil(o['hit'][j]/o['dt'])) if np.isfinite(o['hit'][j]) else len(o['X']); RB.append(dict(**c, 닿음=bool(np.isfinite(o['hit'][j])), 닿은곳=glass.CN[o['hw'][j]] if o['hw'][j] >= 0 else None, 닿은시각=round(float(o['hit'][j]), 2) if np.isfinite(o['hit'][j]) else None, 튄높이mm=round(float(max(0, o['zf'][8:n,j].min(1).max() if n > 9 else 0))*1e3), 최대기울기=round(float(o['tilt'][:n,j].max()), 1), 땅까지mm=round(float(o['clr'][j].min()))))
        bad = lambda v: any(r['닿음'] for r in RB if ax in r and r[ax] == v)
        for sg, nm in ((-1, 'neg'), (1, 'pos')): L = 0.; [L := v for v in (.5, 1., 1.5, 2., 2.5, 3.) if L == v-.5 and not bad(sg*v)]; lim[ax+nm] = L
    lim['still_ok'] = not any(r['닿음'] for r in RB if not r.get('vx') and not r.get('vy'))
    # 검산
    o = glass.fall(q, LG, pt, [dict(), dict(pitch=3., roll=3.)], T=.35, zeta=0.); e = o['E']; o2 = glass.fall(q, LG, pt, [dict(vx=-2., mu=.2), dict(vx=2., mu=.4), dict(vy=3., mu=.4)], T=.2); sl = o2['vh'] > .05
    J = (o2['N'].sum(2)*o2['dt']).sum(0); chk = dict(energy_err_pct=round(float(np.abs(e/e[0]-1).max()*100), 2), friction_over_muN=[round(float(o2['fr'][:,k][sl[:,k]].sum()/(m*o2['N'][:,k][sl[:,k]].sum())), 4) for k, m in enumerate((.2, .4, .4))], note='미끄러지는 동안 마찰 충격량 / (마찰계수 x 수직 충격량). 1 이면 마찰이 발 속도의 반대쪽으로 온전히 걸린 것')
    return O, by, D, RB, lim, chk
def leg_checks(p, by, a):
    """다리와 뿌리. a(부품, 무엇, 하중, 응력, 한계, 합격선)"""
    q = p['gleg']; J = [b for b in by if b['judged']]; m = lambda k: max(b[k] for b in J); b_, t, Lc = q['b'], q['t'], q['clamp']; M0, Me = m('root_Nm')*1e3, m('root_side_Nm')*1e3; S = S0['laminate']*S0['KF']*S0['K10']; mv = lambda k, i: max(b[k][i] for b in J)*1e3
    a('유리섬유 판', f'휨 + 비틀림, 3도까지 (제조사 1448 MPa x 피로 0.6 x 0.9)', f"{M0/1e3:.0f} N·m", m('glass_MPa'), S, 1.5); a('유리섬유 판', '판 겹 접착층 전단 (에폭시 30 가정)', f"{m('glue_MPa')} MPa", m('glue_MPa'), GLUE, 2.)
    a('유리섬유 판', '같은 휨, 1055 MPa 짜리 판이면 (참고)', f"{M0/1e3:.0f} N·m", m('glass_MPa'), S0['barstock']*S0['KF']*S0['K10'], 1.3); a('유리섬유 판', '판 속 비틀림 + 자름 전단 (한계 60 x 0.9 가정)', f"{m('shear_MPa')} MPa", m('shear_MPa'), 54., 1.5); a('유리 끈통 ±45도', '비틀림 전단 (한계 150 가정)', f"{m('sleeve_MPa')} MPa", m('sleeve_MPa'), 150., 1.5)
    a('다리 뿌리 소켓', f'판이 눌리는 압력, 물림 {Lc:.0f} mm, 휨', f'{M0/1e3:.0f} N·m', 6*M0/b_/Lc**2, 50., 1.8); a('다리 뿌리 소켓', '옆날이 눌리는 압력 (앞뒤로 밀림)', f'{Me/1e3:.0f} N·m', 6*Me/t/Lc**2, 50., 1.8)
    for n, k, L, h, d, vf in (('앞', 'front_block_Nm', 38, 48, (26, 34), .35), ('뒤', 'rear_block_Nm', 60, 56, (46, 34), .2)):
        My = mv(k, 1); r = np.hypot(*d)/2; F = My/2/(4*r)+m('foot_N')/4; a(f'다리 뿌리 볼트 {n} (M4 알루미늄 4개)', '카본 귀 구멍 눌림', f'{My/1e3:.0f} N·m', F/(4*2), 200., 2.); a(f'다리 뿌리 볼트 {n} (M4 알루미늄 4개)', '볼트 전단 (7075, 한계 200 가정)', f'{F:.0f} N', F/8.8, 200., 2.); Mx = mv(k, 0)+M0*0; a(f'다리 뿌리 블록 {n}', f'가운데 휨 (PLA {L}×{h}, 살 {vf*100:.0f} %로 봄)', f'{(M0+Mx/2)/1e3:.0f} N·m', (M0+Mx/2)/(L*h*h/6*vf), 20., 1.7)
    Fh = max(b['foot_h_N'] for b in J); a('신발 나사', '나일론 M3 전단이 안 끊겨야 함 (3도까지)', f'{Fh} N', Fh, q['brk_N']*.8, 1.0)
