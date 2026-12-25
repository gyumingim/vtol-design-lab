"""F7 착지 몬테카를로 (PREREG 4절). python landing.py [rough] -> landing_loads.json (구조 담당용), results/landing_samples.csv.gz (낱낱 값), results/F7.json"""
import pin, sys, time, datetime, gzip, io, multiprocessing as mp; from sim import *; from tests import plant_, ctl0, wil, _B
import contextlib, gzip, io; SEED = 7_000_000;      # 3판 판정용 (1차는 2,500,000. 5,000,000 은 안 쓰고 버림)
FEETN = ['앞오른쪽', '앞왼쪽', '뒤오른쪽', '뒤왼쪽']
COL = 'i payload_kg wind6_mps wind_dir_deg yaw_deg weathervane slope_n_deg slope_e_deg mu dm_kg dcg_mm kt soc rho bias_roll_deg bias_pitch_deg bias_vn bias_ve bias_vd'.split()
OUT = 'result touched v_down v_side tilt_deg v_fwd_body v_right_body pitch_rel_deg roll_rel_deg p_dps q_dps r_dps wind_at_touch pos_err_m Ftot_peak_N t_peak_s F_FR F_FL F_RR F_RL Fx_body Fy_body Fz_body foot_peak_N f1_FR f1_FL f1_RR f1_RL f1_Fx f1_Fy f1_Fz stroke_max_mm tilt_max_deg pk_FR pk_FL pk_RR pk_RL st_FR st_FL st_RR st_RL strike_mask rest_tilt_deg'.split()
def draw(i, k=1.):
    r = np.random.default_rng(SEED+i); tn = lambda s, c: s*float(np.clip(r.standard_normal(), -c, c)); u = 99.
    while u > 8: u = 3.5*np.sqrt(-np.log(1-r.uniform()))
    d = r.uniform(0, 360); wv = int(r.uniform() < .5); yaw = (d+180+r.normal(0, 10)) % 360 if wv else r.uniform(0, 360); s = min(abs(r.normal(0, 2)), 5.); sd = r.uniform(0, 2*np.pi)
    return [i, .32*(i % 2), u, d, yaw, wv, s*np.cos(sd), s*np.sin(sd), r.uniform(.2, .5), tn(.01, 2.5)*6.938, tn(3, 2.5), 1+tn(.03, 2.5), r.uniform(.5, .85), r.uniform(1.13, 1.27), tn(1., 3), tn(1., 3), k*tn(.15, 3), k*tn(.15, 3), k*tn(.10, 3)]
EST = '자리 치우침 σ 0.5 m, 높이 치우침 σ 0.3 m, 자리 떠돌이 0.05 m/√s, 높이 떠돌이 0.03 m/√s, 자이로 치우침 σ 0.3 도/s, 반은 내려오는 중 (1~9 s) 에 한 번 튐: 자리 σ 1 m, 높이 σ 0.7 m (1 s 로 사라짐), 속도 σ 0.4 m/s (0.5 s 로 사라짐). 2배 = 모두 2배. 7 m 높이에서 시작. [모두 추정: 폰 시각-관성 추정기 자료 없음]'
def est_(i, c):
    if c not in ('est', 'est2'): return None
    r = np.random.default_rng(SEED+300_000+i); m = 2. if c == 'est2' else 1.; n = r.standard_normal(9); j = r.uniform() < .5; tj = r.uniform(1, 9); return np.array([.5*n[0], .5*n[1], .3*n[2], .05, .03, n[3], .7*n[4], 0., .4*n[5], *np.radians(.3*n[6:9])])*m*np.array([1, 1, 1, 1, 1, j, j, 0, j, 1, 1, 1])+np.array([0.]*7+[tj if j else -1.]+[0.]*4)
def land(a):
    x, var, k = a; q = dict(zip(COL, x)); key = {'payload': round(q['payload_kg'], 2), **{m: v for m, v in var.items() if m not in ('ctl', 'est', 'g2')}}; P = build(aero=_B.setdefault('a', load_aero()), dm=q['dm_kg'], dcg=q['dcg_mm']+var.get('dcg', 0.), kt=q['kt'], soc=q['soc'], rho=q['rho'], mu=q['mu'], slope=(q['slope_n_deg'], q['slope_e_deg']), terr=np.random.default_rng(SEED+600_000+int(q['i'])).uniform(-1, 1, 8) if 'g2' in var else None, **{m: v for m, v in key.items() if m != 'dcg'}); C = ctlb(var, q['payload_kg']); w = q['wind6_mps']; d = np.radians(q['wind_dir_deg'])
    ec = var.get('est'); y, S, TD, _ = fly(P, C, est=est_(int(q['i']), ec), h=7. if ec in ('est', 'est2') else 3.2, yaw=q['yaw_deg'], T=50. if ec in ('est', 'est2') else 40., prog=(0, 1.5, -1, 2, 1, 1), wind=(w*np.cos(d), w*np.sin(d), w, 1), bias=(np.radians(q['bias_roll_deg']), np.radians(q['bias_pitch_deg']), q['bias_vn'], q['bias_ve'], q['bias_vd']), noise=SENS, seed=SEED+int(q['i']), wv=int(q['weathervane'])); R = rotm(y[6:10]); rest = np.degrees(np.arccos(min(1., -(P.slope@R[:, 2]))))
    return list(x)+[S[0], float(TD[0] > 0), *TD[1:11], TD[12], TD[13], TD[14], TD[22], *TD[15:19], *TD[19:22], TD[23], *TD[24:28], *TD[28:31], TD[31]*1e3, TD[32], *TD[33:37], *(TD[37:41]*1e3), TD[41], rest]
def ctlb(var, pay):
    if 'g2' in var: import tests2 as T2; return T2.ctl2(var.get('tilt', 0.), round(pay, 2))
    return ctl0(**{m: v for m, v in var.items() if m in ('tilt', 'tilt_fa', 'liftx', 'booml')})
def batch2(I, tilt, case, pool): return batch(I, dict(tilt=tilt, g2=1, est=case), pool=pool)
def savecsv(D, n): buf = io.StringIO(); np.savetxt(buf, D, '%.5g', ',', header=','.join(ALL), comments=''); (H/f'results/{n}.csv.gz').write_bytes(gzip.compress(buf.getvalue().encode(), mtime=0))
def batch(I, var=None, k=1., pool=None): A = [(draw(i, k), var or {}, k) for i in I]; return np.array((pool.map(land, A, chunksize=20) if pool else [land(a) for a in A]), float)
ALL = COL+OUT; ix = {n: i for i, n in enumerate(ALL)}
def boot(x, q, B=400): r = np.random.default_rng(1); v = [np.percentile(x[r.integers(0, len(x), len(x))], q) for _ in range(B)]; return [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]
def dist(x): return dict(평균=float(x.mean()), 표준편차=float(x.std()), 백분위={str(q): float(np.percentile(x, q)) for q in (1, 5, 25, 50, 75, 90, 95, 99, 99.9)}, 최대=float(x.max()))
def summ(D):
    N0 = len(D); D = D[D[:, ix['foot_peak_N']] > 0]; k0 = N0-len(D)      # 40 s 안에 땅에 안 닿은 것 (속도 추정이 위로 치우쳐 못 내려옴) 은 착지 통계에서 뺌
    g = lambda n: D[:, ix[n]]; n = len(D); m = 6.938+g('dm_kg')+np.where(g('payload_kg') > 0, .354, 0); o = {}; R = dict(n=n, 돌린수=N0, 못내려옴=dict(수=k0, 비율=k0/N0, 구간95=wil(k0, N0)))
    for c in ('v_down', 'v_side', 'v_fwd_body', 'v_right_body', 'tilt_deg', 'pitch_rel_deg', 'roll_rel_deg', 'Ftot_peak_N', 'foot_peak_N', 'stroke_max_mm', 'tilt_max_deg'): R[c] = dist(g(c))
    R['최대 땅 반력 (무게의 배)'] = dist(g('Ftot_peak_N')/m/G); side = np.hypot(g('Fx_body'), g('Fy_body'))/np.maximum(-g('Fz_body'), 1); R['최대 힘 때 옆힘/수직힘'] = dist(side); R['발마다 최대 힘 N'] = {f: dist(g(c)) for f, c in zip(FEETN, ('pk_FR', 'pk_FL', 'pk_RR', 'pk_RL'))}
    ev = {'내려오는 속도 > 1.4 m/s': g('v_down') > 1.4, '내려오는 속도 > 1.0 m/s': g('v_down') > 1., '내려오는 속도 > 0.8 m/s': g('v_down') > .8, '옆 속도 > 0.5 m/s': g('v_side') > .5, '옆 속도 > 1 m/s': g('v_side') > 1., '기울기 (땅 기준) > 3도': g('tilt_deg') > 3, '기울기 > 5도': g('tilt_deg') > 5, '스프링 바닥 (25 mm)': g('stroke_max_mm') >= 25, '넘어짐 (60도) 또는 잃음': g('result') != 0, '착지 뒤 최대 기울기 > 15도': g('tilt_max_deg') > 15, '프롭·날개·꼬리 등 닿음': g('strike_mask') > 0}
    R['비율'] = {k: dict(비율=float(v.mean()), 수=int(v.sum()), 구간95=wil(int(v.sum()), n)) for k, v in ev.items()}; return R
DEF = {'좌표계': '몸축 FRD: x 앞, y 오른쪽, z 아래 (구조 해석의 페이지 좌표 x 뒤로·z 위 와는 x, z 부호가 반대). 원점 = 무게중심', '발 순서': 'FR 앞오른쪽, FL 앞왼쪽, RR 뒤오른쪽, RL 뒤왼쪽. 발 자리 (페이지 mm): 앞 x 121 / 뒤 x 284, y ±121.5, 땅 z -125.75', 'v_down': '첫 발이 닿는 순간 무게중심 속도의 땅에 수직인 성분 (땅 쪽 +), m/s', 'v_side': '같은 순간 땅에 나란한 속도 크기 m/s. v_fwd_body / v_right_body = 그것의 몸축 앞 / 오른쪽 성분', 'tilt_deg': '닿는 순간 기체 아래축과 땅 수직 사이 각 (땅 기울기 포함). 땅에 대한 자세: pitch_rel_deg **−** = 앞 들림 (뒤 발 먼저), + = 앞 숙임 (앞 발 먼저). roll_rel_deg **−** = 오른쪽 내려감 (오른 발 먼저), + = 왼쪽 내려감. 보통 피치·구름 각과 부호가 반대임 (커밋 9c1e724 전 판은 설명이 거꾸로였음, 숫자는 그대로). 따로점의 앞들림deg 는 + = 앞 들림, 구름deg 는 + = 오른쪽 내려감', 'Ftot_peak_N': '네 발 수직 힘 합의 최대 (N). F_FR.. = 그 순간 발마다 수직 힘, Fx/Fy/Fz_body = 그 순간 땅이 기체에 주는 힘 합 (몸축, 위로 밀면 Fz < 0)', 'foot_peak_N': '한 발 수직 힘의 최대. f1_* = 그 순간의 네 발 힘과 몸축 힘 합', 'pk_*': '발마다 전체 시간의 최대 수직 힘 (같은 순간이 아님)', 'st_*': '발마다 최대 눌림 mm (행정 25, 넘으면 400 N/mm 받침)', 'strike_mask': '닿은 자리 비트: 0·1 날개 끝, 2 앞 프롭, 3·4 V 꼬리 끝, 5·6 앞 리프트 프롭 앞끝, 7·8 뒤 리프트 프롭 뒤끝, 9·10 앞 리프트 프롭 바깥끝, 11 꼬리 블록, 12 코', '못내려옴': '40 s 안에 땅에 안 닿은 줄 (foot_peak_N = 0). 아래 모든 통계·비율은 땅에 닿은 것만 (n). 낱낱 값을 뽑아 쓸 때 이 줄은 뺄 것', 'result': '0 섬, 1 자세 잃음, 2 발보다 다른 곳 먼저 닿음, 3 넘어짐', '땅 힘 모형': '발 하나 = legs2 스프링 (3.61 N/mm, 미리 눌림 16 mm, O링 8 N, 관 마찰 0.2) + 쿨롱 마찰. 땅·기체는 단단함 (기체 휨 없음 = 힘이 크게 나오는 쪽)', '마찰': '낱낱 mu = 고르게 0.2~0.5'}
def drops():
    """바람·제어 없이 정해진 속도로 떨어뜨림."""
    Z = np.zeros; o = []
    for pay, v, (pi, ro), lift, mu, vs in [(p, v, a, l, m, s) for p in (0., .32) for v in (.5, 1., 1.4, 2.13) for a in ((0, 0), (5, 0), (-5, 0), (0, 5), (3, 3)) for l in (0., 2/3) for m in (.3,) for s in ((0, 0),)]+[(p, 1.4, (0, 0), 0., m, s) for p in (0., .32) for m in (.2, .5, .7) for s in ((.5, 0), (-.5, 0), (0, .5), (0, 1.), (1., 0))]:
        P = plant_(payload=p_(pay), mu=mu)._replace(rho=1e-12, qd=Z(3)); y = y0(eul=(ro, -pi, 0)); R = rotm(y[6:10]); y[2] = -max((R@f)[2] for f in P.feet); y[3], y[4], y[5] = vs[0], vs[1], v; FN, c = Z(4), Z(4); pk = np.zeros(4); st = np.zeros(4); g = 0.; at = None; f1 = 0.; at1 = None
        for i in range(6000):
            Rn = rotm(y[6:10]); ext = np.concatenate([Rn.T@np.array([0, 0, -lift*P.m*G]), Z(3)]); y = step(P, y, 1e-4, Z(4), 0., Z(3), Z(3), 23., Z(5), ext, FN, c); pk = np.maximum(pk, FN); st = np.maximum(st, c)
            if FN.sum() > g: g = FN.sum(); F, _, _ = contact(P, y, rotm(y[6:10]), Z(4), Z(4)); at = (FN.copy(), rotm(y[6:10]).T@F)
            if FN.max() > f1: f1 = FN.max(); F, _, _ = contact(P, y, rotm(y[6:10]), Z(4), Z(4)); at1 = (FN.copy(), rotm(y[6:10]).T@F)
            if i > 600 and FN.sum() == 0 and y[5] < 0: break
        o.append(dict(짐g=int(pay*1000), 내려오는속도=v, 앞들림deg=-pi, 앞발먼저deg=pi, 구름deg=ro, 양력몫=round(lift, 2), 마찰=mu, 앞속도=vs[0], 오른쪽속도=vs[1], 최대땅반력_N=round(g), 무게의배=round(g/P.m/G, 1), 그때발힘_N=[round(q) for q in at[0]], 그때몸축힘_N=[round(q) for q in at[1]], 한발최대_N=round(f1), 한발최대때발힘_N=[round(q) for q in at1[0]], 한발최대때몸축힘_N=[round(q) for q in at1[1]], 눌림mm=round(1e3*st.max(), 1), 바닥닿음=bool(st.max() > .025)))
    return o
def p_(x): return x
def signs(D):
    """부호 설명을 발 힘으로 확인: 기울기가 큰 착지에서 먼저/세게 닿는 발이 설명과 같은가"""
    g = lambda n: D[:, ix[n]]; on = g('foot_peak_N') > 0; p, r = g('pitch_rel_deg'), g('roll_rel_deg'); fr = g('F_FR')+g('F_FL')-g('F_RR')-g('F_RL'); rt = g('F_FR')+g('F_RR')-g('F_FL')-g('F_RL'); o = {}
    for n, m, f in (('pitch_rel > 3 (앞 숙임): 앞 발 힘 > 뒤 발 힘', p > 3, fr), ('pitch_rel < -3 (앞 들림): 뒤 발 힘 > 앞 발 힘', p < -3, -fr), ('roll_rel > 3 (왼쪽 내려감): 왼 발 힘 > 오른 발 힘', r > 3, -rt), ('roll_rel < -3 (오른쪽 내려감): 오른 발 힘 > 왼 발 힘', r < -3, rt)):
        m = m & on; o[n] = dict(수=int(m.sum()), 맞는비율=round(float((f[m] > 0).mean()), 3) if m.any() else None)      # 100 % 가 아닌 까닭: 합이 최대인 순간은 반대쪽 발이 뒤따라 닿은 때일 수 있음
    for n, a, b in (('앞뒤', p, fr), ('좌우', r, -rt)): c = float(np.corrcoef(a[on], (b/np.maximum(g('Ftot_peak_N'), 1))[on])[0, 1]); o['상관 '+n] = round(c, 3); assert c > .4, (n, c)
    P = plant_()
    for n, eu, k, low in (('앞 들림 5도', (0, 5, 0), 0, (2, 3)), ('오른쪽 내려감 5도', (5, 0, 0), 1, (0, 2))):      # 정해진 자세: 기록식의 부호와 가장 낮은 발
        R = rotm(y0(eul=eu)[6:10]); q = R.T@np.array([0., 0., -1.]); v = np.degrees((np.arctan2(-q[0], -q[2]), np.arctan2(q[1], -q[2])))[k]; z = [(R@f)[2] for f in P.feet]; lo = tuple(sorted(np.argsort(z)[-2:])); assert abs(v+5) < 1e-9 and lo == low, (n, v, lo); o[n] = f"{'pitch_rel' if k == 0 else 'roll_rel'} = {v:.1f}, 가장 낮은 발 = {[FEETN[x] for x in lo]}"
    return o
if __name__ == '__main__':
    VAR = dict(tilt=json.loads((H/'cand.json').read_text(encoding='utf8'))['고른기울임'], g2=1)      # 고른 모양 (cand.json, gains2.json)
    t0 = time.time(); a = load_aero(); meta = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 공력=dict(sha=a['sha'], 만든시각=a['made'], 판=a['ver']), 씨앗=SEED, 스크립트='study/flight/landing.py', 계획='study/flight/PREREG.md 4절·6절·7절', 모양=f"리프트 모터 바깥 {VAR['tilt']:g}도", 성격='계산값 (실측 아님). 제어기 = ArduPilot 구조를 흉내 낸 단순 제어기')
    RS = 'resum' in sys.argv      # 낱낱 값 csv 로 집계만 다시
    if RS: rd = lambda n: np.genfromtxt(io.StringIO(gzip.decompress((H/f'results/{n}.csv.gz').read_bytes()).decode()), delimiter=',', skip_header=1); D, rough = rd('landing_samples'), rd('landing_samples_rough'); meta.update(made=json.loads((H/'landing_loads.json').read_text(encoding='utf8'))['meta']['made'], 집계다시=meta['made'])
    with (contextlib.nullcontext() if RS else mp.Pool(pin.NW)) as pool:
      if not RS:
        D = np.zeros((0, len(ALL)))
        while len(D) < 20000:
            D = np.vstack([D, batch(range(len(D), len(D)+2000), VAR, pool=pool)]); k = int((D[:, ix['v_down']] > 1.4).sum()); w = wil(k, len(D)); f = D[:, ix['foot_peak_N']]; b = boot(f, 99); hw, hb = (w[1]-w[0])/2, (b[1]-b[0])/2/np.percentile(f, 99); print(len(D), 'P(>1.4)', w, '발힘99%', b, round(hb, 3), round(time.time()-t0), 's', flush=True)
            if hw <= .005 and hb <= .05 and len(D) >= 6000: break
        rough = batch(range(100000, 102000), VAR, k=3., pool=pool)
    buf = io.StringIO(); np.savetxt(buf, D, '%.5g', ',', header=','.join(ALL), comments=''); (H/'results/landing_samples.csv.gz').write_bytes(gzip.compress(buf.getvalue().encode(), mtime=0)); buf = io.StringIO(); np.savetxt(buf, rough, '%.5g', ',', header=','.join(ALL), comments=''); (H/'results/landing_samples_rough.csv.gz').write_bytes(gzip.compress(buf.getvalue().encode(), mtime=0))
    W = D[:, ix['wind6_mps']]; bins = {f'{lo}~{lo+2} m/s': summ(D[(W >= lo) & (W < lo+2)]) for lo in (0, 2, 4, 6)}; cc = np.corrcoef(D[:, [ix[c] for c in ('v_down', 'v_fwd_body', 'v_right_body', 'pitch_rel_deg', 'roll_rel_deg', 'wind6_mps')]].T); S = summ(D)
    lab = ['wind6_mps', 'slope', 'mu', 'bias_vd', 'bias_tilt', 'bias_vh', 'payload_kg', 'soc', 'weathervane']; X = np.stack([W, np.hypot(D[:, ix['slope_n_deg']], D[:, ix['slope_e_deg']]), D[:, ix['mu']], D[:, ix['bias_vd']], np.hypot(D[:, ix['bias_roll_deg']], D[:, ix['bias_pitch_deg']]), np.hypot(D[:, ix['bias_vn']], D[:, ix['bias_ve']]), D[:, ix['payload_kg']], D[:, ix['soc']], D[:, ix['weathervane']]]); from scipy.stats import spearmanr
    sens = {o: {l: round(float(spearmanr(x, D[:, ix[o]])[0]), 2) for l, x in zip(lab, X)} for o in ('v_down', 'v_side', 'tilt_deg', 'foot_peak_N', 'tilt_max_deg')}
    J = dict(meta=meta, 부호검사=signs(D), 단위='m/s, 도, N, mm, kg', 정의=DEF, 뽑은분포='PREREG.md 4절 (바람 Weibull k2 척도 3.5 자름 8 [추정], 땅 기울기 절반정규 2도 [추정], 마찰 0.2~0.5 [추정], 센서 치우침 [추정])', 낱낱값='results/landing_samples.csv.gz (줄 = 착지 한 번, 열 이름 = 첫 줄). 구조 몬테카를로는 이 줄을 그대로 뽑아 쓰면 상관이 살아 있음', 열=ALL, 전체=S, 짐별={'0 g': summ(D[D[:, ix['payload_kg']] == 0]), '320 g': summ(D[D[:, ix['payload_kg']] > 0])}, 바람별=bins, 거친경우_속도추정치우침3배=summ(rough), 상관=dict(순서=['v_down', 'v_fwd_body', 'v_right_body', 'pitch_rel', 'roll_rel', 'wind6'], 값=cc.round(3).tolist()), 민감도_스피어만=sens, 따로점=drops(), 기준점=dict(낙하10cm=1.4, CS_VLA=2.13))
    (H/'landing_loads.json').write_text(json.dumps(J, ensure_ascii=False, indent=1, default=float), encoding='utf8'); print(json.dumps(S['비율'], ensure_ascii=False, indent=0)); print({k: S[k]['백분위'] for k in ('v_down', 'v_side', 'tilt_deg', 'foot_peak_N', 'stroke_max_mm')}); print(json.dumps(sens, ensure_ascii=False)); print('거침', json.dumps(J['거친경우_속도추정치우침3배']['비율'], ensure_ascii=False)); print(round(time.time()-t0), 's')
