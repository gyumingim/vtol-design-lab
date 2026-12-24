"""5단계 가: 풍동 자료 + 양력선 모델로 보는 형상 비교 (비틀림, 꼬리 크기·각, 날개꼴). RANS 는 s5_rans.py. 값은 계산. results/s5_model.json"""
from s4_baseline import *; import aero_model as am, aerolib as al
def row(n, cfg=None, 무게=0., 설명=''):
    s = summary(cfg); c = [trim(v/3.6, cfg) for v in (60, 69, 80)]; q = [.5*RHO*(v/3.6)**2*S_ for v in (60, 69, 80)]; r = dict(이름=n, CLmax=s['CLmax'], 실속kmh=s['실속kmh'], 정적여유pct=s['정적여유pct'], Cnb=s['d']['Cnb'], Clb=s['d']['Clb'], 저항N={v: float(k['CD']*Q) for v, k, Q in zip((60, 69, 80), c, q)}, LD69=float(c[1]['CL']/c[1]['CD']), 승강타69=float(c[1]['ele']), 받음각69=float(c[1]['a']), 무게g=무게, 설명=설명)
    cl = total(s['실속받음각'], V=15., ele=s['실속승강타'], cfg=cfg, parts=True); y = np.array(cl['y']); c_ = np.array(cl['cl_strip']); h = y > 0; r['실속때_cl_최대자리_y_m'] = float(y[h][np.argmax(c_[h])]); i = np.argmin(abs(y-.76)); r['실속때_에일러론자리_cl비'] = float(c_[i]/c_[h].max()); print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()}, flush=True); return r
R = [row('기준')]
for w, t in ((0., '0도'), (.5, '-1도'), (1.5, '-3도'), (2., '-4도')): R.append(row(f'비틀림 {t}', dict(wash=w)))
T0 = dict(T); A0 = am.CAL.copy()
for f in (.8, .9, 1.1, 1.2):      # 꼬리 판 길이만 바꿈 (시위 140 그대로): 무게는 판 넓이 비례 (추정)
    T['s'] = T0['s']*f; R.append(row(f'꼬리 길이 x{f}', None, 0., '판 길이만, 기울기 계수 kt·ka 는 기준값 그대로 (추정)')); T['s'] = T0['s']
for i in (-1., 1.): R.append(row(f'꼬리 붙임각 {i:+.0f}도', dict(tailinc=i)))
# 날개꼴: 같은 풍동 (UIUC) 끼리, Re 30만, 매끈/거친 띠. 날개 전체 계산 없이 단면 값만 비교
F = []
for n, t, v, th in (('SD7062B', 'SD7062BT', 3, 14.), ('SG6040', 'SG6040T', 3, 16.), ('CLARKYB', 'CLARKYBT', 3, 11.7), ('SG6042', 'SG6042T', 3, 10.), ('SG6043', 'SG6043T', 3, 10.), ('SD7037B', 'SD7037BT', 3, 9.2), ('SD7032D', 'SD7032T', 3, 10.), ('S7055', None, 1, 10.5)):
    q = {}
    for k, name in (('매끈', n), ('거침', t)):
        if not name: continue
        try: p = uiuc(name+'.DRG', 1 if (k == '매끈' and n in ('SD7032D', 'SD7037B', 'S7055')) else v)
        except Exception as e: q[k] = str(e)[:60]; continue
        for Re in (200000, 300000):
            if Re not in p: continue
            z = p[Re]; j = int(np.argmax(z[:, 1])); u = z[:j+1]; o = np.argsort(u[:, 1]); q[f'{k} Re{Re//1000}k'] = dict(CLmax=float(z[j, 1]), 잰끝=bool(j == len(z)-1), **{f'CD_cl{c}': float(np.interp(c, u[o, 1], u[o, 2])) for c in (.4, .7, 1.)})
    F.append(dict(이름=n, 두께pct=th, 값=q)); print(n, th, {k: ({a: round(b, 4) for a, b in v.items()} if isinstance(v, dict) else v) for k, v in q.items()}, flush=True)
save('s5_model.json', dict(stamp(방법='aero_model (UIUC 극곡선 + Weissinger), 표면 매끈·거침 가운데'), rows=R, 날개꼴=F))
