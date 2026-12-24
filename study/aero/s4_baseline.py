"""3단계: 기준선. 트림 비행 (승강타로 Cm 0), 속도별 저항·전력, 실속, 중립점, 미계수, 조종 효과, 부위별 저항, 불확실성 (몬테카를로). results/s4_baseline.json, fig/s4_*.png"""
from aero_model import *; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'Malgun Gothic'; plt.rcParams['axes.unicode_minus'] = False
WT = M0['m']*G; ETA = .55; EWH = 5.0*.8*22.2      # 앞 프롭·모터·ESC 효율 0.55 (추정, span_sweep 와 같음), 배터리 80 %
def trim(V, cfg=None, cl=None, xt=.0):
    """수평 비행: 받음각·승강타 (뉴턴). 추력선은 무게중심 14.3 mm 아래 (cg_z_2m) -> 머리 듦."""
    q = .5*RHO*V*V*S_; a, e = 3., 0.; tgt = WT/q if cl is None else cl
    for _ in range(40):
        f = lambda a, e: (lambda r: np.array([r['CL']+r['CD']*np.tan(np.radians(a))-tgt, r['Cm']+r['CD']*.0143/C_]))(total(a, V=V, ele=e, cfg=cfg)); f0 = f(a, e); J = np.c_[f(a+.2, e)-f0, f(a, e+.5)-f0]/np.array([.2, .5]); d = np.linalg.solve(J, -f0); d = np.clip(d, -4, 4)*(1. if _ < 6 else .5); a += d[0]; e += d[1]
        if np.abs(d).max() < 1e-3: break
    r = total(a, V=V, ele=e, cfg=cfg, parts=True); r.update(V=V, a=a, ele=e, ok=bool(np.abs(f(a, e)).max() < 2e-3 and abs(e) <= 25 and a < 16)); return r
def clmax(cfg=None, V=15.):      # 트림한 최대 양력: 받음각을 올리며 Cm 0 이 되는 승강타
    best = (0, 0, 0)
    for a in np.arange(6, 17.1, .5):
        f = lambda e: total(a, V=V, ele=e, cfg=cfg)['Cm']; e0, e1 = 0., -8.; f0, f1 = f(e0), f(e1)
        for _ in range(8):
            if abs(f1-f0) < 1e-6: break
            e2 = float(np.clip(e1-f1*(e1-e0)/(f1-f0), -25, 25)); e0, f0, e1, f1 = e1, f1, e2, f(e2)
            if abs(f1) < 1e-3: break
        c = total(a, V=V, ele=e1, cfg=cfg)['CL']
        if c > best[0] and abs(f1) < .01: best = (c, float(a), float(e1))
    return best
def summary(cfg=None):
    c, a, e = clmax(cfg); Vs = np.sqrt(2*WT/(RHO*S_*c)); d = fd(3., cfg=cfg); return dict(CLmax=c, 실속받음각=a, 실속승강타=e, 실속kmh=Vs*3.6, 중립점mm=279.8-d['Cma']/d['CLa']*C_*1e3, 정적여유pct=-d['Cma']/d['CLa']*100, d=d)
if __name__ == '__main__':
    base = summary(); Vs = base['실속kmh']; print({k: (round(v, 3) if not isinstance(v, dict) else {a: round(b, 4) for a, b in v.items()}) for k, v in base.items()}); rows = []
    for kmh in (50, 52, 55, 60, 65, 69, 72, 75, 80, 85, 90, 100):
        r = trim(kmh/3.6); D = r['CD']*.5*RHO*(kmh/3.6)**2*S_; rows.append(dict(kmh=kmh, 가능=r['ok'], 받음각=r['a'], 승강타=r['ele'], CL=r['CL'], CD=r['CD'], LD=r['CL']/r['CD'], 저항N=D, 전기W=D*kmh/3.6/ETA, 분=EWH/(D*kmh/3.6/ETA)*60, km=EWH/(D/ETA)*3.6, 실속여유=kmh/Vs)); print({k: round(v, 3) for k, v in rows[-1].items()})
    alt = {}
    for n, cc in (('프롭 나란히', dict(propang=0.)), ('프롭 가로', dict(propang=1.)), ('다리 덮개 + 프롭 나란히', dict(propang=0., legfair=.55))):
        z = [trim(v/3.6, cc) for v in (55, 60, 69, 80)]; alt[n] = {str(v): dict(N=r['CD']*.5*RHO*(v/3.6)**2*S_, LD=r['CL']/r['CD'], 전기W=r['CD']*.5*RHO*(v/3.6)**3*S_/ETA) for v, r in zip((55, 60, 69, 80), z)}; print(n, alt[n])
    c = trim(69/3.6); parts = {n: dict(CD=v['CD'], N=v['CD']*.5*RHO*(69/3.6)**2*S_, pct=v['CD']/c['CD']*100) for n, v in c['parts'].items()}; [print(n, {a: round(b, 4) for a, b in v.items()}) for n, v in parts.items()]
    rng = np.random.default_rng(1); MC = []
    for i in range(120):
        U = rng.uniform; cc = dict(surf=U(0, 1), legfair=U(.7, 1.2), legshade=U(.45, .95), motcd=U(.5, .95), joint=U(.6, 1.5), propang=U(0, 1), propA=U(.0017, .0054), misc=U(.0005, .0025), fus=U(.85, 1.4), kt=CAL['kt']*U(.85, 1.12), kd=CAL['kd']*U(.75, 1.2), kb=U(.7, 1.8), propCN=U(.1, .5), ka=CAL['ka']*U(.8, 1.1)); r = trim(69/3.6, cc); s = summary(cc); MC.append(dict(CD=r['CD'], LD=r['CL']/r['CD'], N=r['CD']*.5*RHO*(69/3.6)**2*S_, CLmax=s['CLmax'], Vs=s['실속kmh'], NP=s['중립점mm'], SM=s['정적여유pct'], ele=r['ele'], **{k: s['d'][k] for k in ('CLa', 'Cma', 'Cnb', 'Clb', 'CYb', 'Clp', 'Cmq', 'Cnr', 'Clr', 'Cnp', 'CLq', 'Cm_ele', 'Cn_rud', 'Cl_ail')}))
    P = {k: [float(np.percentile([m[k] for m in MC], q)) for q in (5, 50, 95)] for k in MC[0]}; print({k: [round(x, 3) for x in v] for k, v in P.items()})
    save('s4_baseline.json', dict(stamp(입력=dict(M0=M0, 날개=W, 꼬리=T, BASE=BASE, CAL=CAL, 공기=dict(rho=RHO, nu=NU), 효율=ETA, 배터리Wh=EWH)), 요약=base, 속도표=rows, 프롭_다리_경우=alt, 부위별_69kmh=parts, 불확실성_5_50_95=P, 불확실성_범위='surf 0(매끈)~1(띠), 다리 Cd x0.7~1.2, 뒤 틀 그늘 0.45~0.95, 모터 Cd 0.5~0.95, 관절 x0.6~1.5, 프롭 방향 0~1, 가로 프롭 하나 17~54 cm2 (치수 어림 ~ RANS), 기타 5~25 cm2, 몸통 x0.85~1.4, 꼬리 기울기 0.85~1.12, 내리흐름 0.75~1.2, 몸통 모멘트 0.7~1.8, 프롭 법선력 0.1~0.5 (모두 고른 분포, 추정)'))
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6)); k = [r['kmh'] for r in rows if r['가능']]; ax[0].plot(k, [r['저항N'] for r in rows if r['가능']], 'o-', color='#2a78d6'); ax[0].set(title='수평 비행 저항 (계산)', xlabel='속도 km/h', ylabel='N'); ax[0].axvline(Vs, color='#e34948', ls='--'); ax[0].text(Vs+.5, 9, '실속', color='#e34948')
    pn = sorted(parts, key=lambda n: parts[n]['N']); ax[1].barh(pn, [parts[n]['N'] for n in pn], color='#2a78d6'); ax[1].set(title='69 km/h 부위별 저항 (N)'); [ax[1].text(parts[n]['N'], n, f" {parts[n]['pct']:.0f}%", va='center') for n in pn]
    al = np.arange(-8, 20.1, 1); 
    for sf, l, col in ((0., '매끈', '#2a78d6'), (.5, '가운데', '#555555'), (1., '거침 (띠)', '#eb6834')): ax[2].plot(al, [total(a, cfg=dict(surf=sf))['CL'] for a in al], color=col, label=l)
    ax[2].set(title='양력 곡선 (승강타 0)', xlabel='받음각 (도)', ylabel='CL'); ax[2].legend(); [x.grid(alpha=.3) for x in ax]; plt.tight_layout(); plt.savefig(FIG/'s4_baseline.png', dpi=110)
