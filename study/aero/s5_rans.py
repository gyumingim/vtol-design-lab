"""4·5단계 정리: 날개만·전 기체 격자 3단계 GCI (Celik 외 2008), 모델·AVL 비교, 형상 비교, 수렴 그림. python s5_rans.py -> results/s5_rans.json, fig/s5_*.png"""
from post3d import *; from aero_model import total, BASE; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'Malgun Gothic'; plt.rcParams['axes.unicode_minus'] = False; Q69 = .5*RHO*(69/3.6)**2*W['S']
def get(n):
    f = W3/n; J = json.loads((f/'done.json').read_text()); h = hist(f); N = max(10, len(h['CD'])//10); R = {'반복': len(h['CD']), 'rms압력': [float(h['rms[P]'].max()), float(h['rms[P]'][-1])], 'CL': float(h['CL'][-N:].mean()), 'CD': float(h['CD'][-N:].mean()), 'Cm': float(h['CMy'][-N:].mean()), 'CD흔들림': float(np.ptp(h['CD'][-N:])/2), 'CD기울기_100반복': float(np.polyfit(np.arange(N), h['CD'][-N:], 1)[0]*100), '부위CD': {k[3:-1]: float(v[-N:].mean()) for k, v in h.items() if k.startswith('CD(')}, '마디': json.loads((WORK/f"{J['격자']}.json").read_text(encoding='utf8'))['마디'], '초': J['초'], 'rc': J['rc']}; return R
def gci(h, f):      # h·f: 촘촘 -> 거침. Celik 외 (2008), 안전 계수 1.25
    r21, r32 = h[1]/h[0], h[2]/h[1]; e21, e32 = f[1]-f[0], f[2]-f[1]; s = np.sign(e32/e21) if e21 else 1; p = 1.; conv = bool(e21*e32 > 0 and abs(e21) < abs(e32))
    for _ in range(200):
        a = (r21**p-s)/(r32**p-s) if (r32**p-s) else 1.; pn = abs(np.log(abs(e32/e21))+np.log(abs(a) if a else 1.))/np.log(r21) if e21 else 0.; p = .5*p+.5*min(pn, 10.)
    pu = float(np.clip(p, .5, 2.)); ex = f[0]-e21/(r21**pu-1); return dict(차수=float(p), 쓴차수=pu, 단조=conv, 외삽=float(ex), GCI_pct=float(125*abs(e21/f[0])/(r21**pu-1)), 값=list(map(float, f)))
def nh(ns): return [n**(-1/3) for n in ns]
if __name__ == '__main__':
    D = {n.name: get(n.name) for n in sorted(W3.iterdir()) if (n/'done.json').exists() and n.name.split('_')[0] in 'U25 U20 U16 A25 A20 A16 fair fair2 noleg pac pal cone blk combo T20 V20'.split()}; O = {'풀이': D, 'GCI': {}}
    for g, k in (('U', '날개만'), ('A', '전 기체')):
        L = [f'{g}{i}_SA_a3' for i in (16, 20, 25)]
        if all(n in D for n in L):
            hh = nh([D[n]['마디'] for n in L]); O['GCI'][k] = {q: gci(hh, [D[n][q] for n in L]) for q in ('CL', 'CD', 'Cm')}
            if g == 'A': O['GCI'][k].update({f'CD({p})': gci(hh, [D[n]['부위CD'][p] for n in L]) for p in PARTS})
    b = D.get('A20_SA_a3'); m = total(3., cfg=dict(propA=0., propA0=0., propN=0., misc=0., surf=1.), parts=True); O['모델_a3_프롭없음'] = dict(CL=m['CL'], CD=m['CD'], Cm=m['Cm'], 부위={k: v['CD'] for k, v in m['parts'].items()})
    if b: O['형상'] = {n.split('_')[0]: dict(dCD=D[n]['CD']-b['CD'], dN69=(D[n]['CD']-b['CD'])*Q69, dCL=D[n]['CL']-b['CL'], dCm=D[n]['Cm']-b['Cm'], 부위dCD={p: D[n]['부위CD'].get(p, 0.)-b['부위CD'].get(p, 0.) for p in set(D[n]['부위CD']) | set(b['부위CD'])}) for n in D if n.split('_')[0] in ('fair', 'fair2', 'noleg', 'pac', 'pal', 'cone', 'blk', 'combo') and n.endswith('a3')}
    save('s5_rans.json', dict(stamp(풀이='SU2 8.5.0 INC_RANS, SA, FDS+MUSCL, Venkat K 2, Green-Gauss, 69 km/h, 받음각 3도 (몸 기준)'), **O))
    for n, r in D.items(): print(n, r['마디'], r['반복'], {k: round(r[k], 4) for k in ('CL', 'CD', 'Cm')}, '흔들림', round(r['CD흔들림'], 5), '기울기/100', round(r['CD기울기_100반복'], 5), 'rms', [round(x, 1) for x in r['rms압력']], {k: round(v, 4) for k, v in r['부위CD'].items()})
    print(json.dumps(O['GCI'], ensure_ascii=False)[:3000]); print({k: {a: (round(v, 4) if not isinstance(v, dict) else {x: round(y, 4) for x, y in v.items()}) for a, v in q.items()} for k, q in O.get('형상', {}).items()}); print(O['모델_a3_프롭없음'])
    fig, ax = plt.subplots(1, 2, figsize=(14, 4.6))
    for n in D: h = hist(W3/n); ax[0].plot(h['rms[P]'], label=n, lw=1); ax[1].plot(h['CD'], label=n, lw=1)
    ax[0].set(title='압력 잔차 (log10)', xlabel='반복'); ax[1].set(title='CD (힘 수렴)', xlabel='반복', ylim=(0, .2)); ax[1].legend(fontsize=7, ncol=2); [x.grid(alpha=.3) for x in ax]; plt.tight_layout(); plt.savefig(FIG/'s5_converge.png', dpi=110)
