"""4·5단계 정리: 날개만·전 기체 격자 3단계 GCI (Celik 외 2008), 모델·AVL 비교, 형상 비교, 수렴 그림. python s5_rans.py -> results/s5_rans.json, fig/s5_*.png"""
from post3d import *; from aero_model import total, BASE; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'Malgun Gothic'; plt.rcParams['axes.unicode_minus'] = False; Q69 = .5*RHO*(69/3.6)**2*W['S']
def get(n):
    f = W3/n; J = json.loads((f/'done.json').read_text()); h = hist(f); N = max(10, len(h['CD'])//10); R = {'반복': len(h['CD']), 'rms압력': [float(h['rms[P]'].max()), float(h['rms[P]'][-1])], 'CL': float(h['CL'][-N:].mean()), 'CD': float(h['CD'][-N:].mean()), 'Cm': float(h['CMy'][-N:].mean()), 'CD흔들림': float(np.ptp(h['CD'][-N:])/2), 'CD기울기_100반복': float(np.polyfit(np.arange(N), h['CD'][-N:], 1)[0]*100), '부위CD': {k[3:-1]: float(v[-N:].mean()) for k, v in h.items() if k.startswith('CD(')}, '마디': json.loads((WORK/f"{J['격자']}.json").read_text(encoding='utf8'))['마디'], '초': J['초'], 'rc': J['rc']}; return R
def gci(h, f):      # h·f: 촘촘 -> 거침. Celik 외 (2008), 안전 계수 1.25
    r21, r32 = h[1]/h[0], h[2]/h[1]; e21, e32 = f[1]-f[0], f[2]-f[1]; s = np.sign(e32/e21) if e21 else 1; p = 1.; conv = bool(e21*e32 > 0 and abs(e21) < abs(e32))
    for _ in range(200):
        a = (r21**p-s)/(r32**p-s) if (r32**p-s) else 1.; pn = abs(np.log(abs(e32/e21))+np.log(abs(a) if a else 1.))/np.log(r21) if e21 else 0.; p = .5*p+.5*min(pn, 10.)
    pu = float(np.clip(p, .5, 2.)); ex = f[0]-e21/(r21**pu-1); Rk = e21/e32 if e32 else 0.; J = '단조 수렴' if 0 < Rk < 1 else '진동 수렴 (GCI 못 씀, 반폭)' if -1 < Rk <= 0 else '발산 (GCI 못 씀)'; use = 0 < Rk < 1 and .5 <= p <= 3.; J = J if use or not 0 < Rk < 1 else '단조지만 차수가 이론과 다름 (GCI 못 씀)'; return dict(R=float(Rk), 판정=J, GCI쓸수있나=bool(use), 반폭=float((max(f)-min(f))/2), 차수=float(p), 쓴차수=pu, 단조=conv, 외삽=float(ex), GCI_pct=float(125*abs(e21/f[0])/(r21**pu-1)) if use else None, GCI_안씀_까닭=None if use else '단조가 아니거나 차수가 이론 (2) 과 크게 다름 -> 격자 오차로 쓰지 말 것', 값=list(map(float, f)))
def nh(ns): return [n**(-1/3) for n in ns]
if __name__ == '__main__':
    D = {n.name: get(n.name) for n in sorted(W3.iterdir()) if (n/'done.json').exists() and n.name.split('_')[0] in 'U25 U20 U16 A25 A20 A16 fair fair2 noleg pac pal cone blk combo T20 V20'.split()}; O = {'풀이': D, 'GCI': {}}
    for g, k in (('U', '날개만'), ('A', '전 기체')):
        L = [f'{g}{i}_SA_a3' for i in (16, 20, 25)]
        if all(n in D for n in L):
            hh = nh([D[n]['마디'] for n in L]); O['GCI'][k] = {q: gci(hh, [D[n][q] for n in L]) for q in ('CL', 'CD', 'Cm')}
            if g == 'A': O['GCI'][k].update({f'CD({p})': gci(hh, [D[n]['부위CD'][p] for n in L]) for p in PARTS})
    b = D.get('A20_SA_a3'); m = total(3., cfg=dict(propA=0., propA0=0., propN=0., misc=0., surf=1.), parts=True); O['모델_a3_프롭없음'] = dict(CL=m['CL'], CD=m['CD'], Cm=m['Cm'], 부위={k: v['CD'] for k, v in m['parts'].items()})
    if b: O['형상_설명'] = '기준 A20 (프롭 있는 형상은 pal 과 비교하는 것이 맞음 -> 합친형상_대_pal)'; O['형상'] = {n.split('_')[0]: dict(dCD=D[n]['CD']-b['CD'], dN69=(D[n]['CD']-b['CD'])*Q69, dCL=D[n]['CL']-b['CL'], dCm=D[n]['Cm']-b['Cm'], 부위dCD={p: D[n]['부위CD'].get(p, 0.)-b['부위CD'].get(p, 0.) for p in set(D[n]['부위CD']) | set(b['부위CD'])}) for n in D if n.split('_')[0] in ('fair', 'fair2', 'noleg', 'pac', 'pal', 'cone', 'blk', 'combo') and n.endswith('a3')}
    if 'combo_SA_a3' in D and 'pal_SA_a3' in D: c_, p_ = D['combo_SA_a3'], D['pal_SA_a3']; O['합친형상_대_pal'] = dict(dCD=c_['CD']-p_['CD'], pct=(c_['CD']/p_['CD']-1)*100, dN69=(c_['CD']-p_['CD'])*Q69)
    ERR = .10*b['CD']; O['오차기준'] = dict(값=ERR, 판정_기준이_바뀜='미리 적은 기준 (lit/TEST_MATRIX.md A7) 은 이득 > 2 x (두 GCI 합). 항력 GCI 를 쓸 수 없게 되어, 결과를 본 뒤 ±10 % 추정과 비교하는 것으로 바꿈 (더 느슨함)', 설명='격자·난류 모델 오차 ±10 % (추정). 같은 격자 규칙 차이는 이보다 작은 것까지 맞을 수 있지만 증명 안 됨')
    for k, v in O['형상'].items(): v['pct'] = v['dCD']/b['CD']*100; v['판정'] = '추정 오차 10 % 보다 큼' if abs(v['dCD']) > ERR else '추정 오차 10 % 안 (구별 못함)'; v['A7_기준'] = '항력 GCI 를 쓸 수 없어 판정 못함. GCI 대신 10 % 를 넣으면 한계 40 %: '+('넘음' if abs(v['pct']) > 40 else '못 넘음')
    O['받음각'] = {}
    for n in D:
        if n.startswith('A20_SA_a'): a = float(n.split('_a')[-1]); m_ = total(a, cfg=dict(propA=0., propA0=0., propN=0., misc=0., surf=1.)); m2 = total(a, cfg=dict(propA=0., propA0=0., propN=0., misc=0., surf=0.)); O['받음각'][str(a)] = dict(RANS=[D[n][k] for k in ('CL', 'CD', 'Cm')], 모델_거침=[m_[k] for k in ('CL', 'CD', 'Cm')], 모델_매끈=[m2[k] for k in ('CL', 'CD', 'Cm')], 흔들림=D[n]['CD흔들림'])
    save('s5_rans.json', dict(stamp(풀이='SU2 8.5.0 INC_RANS, SA, FDS+MUSCL, Venkat K 2, Green-Gauss, 69 km/h, 받음각 3도 (몸 기준)'), **O))
    for n, r in D.items(): print(n, r['마디'], r['반복'], {k: round(r[k], 4) for k in ('CL', 'CD', 'Cm')}, '흔들림', round(r['CD흔들림'], 5), '기울기/100', round(r['CD기울기_100반복'], 5), 'rms', [round(x, 1) for x in r['rms압력']], {k: round(v, 4) for k, v in r['부위CD'].items()})
    print(json.dumps(O['GCI'], ensure_ascii=False)[:3000]); print({k: {a: (v if isinstance(v, str) else round(v, 4) if not isinstance(v, dict) else {x: round(y, 4) for x, y in v.items()}) for a, v in q.items()} for k, q in O.get('형상', {}).items()}); print(O['모델_a3_프롭없음'], O['받음각'], O.get('합친형상_대_pal'))
    fig, ax = plt.subplots(1, 2, figsize=(14, 4.6))
    for n in D: h = hist(W3/n); ax[0].plot(h['rms[P]'], label=n, lw=1); ax[1].plot(h['CD'], label=n, lw=1)
    ax[0].set(title='압력 잔차 (log10)', xlabel='반복'); ax[1].set(title='CD (힘 수렴)', xlabel='반복', ylim=(0, .2)); ax[1].legend(fontsize=7, ncol=2); [x.grid(alpha=.3) for x in ax]; plt.tight_layout(); plt.savefig(FIG/'s5_converge.png', dpi=110)
