"""2단계 가: 단면 풀이 (XFOIL, NeuralFoil) ↔ UIUC 풍동 (SD7062 = 우리 날개꼴, 매끈 / 지그재그 띠). results/s2_foil.json, fig/s2_foil.png
출처: UIUC LSAT Vol 3 (Lyon 외 1998), https://m-selig.ae.illinois.edu/pd.html , SD7062B.DRG / SD7062BT.DRG (표 값 그대로, 그림에서 읽은 것 아님)"""
from aerolib import *; import aerosandbox as asb, concurrent.futures as cf, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'Malgun Gothic'; plt.rcParams['axes.unicode_minus'] = False
af = asb.Airfoil(name='sd', coordinates=FOIL); D = {True: polar_exp(True), False: polar_exp(False)}; RE = (100000, 200000, 300000, 400000); al = np.arange(-5, 16.1, .5)
def one(k):
    cl, Re, m = k
    if m == 'nf': r = af.get_aero_from_neuralfoil(alpha=al, Re=Re, model_size='xlarge', **({} if cl else dict(xtr_upper=.02, xtr_lower=.05))); return k, np.c_[al, r['CL'], r['CD'], r['CM']]
    return k, xfoil(FOIL, Re, al, ncrit=m, xtr=None if cl else (.02, .05))[:, :4]
K = [(cl, Re, m) for cl in (True, False) for Re in RE for m in (('nf', 9, 5) if cl else ('nf', 9))]
with cf.ThreadPoolExecutor(3) as ex: P = dict(ex.map(one, K))
rows = []
for (cl, Re, m), Q in P.items():
    E = D[cl][Re]; E = E[(E[:, 0] >= Q[0, 0]) & (E[:, 0] <= Q[-1, 0])]; lin = (E[:, 0] > -4) & (E[:, 0] < 8); cL, cD = np.interp(E[:, 0], Q[:, 0], Q[:, 1]), np.interp(E[:, 0], Q[:, 0], Q[:, 2])
    cdl = np.interp(E[lin, 1], Q[:, 1][:np.argmax(Q[:, 1])+1], Q[:, 2][:np.argmax(Q[:, 1])+1]); s = lambda a, c: np.polyfit(a, c, 1)[0]
    rows.append(dict(표면='매끈' if cl else '띠 (거침)', Re=Re, 풀이={'nf': 'NeuralFoil'}.get(m, f'XFOIL N{m}'), 점수=len(Q), CLmax실험=float(D[cl][Re][:, 1].max()), CLmax계산=float(Q[:, 1].max()), CL평균차=float((cL-E[:, 1])[lin].mean()), CLrms=float(np.sqrt(((cL-E[:, 1])[lin]**2).mean())),
        CD평균차_pct=float(((cdl/E[lin, 2])-1).mean()*100), CDrms_pct=float(np.sqrt((((cdl/E[lin, 2])-1)**2).mean())*100), 기울기실험=float(s(E[lin, 0], E[lin, 1])), 기울기계산=float(s(E[lin, 0], cL[lin]))))
    print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in rows[-1].items()})
fig, ax = plt.subplots(2, 3, figsize=(14, 8)); C = {'nf': ('#2a78d6', '-'), 9: ('#eb6834', '--'), 5: ('#8a8a8a', ':')}
for j, Re in enumerate(RE[1:]):
    for i, cl in enumerate((True, False)):
        a = ax[i, j]; E = D[cl][Re]; a.plot(E[:, 2], E[:, 1], 'ko', ms=5, label='UIUC 풍동')
        for m in ('nf', 9, 5):
            if (cl, Re, m) in P: Q = P[(cl, Re, m)]; a.plot(Q[:, 2], Q[:, 1], C[m][1], color=C[m][0], label={'nf': 'NeuralFoil'}.get(m, f'XFOIL Ncrit {m}'))
        a.set(title=f"SD7062 Re {Re//1000}k {'매끈' if cl else '띠 (거친 면)'}", xlim=(0, .06), ylim=(-.3, 1.8), xlabel='항력계수 Cd', ylabel='양력계수 Cl'); a.grid(alpha=.3); a.legend(fontsize=8)
plt.tight_layout(); plt.savefig(FIG/'s2_foil.png', dpi=110)
save('s2_foil.json', dict(stamp(출처='UIUC LSAT Vol 3 SD7062B / SD7062BT 표'), rows=rows, polars={f"{'clean' if c else 'trip'}_{r}_{m}": q for (c, r, m), q in P.items()}))
