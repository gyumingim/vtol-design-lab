"""Round-3 figures (aero table rev 3, 0 vs 4 deg cant). python figs2.py -> fig/r3_*.png"""
import pin; from tests import *; import gzip, landing as LD, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True, 'grid.color': '#e6e6e6', 'lines.linewidth': 1.6, 'figure.dpi': 160}); B, O, GY = '#2b6cb0', '#c05621', '#718096'; CO = {'0도': B, '4도': O}; EN = {'0도': '0 deg (kept)', '4도': '4 deg outward'}
rd = lambda n: json.loads((H/f'results2/{n}.json').read_text(encoding='utf8'))
def sv(f, n, sha): f.text(.995, .003, f'computed, aero table {sha}, seeds 6,000,000+', ha='right', fontsize=5.5, color=GY); f.savefig(H/f'fig/{n}.png', bbox_inches='tight'); plt.close(f)
a, b, v = rd('T1'), rd('T2'), rd('T2v'); f = plt.figure(figsize=(8.4, 4.2))
for i, (R, ti) in enumerate(((a, 'steady wind, 58 = test limit'), (b, 'turbulent wind'))):
    x = f.add_subplot(1, 2, i+1, projection='polar'); x.set_theta_zero_location('N'); x.set_theta_direction(-1)
    for s in CO: q = R['결과'][s+', 요 계수 가운데, 짐 0' if i == 0 else s]['방향별']; k = list(q); w = [q[z]['버팀kmh'] for z in k]; x.plot(np.radians([int(z) for z in k+k[:1]]), w+w[:1], 'o-', ms=3, color=CO[s], label=EN[s])
    x.set_title(f'{ti}: highest wind held (km/h)\nheading fixed, angle = wind from', fontsize=8); x.tick_params(labelsize=7)
x.legend(frameon=False, fontsize=7, loc='lower right', bbox_to_anchor=(1.25, -.12)); sv(f, 'r3_wind', a['meta']['공력']['sha'])
f, ax = plt.subplots(1, 2, figsize=(7.6, 2.8), sharey=True); R = v['결과']; U = [18, 28, 36, 43, 55]; fr = lambda s: 100*eval(s) if '/' in s else 0
for s in CO:
    ax[0].plot(U, [fr(R[f'{s}, {u} km/h']['자리2m_기울기30_합격']) for u in U], 'o-' if s == '0도' else 's--', color=CO[s], label=EN[s]); z = b['결과'][s]['방향별']['90']['합격_잃음']; ax[1].plot([int(k) for k in z], [5*q[0] for q in z.values()], 'o-' if s == '0도' else 's--', color=CO[s], label=EN[s])
ax[0].set_title('nose into wind (n = 50)\npass = within 2 m, tilt < 30 deg', fontsize=8); ax[1].set_title('heading fixed, wind from the side (n = 20)\npass also needs heading and motor margin', fontsize=8); ax[0].set_ylabel('runs that pass (%)'); ax[0].set_ylim(-3, 104); ax[1].legend(frameon=False, fontsize=7); [x.set_xlabel('mean wind at 6 m (km/h)') for x in ax]; f.tight_layout(); sv(f, 'r3_heading', b['meta']['공력']['sha'])
rdc = lambda n: np.genfromtxt(gzip.open(H/f'results/{n}.csv.gz', 'rt'), delimiter=',', skip_header=1); D, D3 = rdc('landing_samples'), rdc('landing_samples_rough'); D3 = D3[D3[:, LD.ix['foot_peak_N']] > 0]; f, ax = plt.subplots(1, 4, figsize=(9.6, 2.7))
for x, c, n in zip(ax, ('v_down', 'v_side', 'tilt_deg', 'foot_peak_N'), ('sink speed at touchdown (m/s)', 'side speed at touchdown (m/s)', 'tilt to ground (deg)', 'peak force on one foot (N)')):
    for d, k, l in ((D, B, 'nominal sensors (6000)'), (D3, O, '3x velocity bias (1817 of 2000 landed)')): v = np.sort(d[:, LD.ix[c]]); x.plot(v, 100*(1-np.arange(len(v))/len(v)), color=k, label=l)
    x.set_yscale('log'); x.set_ylim(.02, 100); x.set_xlabel(n)
ax[0].axvline(1.4, color=GY, ls=':'); ax[0].set_ylabel('exceedance (%)'); ax[1].legend(frameon=False, fontsize=6, loc='upper right'); f.tight_layout(); sv(f, 'r3_landing', 'fad8ab204c')
print('ok')
