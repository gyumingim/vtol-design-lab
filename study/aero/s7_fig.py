"""옆바람·뒤바람: 기체 RANS 점과 계수표 모델 비교 그림 -> fig/s7_side.png"""
from aero_model import *; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'Malgun Gothic', 'axes.unicode_minus': False}); J = json.loads((RES/'s7_side90.json').read_text(encoding='utf8'))['점']; c = dict(propA=0., propA0=0., propN=0., propCN=0., misc=0.); ps = np.arange(0, 181, 5.); at = lambda p, **k: total(*((0., p) if p <= 90 else (180., 180.-p)), 32/3.6, cfg=dict(c, **k)); M = [at(p) for p in ps]; O = [at(p, tail3d=0, side=0.) for p in ps]; import aero_model_r4 as m4; N4 = [m4.total(*((0., p) if p <= 90 else (180., 180.-p)), 32/3.6, cfg=c) for p in ps]
F, A = plt.subplots(1, 3, figsize=(13, 3.8))
for a, k, t in zip(A, ('Cn', 'Cm', 'CY'), ('요 Cn', '피치 Cm', '옆힘 CY')):
    a.plot(ps, [m[k] for m in M], 'k-', label='3판 모델'); a.plot(ps, [m[k] for m in O], ':', c='.5', label='옛 꼬리 식')
    a.plot(ps, [m[k] for m in N4], '--', c='C2', label='4판 후보 (안 씀)')
    for n, o in J.items():
        if k in o: b = o['psi'] in (25, 45); a.errorbar(o['psi'], o[k], o[k+'_반폭'], fmt='s' if b else 'o', c='C3' if b else 'C0', ms=6, capsize=3)
    a.set_title(t); a.set_xlabel('바람 방향 psi (0 앞, 90 옆, 180 뒤)'); a.grid(alpha=.3)
A[0].plot([], [], 'o', c='C0', label='RANS (3판 맞춤에 씀)'); A[0].plot([], [], 's', c='C3', label='RANS 25·45도 (3판 뒤에 돌림)'); A[0].legend(fontsize=8); F.tight_layout(); F.savefig(HERE/'fig/s7_side.png', dpi=130)
