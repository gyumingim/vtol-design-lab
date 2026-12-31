"""착지 비틀림이 감쇠에 얼마나 달렸나 (c45_couple.py 의 풀이 그대로, 입력 30벌, 마찰 .4, 3.6 km/h). 48 N·m (= 확인 시험 53 / 1.1) 이 되는 감쇠와,
그 감쇠가 어느 떨림의 것인지 (두드리기로 잴 수 있는 낮은 떨림인지) 를 찾음. python ../runjob.py 14 c45_damp.py -> out/c45_damp.json. 계산만, 잰 것 없음"""
import json, time, numpy as np; from pathlib import Path; H = Path(__file__).resolve().parent; __file__ = str(H/'c45_couple.py')
s = (H/'c45_couple.py').read_text(encoding='utf8').replace('\r\n', '\n'); s = s[:s.index('xb, yb = ')]; a = "        if w[k] < 3: continue\n"; assert s.count(a) == 1; exec(s.replace(a, a+"        ze = ZF(w[k]/2/np.pi); FQ.append((round(w[k]/2/np.pi, 1), round(float(np.abs(out[0, k]*B_[k]/w[k]**2)), 4)))\n"))
sm = list(L.F.lhs(Q.R, 30)); O = {}; FQ = []
def run(zf, idx=range(30), mode='free'):
    global ZF; ZF = zf if callable(zf) else (lambda f: zf); v = [float(np.abs(solve(sm[i], mode)[0]).max()) for i in idx]; return v
top = list(np.argsort(run(.03))[::-1][:10]); print('top', [int(i) for i in top], flush=True)
O['감쇠 -> 가장 큰 비틀림 (30벌, 발 자유 / 땅에 붙음)'] = {z: (round(max(run(z)), 1), round(max(run(z, mode='held')), 1)) for z in (.005, .01, .015, .02, .025, .03, .04, .05)}; print(O, flush=True)
BD = ((0, 15), (15, 40), (40, 80), (80, 250), (250, 1e9)); O['그 떨림 띠만 1 %, 나머지 3 % (Hz)'] = {f'{lo:g}~{hi:g}': round(max(run(lambda f: .01 if lo <= f < hi else .03)), 1) for lo, hi in BD}; print(O, flush=True)
O['그 떨림 띠만 3 %, 나머지 1 %'] = {f'{lo:g}~{hi:g}': round(max(run(lambda f: .03 if lo <= f < hi else .01)), 1) for lo, hi in BD}
FQ = []; run(.03, [int(top[0])]); O['가장 센 벌의 떨림 Hz 와 C45 몫'] = FQ
FQ = []; run(.03, [int(top[1])]); O['둘째'] = FQ
MF = []
for md in ('free', 'held'):
    for i in range(30): FQ = []; run(.03, [i], md); t = sum(x[1] for x in FQ); b = max(FQ, key=lambda x: x[1]); lo = sum(x[1] for x in FQ if x[0] < 15); MF.append((md, i, b[0], round(b[1]/t, 2), round(lo/t, 3)))
O['입력마다 C45 를 가장 비트는 떨림 (Hz, 몫, 15 Hz 아래 떨림의 몫)'] = MF; O['그 Hz 범위 [자유, 붙음]'] = [[min(x[2] for x in MF if x[0] == m), max(x[2] for x in MF if x[0] == m)] for m in ('free', 'held')]; O['15 Hz 아래의 몫 최대'] = max(x[4] for x in MF)
Z = [.005, .01, .015, .02, .025, .03, .04, .05]; V = [O['감쇠 -> 가장 큰 비틀림 (30벌, 발 자유 / 땅에 붙음)'][z][0] for z in Z]; O['비틀림이 이 값이 되는 감쇠 %'] = {t: round(100*float(np.interp(-t, [-v for v in V], Z)), 2) for t in (53/1.1, 53, 60/1.1, 60)}
O['만든 시각'] = time.strftime('%F %T'); [print(k, v) for k, v in O.items()]; (H/'out/c45_damp.json').write_text(json.dumps(O, ensure_ascii=False, indent=1), encoding='utf8')
