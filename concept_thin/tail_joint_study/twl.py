"""착지 때 옆판 두 장이 서로 거꾸로 비틀리는 짝힘 (C45 가 받음, N·m). 기준 자리 = 안쪽 스파 (207, z 73). python ../runjob.py 14 twist_land.py -> out/twist_land.json
단단한 몸 + 다리 풀이 (axleg.fall) 의 시간마다 오른쪽 반의 균형: 발 힘 + 무게의 관성 + 가로관이 가운데 (y 0) 로 넘기는 힘. 가로관은 안장 볼트 y ±41 에 얹힌 보 (한쪽 발만 닿으면 반대쪽 옆판을 거꾸로 누름).
뿌리 핀이 위아래 힘을 나눠 갖는 몫 a 는 모름 -> 0, .3 둘 다. 비틀림 진동수도 모름 -> 8, 12, 20 Hz 와 안 흔들림 (0), 감쇠 3 %. 가로관을 도는 비틀림은 발 쪽 옆판이 다 받는다고 봄 (나쁜 쪽)."""
import sys, pathlib, json, datetime, numpy as np; HERE = pathlib.Path(r'C:/Users/a3162/vtol_cad/layout/concept_thin/cad/joints'); sys.path.insert(0, str(HERE.parents[1])); import os; os.chdir(HERE.parents[1])
import layout as X, hoop, glass, axleg
p = json.load(open('layout.json', encoding='utf8'))['inputs']; I = json.load(open('layout.json', encoding='utf8'))['items'] if 'items' in json.load(open('layout.json', encoding='utf8')) else X.items(p); pt, tg = X.points(p, I); q = p['hoop']; S = .041; P0 = np.array([.207, 0., .073]); out = []
mid = np.abs(pt[:, 2]) < 1e-9; pt = np.r_[pt[~mid], pt[mid]*[.5, 1, 1, 1]+[0, 0, .0315, 0], pt[mid]*[.5, 1, 1, 1]-[0, 0, .0315, 0]]      # 가운데 무게는 옆판 두 장에 반씩
for v in (1.,):
    for mub, fpk in (((.05, .8), (.15, 1.2))):
        cs = hoop.grid(v, X_T := [(a, b) for a in (0., 3., -3.) for b in (0., 3.)]); o = axleg.fall(q, pt, cs, T=.16, fpk=fpk, mub=mub); M, F = glass.cut(o, pt[:, 2] > 0, (0, 2), P0)      # 발 차례 앞오른, 앞왼, 뒤오른, 뒤왼
        T = M[:, :, 1].copy(); Fz = F[:, :, 2].copy()
        for i in (0, 1):
            f = q['foot'][i][1]/1e3; V = (o['F'][:, :, 2*i]-o['F'][:, :, 2*i+1])*(f-S)/(2*S); rx, rz = q['bar_x'][i]/1e3-P0[0], q['bar_z'][i]/1e3-P0[2]; T += rz*V[:, :, 0]-rx*V[:, :, 2]; Fz += V[:, :, 2]
        for a in (0., .3):
            t = T+(.286-P0[0])*a*Fz      # 핀이 되받는 힘 = -a Fz, x 286
            for fr in (0, 8, 10, 12, 15, 20):
                s = np.abs(glass.sdof(t, fr, o['dt']) if fr else t); j = int(s.max(0).argmax()); c = cs[j]; k = int(s[:, j].argmax()); out.append(dict(v=v, mub=mub, fpk=fpk, pin=a, Hz=fr, Nm=round(float(s.max()), 1), case={n: c[n] for n in ('pitch', 'roll', 'mu', 'vx', 'vy')}, t_ms=round(k*o['dt']*1e3), foot_z=[round(float(u)) for u in o['F'][k, j, :, 2]], level=round(float(s[:, [i for i, c in enumerate(cs) if c['roll'] == 0 and c['mu'] == 0]].max()), 1))); print(out[-1], flush=True)
pathlib.Path(r'C:/Users/a3162/vtol_cad/layout/tj/twist729.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), mass=round(float(pt[:, 0].sum()), 3), rows=out), ensure_ascii=False, indent=1), encoding='utf8')
