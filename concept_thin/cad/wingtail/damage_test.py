"""strength.py 가 망가진 부품을 잡는지: 사본에서 하나씩 망가뜨리고 돌림. 모두 실패해야 통과 -> out/damage_test.json. python damage_test.py"""
import json, os, pathlib, pickle, shutil, subprocess, sys, tempfile, datetime, numpy as np; HERE = pathlib.Path(__file__).resolve().parent; TOP = HERE.parents[1]
P = json.load(open(HERE/'params.json', encoding='utf8')); W = P['wing']; a, b = map(np.array, W['spar_axis'])
def widen(D, n, p, ax, r0, dr):      # 축 둘레 r0 의 구멍 벽만 dr 만큼 밖으로
    v, f = D['air'][n]; v = np.array(v, float); m = np.array([1., np.sign(v[:, 1].mean()), 1.]); p, ax = p*m, ax*m/np.linalg.norm(ax); q = v-p; s = (q@ax)[:, None]*ax; e = q-s; d = np.linalg.norm(e, axis=1); k = abs(d-r0) < .06; v[k] = (p+s+e*(1+dr/np.maximum(d, 1))[:, None])[k]; D['air'][n] = (v, f); return int(k.sum())
i = W['inner']; inn = (np.array([i['x'], 400., i['z']]), np.array([0., 1, 0]), 10.2); out = (a, b-a, 8.2)
CASES = {'그대로': None, 'W1_R 바깥 구멍 +1.5': ('W1_R', *out), 'W1_L 안쪽 구멍 +1.5': ('W1_L', *inn), 'W2_L 바깥 구멍 +1.5': ('W2_L', *out), 'params band411 1.85': ('band411', 1.85), 'params rim645 1': ('rims', dict(W['rims'], **{'645': 1}))}
R = {}
with tempfile.TemporaryDirectory() as t:
    T = pathlib.Path(t)/'concept_thin'; ig = shutil.ignore_patterns('*.3mf', '*.stl', '*.step', '*.png', '*.html', 'slice', '__pycache__', '*.log', 'body'); shutil.copytree(TOP, T, ignore=ig); shutil.copytree(TOP.parent/'results_2m', pathlib.Path(t)/'results_2m', ignore=ig); w = T/'cad/wingtail'; pk = (HERE/'out/air.pkl').read_bytes()
    for n, c in CASES.items():
        D = pickle.loads(pk); p = json.loads(json.dumps(P)); (w/'out/air.pkl').write_bytes(pk)
        if c and len(c) == 2: p['wing'][c[0]] = c[1]
        elif c: assert widen(D, *c, 1.5) > 20; (w/'out/air.pkl').write_bytes(pickle.dumps(D))
        (w/'params.json').write_text(json.dumps(p, ensure_ascii=False), encoding='utf8'); q = subprocess.run([sys.executable, 'strength.py'], cwd=w, capture_output=True, text=True, encoding='utf8', env=dict(os.environ, PYTHONUTF8='1')); why = q.stderr.strip().split('\n')[-1]; R[n] = dict(exit=q.returncode, why=why, ok=(q.returncode == 0) == (c is None) and (c is None or why.startswith('실패'))); print(n, R[n], flush=True)
(HERE/'out/damage_test.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), rows=R), ensure_ascii=False, indent=1), encoding='utf8'); sys.exit(not all(r['ok'] for r in R.values()))
