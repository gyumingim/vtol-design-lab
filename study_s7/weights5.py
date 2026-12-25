"""S7 추가 5: 지금 무게 (날개 4·5 새 조종면 합침) 와 배터리 6000 mAh 경우의 geom.pkl. python study_s7/weights5.py <얼린 FEA_WORK> <나갈 폴더 접두어> -> <접두어>A, <접두어>B"""
import sys, json, pickle, subprocess, pathlib, shutil, re
g = lambda r: json.loads(subprocess.run(['git', 'show', r+':results_2m/cg_2m.json'], capture_output=True, check=True).stdout)['items']
SURF = re.compile('힌지|꼬리 서보 KST|에일러론|날개 [45] ×2|V 꼬리 고정판|러더베이터|멈춤 끈|서보 뚜껑|몸통 4')      # 조종면 가지에서 가져올 줄
A = [i for i in g('HEAD') if not SURF.search(i['n'])]+[i for i in g('origin/wip/surfaces') if SURF.search(i['n'])]; B = [dict(i) for i in A]
for i in B:
    if '배터리 6S' in i['n']: assert i['m'] == 710; i['m'] = 809.
    if '무게추' in i['n']: assert i['m'] == 150; i['m'] = 80.
for k, it in (('A', A), ('B', B)):
    G = pickle.load(open(pathlib.Path(sys.argv[1])/'geom.pkl', 'rb')); G['meta']['items'] = it; d = pathlib.Path(sys.argv[2]+k); d.mkdir(exist_ok=True); pickle.dump(G, open(d/'geom.pkl', 'wb')); m = sum(i['m'] for i in it); print(k, round(m, 1), 'g, CG', round(sum(i['m']*i['x'] for i in it)/m, 1))
    for f in ('legs.pkl', 'global.pkl'): shutil.copy(pathlib.Path(sys.argv[1])/f, d)
