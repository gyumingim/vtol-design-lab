"""한 줄씩 차례로 돌리는 줄 (코어 4개를 넘지 않게). _work/q.txt 에 줄을 더하면 이어서 함. '#' = 끝낸 것."""
from aerolib import *; import time
Q = WORK/'q.txt'; idle = 0
while idle < 720:
    L = Q.read_text(encoding='utf8').splitlines() if Q.exists() else []; w = [i for i, l in enumerate(L) if l.strip() and not l.startswith('#')]
    if not w: idle += 1; time.sleep(10); continue
    idle = 0; l = L[w[0]]; t = time.time(); print(datetime.datetime.now().strftime('%H:%M'), l, flush=True); rc = subprocess.call([sys.executable, '-u']+l.split(), env=dict(os.environ, PYTHONUTF8='1'), creationflags=NOWIN)
    L = Q.read_text(encoding='utf8').splitlines(); L = L if l in L else L+[l]; L[L.index(l)] = f'# rc{rc} {time.time()-t:.0f}s {l}'; Q.write_text('\n'.join(L)+'\n', encoding='utf8')
