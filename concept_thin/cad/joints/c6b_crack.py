"""C6 의 풀이 끊어져 나가게 하며 되풀이. python c6b_crack.py 이름 h MPa 되풀이수 [c6b_fe.py 인자 ...]
한 칸이 MPa 를 넘으면 그 풀 칸을 없앰 (누름도 못 넘김 = 불리하게). 더 없어질 칸이 없거나 횟수가 차면 멈춤. 마지막 줄의 PLA 안전율이 답."""
import sys, subprocess, pathlib, numpy as np
nm, h, sc, n = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]); last = -1; dead = []
for i in range(n):
    r = subprocess.run([sys.executable, 'c6b_fe.py', h, *sys.argv[5:], *dead, f'kill={sc}', f'nm={nm}{i}'], stdout=sys.stdout, stderr=sys.stderr, creationflags=0x08000000).returncode; f = pathlib.Path(f'out/c6b_{nm}{i}_dead.npy'); k = len(np.load(f)) if f.exists() and not r else -1; print('==', nm, i, 'exit', r, '없앤 칸', k, flush=True); dead = [f'dead={f.as_posix()}']
    if r or k == last: break
    last = k
