"""여러 단계를 한 번에. python run_all.py nose "body B1 B2" mounts "check static" ..."""
import sys, subprocess
for a in sys.argv[1:]:
    w = a.replace('+', ' ').split(); print('==', a, flush=True); r = subprocess.run([sys.executable, w[0]+'.py', *w[1:]]).returncode
    if r: print('실패', a, r); sys.exit(r)
