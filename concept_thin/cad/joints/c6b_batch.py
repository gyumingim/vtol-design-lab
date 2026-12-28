"""c6b_fe.py 를 여러 조건으로 차례로 (노트북). python c6b_batch.py 조건+조건 ..."""
import sys, subprocess
for a in sys.argv[1:]: print('==', a, flush=True); print('==', a, 'exit', subprocess.run([sys.executable, 'c6b_fe.py', *a.split('+')], stdout=sys.stdout, stderr=sys.stderr, creationflags=0x08000000).returncode, flush=True)
