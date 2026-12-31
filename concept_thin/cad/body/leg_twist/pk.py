"""노트북에서 묶음 검사: 줄 끝 (판 3_, 8_), 벽 두께. python leg_twist/pk.py"""
import glob, subprocess, sys
for a in (['line_ends.py', *sorted(glob.glob('3mf/3_*.3mf')+glob.glob('3mf/8_*.3mf')+glob.glob('3mf/12_*.3mf'))], ['walls.py']): print('==', a[0], subprocess.run([sys.executable, *a]).returncode, flush=True)
