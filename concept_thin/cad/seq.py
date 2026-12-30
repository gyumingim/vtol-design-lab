"""여러 스크립트를 한 자리 (slot) 에서 차례로 돌림. bash lap.sh layout seq.py "plate_fit.py,.5,oin=1" "../layout.py,--x" ...   쉼표가 빈칸"""
import os, subprocess, sys; os.environ['PYTHONPATH'] = r'C:\Users\a3162\vtol_cad\layout_pkgs'; os.environ['PYTHONUTF8'] = '1'
for a in sys.argv[1:]:
    print('##', a, flush=True); q = a.split(','); print('done', subprocess.run([sys.executable, *q], stdout=sys.stdout, stderr=sys.stderr, creationflags=0x08000000).returncode, flush=True)
