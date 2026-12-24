"""S7 를 처음부터 다시: python study_s7/run.py <fea_body 가 남긴 var_*.pkl> (FEA_WORK 필요, 새 풀이 없음). 이어서 약 15분."""
import subprocess, sys, pathlib; H = pathlib.Path(__file__).resolve().parent; pk = sys.argv[1]; var = pathlib.Path(pk).stem[4:]
for a in (['beam_table.py'], ['pins.py'], ['superpos.py', pk], ['basis.py', pk, '3', '--var='+var], ['s7.py']): print(a, flush=True); subprocess.run([sys.executable, str(H/a[0]), *a[1:]], check=True, cwd=H.parent)
