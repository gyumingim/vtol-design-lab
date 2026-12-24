"""SU2 8.5 실행 도움: 코어 제한 (논리 코어 0-5), FEA 가 돌면 2, 아니면 4 프로세스. 끝날 때까지 기다림. 메모리·디스크 확인."""
from aerolib import *
SU2 = DL/'su2_850/bin/SU2_CFD.exe'; MPI = r'C:\Program Files\Microsoft MPI\Bin\mpiexec.exe'
def fea_on():
    for p in psutil.process_iter(['cmdline', 'cpu_times']):
        try:
            c = ' '.join(p.info['cmdline'] or [])
            if 'fea_' in c and 'python' in c.lower(): return True
        except Exception: pass
    return False
def guard(need_gb):      # 자리가 날 때까지 기다림 (최대 2시간)
    import time
    for k in range(240):
        m = psutil.virtual_memory().available/2**30; d = shutil.disk_usage('C:/').free/2**30
        if m >= need_gb+6 and d >= 35: return
        if k % 10 == 0: print(f'기다림: 메모리 {m:.1f} GB (필요 {need_gb:.1f}+6), 디스크 {d:.0f} GB (35 이상)', flush=True)
        time.sleep(30)
    raise SystemExit('자원 부족')
def cfg_text(d): return '\n'.join(f'{k}= {v}' for k, v in d.items())+'\n'
def run(folder, cfg, need_gb=2, n=None, tmo=36000):
    folder = pathlib.Path(folder); guard(need_gb); n = n or (2 if fea_on() else 4); (folder/'c.cfg').write_text(cfg_text(cfg)); t = datetime.datetime.now()
    with open(folder/'log.txt', 'w') as f:
        e = dict(os.environ, OMP_NUM_THREADS='1'); p = subprocess.Popen(([MPI, '-n', str(n)] if n > 1 else [])+[str(SU2), 'c.cfg'], cwd=folder, stdout=f, stderr=subprocess.STDOUT, env=e, creationflags=NOWIN | 0x4000); (folder/'pid').write_text(str(p.pid)); rc = p.wait(timeout=tmo)
    return dict(rc=rc, n=n, 초=(datetime.datetime.now()-t).total_seconds())
def hist(folder):
    import csv
    L = list(csv.reader(open(pathlib.Path(folder)/'history.csv'))); h = [q.strip().strip('"') for q in L[0]]; R = np.array([[float(v) for v in r] for r in L[1:] if len(r) == len(h)]); return {k: R[:, i] for i, k in enumerate(h)}
def tail_stat(folder, keys=('CL', 'CD', 'CMy'), frac=.2):      # 마지막 20 % 평균과 흔들림
    h = hist(folder); n = max(5, int(len(h[list(h)[0]])*frac)); return {k: dict(mean=float(h[k][-n:].mean()), amp=float(np.ptp(h[k][-n:])/2), last=float(h[k][-1])) for k in keys if k in h}
