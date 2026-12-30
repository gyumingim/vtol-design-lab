"""Run a heavy CAD job with a hard memory cap, one core, idle priority.
python runjob.py CORE script.py [args]     (env GB sets the cap: default 1.6, at most 2.8)
One job at a time over all agents until 2027-01-01 (CARLA test on this PC; solves go to the laptop; put (0,1) back after it); waits until 9.2 GB + cap of commit is free,
and a second job starts at least 60 s after the first, so the first has taken its memory. The cap covers child processes too."""
import sys,os,time,ctypes as C,subprocess,msvcrt,tempfile
from ctypes import wintypes as W
for v in('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'): os.environ[v]='1'   # one core: more threads only fight
k=C.WinDLL('kernel32',use_last_error=True)
class MS(C.Structure): _fields_=[('l',W.DWORD),('load',W.DWORD)]+[(n,C.c_ulonglong) for n in('tp','ap','tc','ac','tv','av','ax')]
def free():
    m=MS(); m.l=C.sizeof(m); k.GlobalMemoryStatusEx(C.byref(m)); return m.ac/2**30
class B(C.Structure): _fields_=[('pt',C.c_longlong),('jt',C.c_longlong),('fl',W.DWORD),('mn',C.c_size_t),('mx',C.c_size_t),('ap',W.DWORD),('af',C.c_size_t),('pc',W.DWORD),('sc',W.DWORD)]
class X(C.Structure): _fields_=[('b',B),('io',C.c_ulonglong*6),('pm',C.c_size_t),('jm',C.c_size_t),('pp',C.c_size_t),('pj',C.c_size_t)]
def slot(cap):
    d=os.path.join(os.environ['LOCALAPPDATA'],'vtol_cad_slots'); os.makedirs(d,exist_ok=True); t=0
    while 1:
        for i in(0,):
            f=open(os.path.join(d,f'{i}.lock'),'a+'); f.seek(0)
            try: msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
            except OSError: f.close(); continue
            o=os.path.join(d,f'{1-i}.start'); young=os.path.exists(o) and time.time()-os.path.getmtime(o)<60
            if free()>=9.2+cap and not young: open(os.path.join(d,f'{i}.start'),'w').write(str(os.getpid())); return f
            f.seek(0); msvcrt.locking(f.fileno(),msvcrt.LK_UNLCK,1); f.close(); break
        if t%60==0: print(f'runjob: waiting, commit free {free():.1f} GB',flush=True)
        time.sleep(5); t+=5
if __name__=='__main__':
    core=int(sys.argv[1]); assert core in(13,14,15)
    cap=min(float(os.environ.get('GB',1.6)),2.8); f=slot(cap)
    k.CreateJobObjectW.restype=W.HANDLE; k.GetCurrentProcess.restype=W.HANDLE
    k.SetInformationJobObject.argtypes=[W.HANDLE,C.c_int,C.c_void_p,W.DWORD]; k.AssignProcessToJobObject.argtypes=[W.HANDLE]*2
    k.QueryInformationJobObject.argtypes=[W.HANDLE,C.c_int,C.c_void_p,W.DWORD,C.c_void_p]
    j=k.CreateJobObjectW(None,None); x=X(); x.b.fl=0x10|0x20|0x200|0x2000; x.b.af=1<<core; x.b.pc=0x40; x.jm=int(cap*2**30)
    assert k.SetInformationJobObject(j,9,C.byref(x),C.sizeof(x)),C.get_last_error()
    assert k.AssignProcessToJobObject(j,k.GetCurrentProcess()),C.get_last_error()
    r=subprocess.run([sys.executable]+sys.argv[2:],stdout=sys.stdout,stderr=sys.stderr,creationflags=0x08000000).returncode
    k.QueryInformationJobObject(j,9,C.byref(x),C.sizeof(x),None)
    print(f'runjob: exit {r}, peak {x.pj/2**30:.2f} of {cap} GB',flush=True); os._exit(r&255)
