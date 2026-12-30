import subprocess,sys,os
# name: HL YA YB PE gap Ls
C=dict(ti_uni=(34.4,28.2,34.4,114e3,0,1.2),st_uni=(34.4,28.2,34.4,205e3,0,1.2),ti_in=(34.4,28.1,29.3,114e3,0,1.2),st_in=(34.4,28.4,29.6,205e3,0,1.2),
 st_313=(50,31.2,32.4,205e3,0,1.2),st_335=(50,33.4,34.6,205e3,0,1.2),st_360=(50,35.9,37.1,205e3,0,1.2),ti_gap=(34.4,28.2,34.4,114e3,.025,1.2),st_gap=(34.4,28.2,34.4,205e3,.025,1.2),
 ti_uni75=(34.4,28.2,34.4,114e3,0,.75),st_uni75=(34.4,28.2,34.4,205e3,0,.75),st_33575=(50,33.4,34.6,205e3,0,.75))
done=set()
for a in sys.argv[1:]:
    h,ya,yb,e,g,l=C[a]; E=dict(os.environ,HL=str(h),YA=str(ya),YB=str(yb),PE=str(e),GCF=str(g))
    q=lambda x: subprocess.run([sys.executable,'-X','utf8','tk.py','base',str(l)]+x,env=E,creationflags=0x08000000,stdout=subprocess.PIPE,stderr=subprocess.STDOUT).stdout.decode('utf8','replace')
    if (h,l) not in done: print(q(['mesh'])[-400:]); done.add((h,l))
    print('--- CASE',a,C[a]); print(q([])[-2600:],flush=True)
