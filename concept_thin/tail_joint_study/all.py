import subprocess,sys
x=['mesh'] if sys.argv[1]=='mesh' else []
for a in sys.argv[1+len(x):]:
    c,l=a.split(':'); r=subprocess.run([sys.executable,'-X','utf8','tj.py',c,l]+x,creationflags=0x08000000,stdout=subprocess.PIPE,stderr=subprocess.STDOUT); print(r.stdout.decode('utf8','replace')[-9000:]); print('---',a,'exit',r.returncode,flush=True)
