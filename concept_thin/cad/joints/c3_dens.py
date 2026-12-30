"""C3 조각의 G-code 를 읽어 칸마다 채워진 비율 -> out/c3d_<조각>.npz. python c3_dens.py 3mf/판.3mf C3O_R   (감사 담당의 gvc.py 를 옮겨 온 것: 읽는 식은 그대로, 경로만 바꿈)"""
import sys,re,zipfile,io,numpy as np,trimesh,pickle
z=zipfile.ZipFile(sys.argv[1]); part=sys.argv[2]; pk=pickle.load(open('out/'+part+'.pkl','rb')); R,off=np.array(pk['R'],float),np.array(pk['off'],float)
idn={int(a):b for a,b in re.findall(r'identify_id="(\d+)" name="([^"]+)"',z.read('Metadata/slice_info.config').decode())}; print(idn)
gn=[n for n in z.namelist() if n.endswith('.gcode')]; print(gn)
A=np.pi/4*1.75**2; num=re.compile(r'([XYIJE])(-?[\d.]+)'); S=[]; F={}; x=y=zz=0.; feat=''; ob=part; w=.45; fl=[]
for l in io.TextIOWrapper(z.open(gn[0]),'utf8',errors='replace'):
    if l[0]==';':
        if l.startswith('; FEATURE:'): feat=l[10:].strip()
        elif l.startswith('; Z_HEIGHT:'): zz=float(l.split(':')[1])
        elif l.startswith('; LINE_WIDTH:'): w=float(l.split(':')[1])
        elif l.startswith('; start printing object'): ob=idn.get(int(l.rsplit(':',1)[1]))
        elif l.startswith('; stop printing object'): ob=part
        continue
    if l[:3] in('G1 ','G0 ','G2 ','G3 '):
        d={k:float(v) for k,v in num.findall(l.split(';')[0])}; a,b=d.get('X',x),d.get('Y',y); e=d.get('E',0.)
        if e>0 and (a,b)!=(x,y) and ob==part and feat not in('Brim','Skirt','Custom'):
            F[feat]=F.get(feat,0)+e*A*1.24e-3
            if l[1] in '23':
                cx,cy=x+d.get('I',0.),y+d.get('J',0.); r=np.hypot(x-cx,y-cy); t0,t1=np.arctan2(y-cy,x-cx),np.arctan2(b-cy,a-cx); s=-1 if l[1]=='2' else 1; dt=(s*(t1-t0))%(2*np.pi); n=max(2,int(dt*r/.3)+1); t=t0+s*np.linspace(0,dt,n+1); P=np.c_[cx+r*np.cos(t),cy+r*np.sin(t)]
                S+=[(*P[k],*P[k+1],zz,e*A/n,w,feat=='Outer wall') for k in range(n)]
            else: S.append((x,y,a,b,zz,e*A,w,feat=='Outer wall'))
        x,y=a,b
S=np.array(S,float)
if 'O_' in part: S[:,:4]=np.c_[S[:,1],-S[:,0],S[:,3],-S[:,2]]
print(part,'grams',round(S[:,5].sum()*1.24e-3,2),{k:round(v,1) for k,v in F.items()},'layers',len(np.unique(S[:,4])))
m=trimesh.load('stl/'+part+'.stl'); print('watertight',m.is_watertight,'vol cm3',m.volume/1e3)
o=S[S[:,7]>0]; c=[]
for q in np.unique(o[:,4])[10:-10:12]:
    k=o[o[:,4]==q]; P=np.vstack([k[:,:2],k[:,2:4]]); s=m.section(plane_origin=[0,0,q-.1],plane_normal=[0,0,1]); V=s.vertices[:,:2]
    if abs(np.ptp(V,axis=0)-np.ptp(P,axis=0)-.45).max()<.3: c.append((P.min(0)+P.max(0)-V.min(0)-V.max(0))/2)
c=np.array(c); print('offset',np.median(c,0),'spread',np.ptp(c,0),len(c)); c=np.median(c,0)
T=lambda a,zv:(np.c_[a-c,zv]-off)@R
p0,p1=T(S[:,:2],S[:,4]-.1),T(S[:,2:4],S[:,4]-.1)      # aircraft
Y0,NY=(290.,325) if part[:2]=='C2' else (355.,180) if 'I_' in part else (391.,100); lo=np.array([152.,Y0,20.]); H=np.array([.25,.2,.25]); N=np.array([700,NY,300]); D=np.zeros(N.prod(),np.float32); sg=1 if part.endswith('R') else -1
p0[:,1]*=sg; p1[:,1]*=sg; print('y range',p0[:,1].min(),p0[:,1].max())
L=np.linalg.norm(p1-p0,axis=1); n=np.maximum(1,np.ceil(L/.1)).astype(int)
for a in range(0,len(S),20000):
    s=slice(a,a+20000); nn=n[s]; ii=np.repeat(np.arange(len(nn)),nn); t=(np.arange(nn.sum())-np.repeat(np.cumsum(nn)-nn,nn)+.5)/nn[ii]; d=(p1[s]-p0[s]); X=p0[s][ii]+d[ii]*t[:,None]; u=d/np.maximum(L[s],1e-9)[:,None]; nx=np.c_[-u[:,2],0*u[:,0],u[:,0]][ii]; v=(S[s,5]/nn)[ii]
    wd=np.minimum(S[s,6],S[s,5]/.2/np.maximum(L[s],.05)+.03)[ii]
    for f in(-.4,-.2,0,.2,.4):
        I=np.floor((X+nx*(f*wd)[:,None]-lo)/H+1e-6).astype(int); ok=((I>=0)&(I<N)).all(1); D+=np.bincount(np.ravel_multi_index(I[ok].T,N),v[ok]/5,minlength=len(D)).astype(np.float32)
D=D.reshape(N)/H.prod(); print('grams in grid',D.sum()*H.prod()*1.24e-3); np.savez_compressed('out/c3d_'+part+'.npz',D=np.clip(D*200,0,60000).astype(np.uint16),lo=lo,H=H)
