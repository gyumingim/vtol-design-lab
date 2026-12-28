"""gcode in 3mf -> deposited volume per 0.25x0.25x0.2 voxel, in STL (print) frame. python vox.py plate part [part..]"""
import sys,re,zipfile,io,numpy as np,trimesh,time
J='C:/Users/a3162/Documents/GitHub/vtol-design-lab-thin/concept_thin/cad/joints'
if len(sys.argv)>4 and sys.argv[1]=='-W': J=sys.argv[2]; del sys.argv[1:3]
pl,parts=sys.argv[1],sys.argv[2:]; z=zipfile.ZipFile(f'{J}/3mf/{pl}.3mf'); D='C:/Users/a3162/AppData/Local/Temp/claude/s/813396098561/scratchpad/audit_joints/vox/'
idn={int(a):b for a,b in re.findall(r'identify_id="(\d+)" name="([^"]+)"',z.read('Metadata/slice_info.config').decode())}; seen=set(); 
for a in sorted(idn): 
    if idn[a] in seen: idn[a]=idn[a]+'#dup'
    seen.add(idn[a])
print(idn); t0=time.time(); solo=list(idn.values())[0] if len(idn)==1 else None
S={p:[] for p in parts}; x=y=zz=0.; feat='';ob=None;w=.45;ot={}
A=np.pi/4*1.75**2; W={}
num=re.compile(r'([XYIJE])(-?[\d.]+)')
for l in io.TextIOWrapper(z.open('Metadata/plate_1.gcode'),'utf8',errors='replace'):
    if l[0]==';':
        if l.startswith('; FEATURE:'): feat=l[10:].strip()
        elif l.startswith('; Z_HEIGHT:'): zz=float(l.split(':')[1])
        elif l.startswith('; LINE_WIDTH:'): w=float(l.split(':')[1])
        elif l.startswith('; start printing object'): ob=idn.get(int(l.rsplit(':',1)[1]))
        elif l.startswith('; stop printing object'): ob=None
        continue
    if l[:3] in('G1 ','G0 ','G2 ','G3 '):
        d={k:float(v) for k,v in num.findall(l.split(';')[0])}; a,b=d.get('X',x),d.get('Y',y); e=d.get('E',0.); o=solo or ob
        if e>0 and (a,b)!=(x,y) and o in S and feat not in('Brim','Custom','Skirt'):
            if l[1] in '23':
                i,j=d.get('I',0.),d.get('J',0.); cx,cy=x+i,y+j; r=np.hypot(i,j); t0_,t1=np.arctan2(y-cy,x-cx),np.arctan2(b-cy,a-cx); dt=(t0_-t1)%(2*np.pi) if l[1]=='2' else (t1-t0_)%(2*np.pi); n=max(2,int(dt*r/.4)+1); t=t0_+(-1 if l[1]=='2' else 1)*np.linspace(0,dt,n+1); px,py=cx+r*np.cos(t),cy+r*np.sin(t); L=np.hypot(np.diff(px),np.diff(py)); s=L.sum()
                for k in range(n): S[o].append((px[k],py[k],px[k+1],py[k+1],zz,e*A*L[k]/s,w,feat=='Outer wall' or feat=='Overhang wall' or feat=='Floating vertical shell',feat.startswith('Bridge')))
            else: S[o].append((x,y,a,b,zz,e*A,w,feat=='Outer wall' or feat=='Overhang wall' or feat=='Floating vertical shell',feat.startswith('Bridge')))
        x,y=a,b
for p in parts:
    q=np.array(S[p],float); print(p,'segs',len(q),'g',round(q[:,5].sum()*1.26e-3,2),flush=True); m=trimesh.load(f'{J}/stl/{p}.stl'); lo,hi=m.bounds
    best=None; zs=np.unique(q[:,4]); offs={0:[],1:[]}
    for zq in zs[np.linspace(5,len(zs)-5,25).astype(int)]:
        k=(q[:,4]==zq)&(q[:,7]>0); 
        if not k.any(): continue
        P=np.vstack([q[k][:,:2],q[k][:,2:4]]); sec=m.section(plane_origin=[0,0,zq-.1],plane_normal=[0,0,1])
        if sec is None: continue
        V=sec.vertices[:,:2]
        for r in(0,1):
            v=np.c_[-V[:,1],V[:,0]] if r else V; dS=np.ptp(v,axis=0)-np.ptp(P,axis=0)-.5
            offs[r].append((np.abs(dS).max(),*((P.min(0)+P.max(0)-v.min(0)-v.max(0))/2)))
    r=min((0,1),key=lambda r:np.median([o[0] for o in offs[r]])); o=np.array(offs[r]); g=o[o[:,0]<.35]; c=np.median(g[:,1:],0); print('  rot',r,'offset',c.round(3),'spread',np.ptp(g[:,1:],axis=0).round(3),'match layers',len(g),'/',len(o),'median size diff',round(np.median(o[:,0]),3))
    def un(a): a=a-c; return np.c_[a[:,1],-a[:,0]] if r else a
    import pickle; pk=pickle.load(open(f'{J}/out/{p}.pkl','rb')); R,off=np.array(pk['R']),np.array(pk['off']); sg=-1 if p.endswith('_L') else 1
    p0,p1=un(q[:,:2]),un(q[:,2:4]); yz=q[:,4]-.1; ta=lambda a:((np.c_[a,yz]-off)@R)*[1,sg,1]
    a0,a1=ta(p0),ta(p1); lay=a0[:,1]; p0,p1=a0[:,[0,2]],a1[:,[0,2]]; k=(np.minimum(p0,p1)<[302,98.5]).all(1)&(np.maximum(p0,p1)>[180,41.5]).all(1); q,p0,p1,lay=q[k],p0[k],p1[k],lay[k]; lo,hi=np.array([180,41.5,355.]),np.array([302,98.5,411.]); L=np.hypot(*(p1-p0).T); n=np.maximum(1,np.ceil(L/.12)).astype(int); H=np.array([.25,.25,.2]); O=lo; N=np.round((hi-O)/H).astype(int); F=np.zeros(N.prod(),np.float32)
    for a in range(0,len(q),20000):
        s=slice(a,a+20000); nn=n[s]; ii=np.repeat(np.arange(len(nn)),nn); t=(np.concatenate([np.arange(k) for k in nn])+.5)/nn[ii]; X=p0[s][ii]+(p1[s]-p0[s])[ii]*t[:,None]; dr=(p1[s]-p0[s])/np.maximum(L[s],1e-9)[:,None]; nx=np.c_[-dr[:,1],dr[:,0]][ii]; ww=q[s,6][ii]; vol=(q[s,5]/nn)[ii]; K=np.clip(np.floor((lay[s][ii]-355.)/.2+1e-6).astype(int),0,N[2]-1)
        for f in(-.4,-.2,0,.2,.4): 
            Y=X+nx*(f*ww)[:,None]; I=np.floor((Y-O[:2])/.25).astype(int); ok=((I>=0)&(I<N[:2])).all(1); F+=np.bincount(np.ravel_multi_index((I[ok,0],I[ok,1],K[ok]),N),vol[ok]/5,minlength=len(F)).astype(np.float32)
    F=F.reshape(N)/np.prod(H); print('  vox max',F.max().round(2),'mean of solid',round(float(F[F>.3].mean()),3),'g',round(float(F.sum()*np.prod(H)*1.26e-3),2),'mesh g if solid',round(m.volume*1.26e-3,1),'watertight',m.is_watertight,'bodies',m.body_count,'extents',m.extents.round(1),round(time.time()-t0),'s',flush=True)
    np.savez_compressed(D+p+'_air.npz',F=np.clip(F*200,0,65535).astype(np.uint16),O=O,H=H)
    # 3mf mesh vs STL
    ns='{http://schemas.microsoft.com/3dmanufacturing/core/2015/02}'
