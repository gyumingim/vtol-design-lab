l=open('lib.py',encoding='utf8').read()
l=l.replace("def Bm(p,h):","""ORTHO={}
def Dti(et=.2,g=.08,ntt=.4,nlt=.3):      # E_long = 1 along axis 2
    S=np.zeros((6,6)); S[0,0]=S[1,1]=1/et; S[2,2]=1; S[0,1]=S[1,0]=-ntt/et; S[0,2]=S[2,0]=S[1,2]=S[2,1]=-nlt; S[3,3]=2*(1+ntt)/et; S[4,4]=S[5,5]=1/g; return np.linalg.inv(S)
def Bm(p,h):""",1)
l=l.replace("def Ke(h): g=3**-.5; D=Dm();","def Ke(h,D): g=3**-.5;")
l=l.replace("u,s.ty=np.unique(s.dim.round(6),axis=0,return_inverse=True); s.ty=s.ty.ravel(); s.ks=[Ke(h) for h in u]; s.B0=[Dm()@Bm((0,0,0),h) for h in u]","og=np.where(np.isin(s.g,list(ORTHO)),s.g,0); u,s.ty=np.unique(np.c_[s.dim.round(6),og],axis=0,return_inverse=True); s.ty=s.ty.ravel(); DD=[ORTHO.get(int(q[3]),Dm()) for q in u]; s.ks=[Ke(q[:3],d) for q,d in zip(u,DD)]; s.B0=[d@Bm((0,0,0),q[:3]) for q,d in zip(u,DD)]")
open('lib.py','w',encoding='utf8').write(l)
for f in('c45.py','c3.py'):
    c=open(f,encoding='utf8').read(); c=c.replace("m=Model(L,G,Em)","ORTHO.update({} if 'iso' in kv else {2:Dti(float(kv.get('et','.2')),float(kv.get('gl','.08')))}); m=Model(L,G,Em)",1); open(f,'w',encoding='utf8').write(c)
