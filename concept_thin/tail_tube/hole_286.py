"""꼬리관 (Ø28/26 + Ø25.8/24) 에 y 방향 구멍: 반쪽 관 입체 풀이. 세로 휨 1, 가로 휨 1 씩"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl, sys
def solve(Ri,Ro,d,e,mat,L=44.,nr=4,NF=200,NS=34):
    nf,ns=NF,NS; ph=np.linspace(0,2*np.pi,nf+1)[:-1]+1e-9; rr_=np.linspace(Ri,Ro,nr+1); q_=1.13; g=np.r_[0,np.cumsum(q_**np.arange(ns))]; g/=g[-1]
    N=lambda i,j,k:(i*nf+j%nf)*(nr+1)+k; P=np.zeros(((ns+1)*nf*(nr+1),3)); ex=np.cos(ph); ey=np.sin(ph); H=np.pi/2; Lr=L
    for k,R in enumerate(rr_):
        hx=d/2*ex; ht=np.arcsin((e+d/2*ey)/R); tc0=0.; w=np.minimum(Lr/np.maximum(abs(ex),1e-9),(H*R)/np.maximum(abs(ey),1e-9)); bx=w*ex; bt=w*ey/R
        for i in range(ns+1): x_=(1-g[i])*hx+g[i]*bx; t_=(1-g[i])*ht+g[i]*bt; P[N(i,np.arange(nf),k)]=np.c_[x_,R*np.cos(t_),R*np.sin(t_)]
    i,j,k=[q.ravel() for q in np.meshgrid(np.arange(ns),np.arange(nf),np.arange(nr),indexing='ij')]
    con=np.stack([N(i+a,j+b,k+c) for a in(0,1) for b in(0,1) for c in(0,1)],1); ne=len(con); C_=P[con].mean(1); xc=C_[:,0]; tc=np.arctan2(C_[:,2],C_[:,1]); rc=np.hypot(C_[:,1],C_[:,2]); sg=np.array([[a,b,c] for a in(-1,1) for b in(-1,1) for c in(-1,1)],float)
    Ex,Et,G,nu=mat; Er=9e3 if Ex!=Et else Et; S=np.zeros((6,6)); S[0,0],S[1,1],S[2,2]=1/Ex,1/Et,1/Er; S[0,1]=S[1,0]=-nu/Ex; S[0,2]=S[2,0]=-nu/Ex; S[1,2]=S[2,1]=-nu/Et; S[3,3]=1/G; S[4,4]=S[5,5]=1/min(G,3.5e3 if Ex!=Et else G); D=np.linalg.inv(S)   # 축 x, th, r ; 전단 xt, tr, xr
    c,s=np.cos(tc),np.sin(tc); Q=np.zeros((ne,3,3)); Q[:,0,0]=1; Q[:,1,1]=-s; Q[:,1,2]=c; Q[:,2,1]=c; Q[:,2,2]=s
    PL=np.einsum('eij,enj->eni',Q,P[con]-P[con].mean(1)[:,None]); 
    def B_(g):
        dN=np.array([[sg[a,0]*(1+sg[a,1]*g[1])*(1+sg[a,2]*g[2]),sg[a,1]*(1+sg[a,0]*g[0])*(1+sg[a,2]*g[2]),sg[a,2]*(1+sg[a,0]*g[0])*(1+sg[a,1]*g[1])] for a in range(8)])/8
        J=np.einsum('ai,eaj->eij',dN,PL); dt=np.linalg.det(J); g_=np.einsum('eij,aj->eai',np.linalg.inv(J),dN); B=np.zeros((ne,6,24))
        for a in range(8):
            gx,gt,gr=g_[:,a].T; B[:,0,3*a]=gx; B[:,1,3*a+1]=gt; B[:,2,3*a+2]=gr; B[:,3,3*a]=gt; B[:,3,3*a+1]=gx; B[:,4,3*a+1]=gr; B[:,4,3*a+2]=gt; B[:,5,3*a]=gr; B[:,5,3*a+2]=gx
        return B,abs(dt)
    p=1/np.sqrt(3); K=np.zeros((ne,24,24))
    for g in sg*p: B,dt=B_(g); K+=np.einsum('eia,ij,ejb,e->eab',B,D,B,dt,optimize=True)
    T24=np.zeros((ne,24,24)); [T24.__setitem__((slice(None),slice(3*a,3*a+3),slice(3*a,3*a+3)),Q) for a in range(8)]; K=np.einsum('eji,ejk,ekl->eil',T24,K,T24,optimize=True)
    dof=(3*con[:,:,None]+np.arange(3)).reshape(ne,24); n=3*len(P); A=sp.coo_matrix((K.ravel(),(np.repeat(dof,24,1).ravel(),np.tile(dof,(1,24)).ravel())),(n,n)).tocsr(); del K
    B0,_=B_(np.zeros(3)); used=np.zeros(n,bool); used[dof]=1; out={}; end=np.isclose(abs(P[:,0]),L,atol=1e-4); sym=np.isclose(P[:,1],0,atol=1e-5)
    I_=np.pi/4*(Ro**4-Ri**4)
    for nm in('vert','lat'):      # 끝면을 납작한 채 돌림: 휨 응력 1 MPa (바깥 둘레) 이 되는 각
        ph=1/Ex*L/Ro*np.sign(P[:,0]); u=np.zeros(n); fix=~used; fx=3*np.where(end)[0]; u[fx]=ph[end]*(P[end,2] if nm=='vert' else P[end,1]); fix[fx]=1
        if nm=='vert': fix[3*np.where(sym)[0]+1]=1; a=np.where(sym&(P[:,2]<-Ro+.6)&end)[0]; fix[3*a+2]=1
        else: fix[3*np.where(sym)[0]]=1; fix[3*np.where(sym)[0]+2]=1; a=np.where(sym&(P[:,2]<-Ro+.6)&end)[0]; fix[3*a+1]=1
        fr=np.where(~fix)[0]; b=-(A@u)[fr]; Aff=A[fr][:,fr]; dg=1/Aff.diagonal(); M=sl.LinearOperator(Aff.shape,lambda v:dg*v); v,info=sl.cg(Aff,b,rtol=1e-6,maxiter=20000,M=M); u[fr]=v
        ue=np.einsum('eij,enj->eni',Q,u[dof].reshape(ne,8,3)).reshape(ne,24); s_=np.einsum('ij,ejk,ek->ei',D,B0,ue); f=A@u; e_=np.isclose(P[:,0],L,atol=1e-4); Mo=2*float((f[3*np.where(e_)[0]]*(P[e_,2] if nm=='vert' else P[e_,1])).sum()); s_=s_*(I_/Ro/Mo); far=np.hypot(xc,rc*np.sin(tc)-e)-(d/2 if d else 0)
        q=lambda m:(round(float(abs(s_[m,0]).max()),2),round(float(abs(s_[m,3]).max()),2),round(float(abs(s_[m,1]).max()),2))
        out[nm]=dict(info=info,edge=q(far<.6) if d else q(far>-1e9),mm1=q((far>.9)&(far<1.4)) if d else None); out[nm+'s']=(s_,far)
    return out
if __name__=='__main__':
    Ri=11.; Z=np.pi/4*(14**4-Ri**4)/14
    for d in (15.,15.5,16.):
        o=solve(Ri,14.,d,-2.6,(100e3,18e3,8e3,.25),NF=200,NS=36); (a,f),(b,_)=o['verts'],o['lats']; e=f<.35
        for Mv,Ml in((25.9,1.2),(25.9,5.9)): s=Mv*1e3/Z*abs(a)+Ml*1e3/Z*abs(b); print('D',d,Mv,Ml,round(float(s[e,0].max()),1),flush=True)
