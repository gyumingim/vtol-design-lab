import json,numpy as np
J=json.load(open('edge.json')); KB=1900.; Z0=58.
def run(row,padX2,xb=(246.,328.),pad1=(234.,258.),kcA=2700/1.3,yp=(27.,36.)):
    P=[]                                     # points x,y,k,type(1 contact,0 bolt),bolt idx
    for s,o in ((1,0),(-1,2)):
        for i,x in enumerate(xb): P.append((x,s*31.5,KB,0,o+i))
        for i,(a,b) in enumerate((pad1,padX2)):
            for x in np.linspace(a,b,9):
                for y in np.linspace(*yp,4): P.append((x,s*y,kcA*(b-a)*(yp[1]-yp[0])/36,1,o+i))
    P=np.array(P); A=np.c_[np.ones(len(P)),P[:,1],-P[:,0]+308]; k=P[:,2]; t=P[:,3]; out=[]
    for r in J[row]:
        F=np.array(r['F']); R=np.array(r['R'])
        Fz=F[:,2].sum(); 
        d=R-np.array([308,0,Z0]); M=np.cross(d,F).sum(0)
        L=np.array([Fz,M[0],M[1]])           # conj to z, rot x (y), rot y (-(x-308))
        on=np.ones(len(P),bool)
        for it in range(80):
            K=(A[on].T*k[on])@A[on]+np.eye(3)*1e-6; u=np.linalg.solve(K,L); w=A@u    # up positive
            new=np.where(t==1,w>0,w<0)       # contact when saddle moves up, bolt when it moves down
            if (new==on).all(): break
            on=new
        q=np.where(on,k*w,0); T=[-q[(t==0)&(P[:,4]==j)].sum() for j in range(4)]; C=[q[(t==1)&(P[:,4]==j)].sum() for j in range(4)]
        cx=[(q[(t==1)&(P[:,4]==j)]*P[(t==1)&(P[:,4]==j),0]).sum()/max(C[j],1e-9) for j in range(4)]
        out.append((T,C,cx))
    return out
if __name__=='__main__':
    print(J['0.15 0.4 3 R'][0])
    for row in ('0.15 0.4 3 R','0.15 0.5 3 R','0.15 0.6 3 R'):
      for nm,p,x in (('now 316-340',(316,340),(246.,328.)),('304-340',(304,340),(246.,328.)),('304-324',(304,324),(246.,328.)),('304-318',(304,318),(246.,328.)),('304-314',(304,314),(246.,328.)),('300-312',(300,312),(246.,328.)),('bolt 326, 314-338',(314,338),(246.,326.)),('bolt 346, 334-358',(334,358),(246.,346.))):
        o=run(row,p,x); T=np.array([a for a,_,_ in o]); C=np.array([c for _,c,_ in o]); m=C[:,[1,3]].max(1).argmax(); s=C[m,[1,3]].argmax()*2
        print(row,nm,'bolt fwd',T[:,[0,2]].max().round(),'aft',T[:,[1,3]].max().round(),'push fwd',C[:,[0,2]].max().round(),'aft',C[:,[1,3]].max().round(),'| worst push instant: near fwd net',round(T[m,s]-C[m,s]),'aft',round(-C[m,s+1]+T[m,s+1]),'at x',round(o[m][2][s+1],1),'other',round(T[m,2-s]-C[m,2-s]),round(T[m,3-s]-C[m,3-s]))
