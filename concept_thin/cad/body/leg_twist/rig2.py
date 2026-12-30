import json,numpy as np,rig
D=json.load(open('tail_edge.json'))
def go(mu,pad,xb=(246.,328.)):
    V=np.array(D[mu]); rig.J={'r':[dict(F=v[:6].reshape(2,3),R=v[6:12].reshape(2,3)) for v in V]}; return V,rig.run('r',pad,xb)
if __name__=='__main__':
  for mu in ('0.4','0.6'):
    for nm,pad in (('now',(316,340)),('304-318',(304,318)),('304-322',(304,322))):
        V,o=go(mu,pad); n=np.array([[c[1]-t[1],c[3]-t[3]] for t,c,_ in o]); f=np.array([[c[0]-t[0],c[2]-t[2]] for t,c,_ in o])
        for lab,col in (('static',13),('ringing',16)):
            M=V[:,col]; best=[]
            for sg in (1,-1):      # tail sign tried both ways, the physical one is picked by hand
                s=n.max(1)*1.; oth=n.min(1); eq=.5*(s+oth)+.5*1.13*(s-oth); g=2.8*eq/413+sg*M*.95/47; i=g.argmax(); best.append((sg,round(g[i],2),'near',round(n[i].max()),'far',round(n[i].min()),'fwd',f[i].round().tolist(),'tail My',round(M[i],1)))
            i=n.max(1).argmax(); print(mu,nm,lab,best,'| at max push',round(n[i].max()),'My',round(M[i],1),'range',M.min(),M.max())
