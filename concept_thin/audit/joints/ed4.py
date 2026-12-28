c=open('c45.py',encoding='utf8').read()
c=c.replace("    q['cheek_mean']=" if "\n    q['cheek_mean']=" in c else "    q['tube_mean']=","""    Y_=m.c[:,0]; Z_=za-tz(xa); rr_=np.hypot(Y_,Z_); g=(m.g==1)&(rr_<14.15+1.1*h)&(xa<334); n_=np.c_[Y_,Z_,0*Y_]/rr_[:,None]; M_=np.zeros((len(sig),3,3)); M_[:,0,0],M_[:,1,1],M_[:,2,2]=sig[:,:3].T; M_[:,0,1]=M_[:,1,0]=sig[:,3]; M_[:,1,2]=M_[:,2,1]=sig[:,4]; M_[:,0,2]=M_[:,2,0]=sig[:,5]; tr=np.einsum('kij,kj->ki',M_,n_); sn=(tr*n_).sum(1); ta=tr-sn[:,None]*n_; th=np.degrees(np.arctan2(Z_,Y_))%360; bb=[]
    for x0 in range(222,334,8):
        for a_ in range(0,360,45):
            k_=g&(xa>=x0)&(xa<x0+8)&(th>=a_)&(th<a_+45)
            if k_.sum()*h*hz>=40: bb.append((round(float(np.hypot(sn[k_].mean(),np.linalg.norm(ta[k_].mean(0)))),2),round(float(np.linalg.norm(tr[k_],axis=1).mean()),2),x0,a_))
    q['maker_style_tube(net,mag,x,deg)']=sorted(bb,reverse=True)[:4]
    q['tube_mean']=""",1); open('c45.py','w',encoding='utf8').write(c)
