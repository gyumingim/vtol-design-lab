import numpy as np,json,shapely,pickle
TM=np.array(pickle.load(open('C6_R.pkl','rb'))['meta']['TM']); PL=json.load(open('plates.json')); Q={}
for s in 'RL':
    d=np.load(f'd_{s}.npz'); D=np.minimum(d['D']/200.,1.5).astype(np.float32); lo,H=d['lo'],d['H']; Q[s]=D; a=[lo[k]+H[k]*(np.arange(D.shape[k])+.5) for k in range(3)]; YZ=np.meshgrid(a[1],a[2],indexing='ij')
    for f,x0 in(('FRONT',900.79),('REAR',917.29)):
        P=shapely.Polygon(PL[f]); P=P-shapely.Point(0,46.39).buffer(4.7) if f=='FRONT' else P; P=P.buffer(-.4); ins=shapely.contains_xy(P,*YZ)
        for nm,x,sg in(('front wall',x0,-1),('rear wall',x0+1.5,1)):
            i=np.abs(a[0]-(x+sg*.35)).argmin()+np.array([-1,0,1]); w=D[i].sum(0)*H[0]; print(s,f,nm,'wall material thickness within 0.4 mm band (mm): median',np.median(w[ins]).round(2),'share of plate area backed by >0.25 mm:',(w[ins]>.25).mean().round(3))
        i=np.flatnonzero((a[0]>x0+.3)&(a[0]<x0+1.2)); print('   plastic inside slot, max mean fill',D[i][:,ins].mean().round(3),'share>0.3',(D[i][:,ins]>.3).mean().round(4))
    X,Y,Z=np.meshgrid(*a,indexing='ij'); W=[(X-TM[0,3])*TM[0,k]+(Y-TM[1,3])*TM[1,k]+(Z-TM[2,3])*TM[2,k] for k in range(3)]; r=np.hypot(W[0]-910,W[1])
    for w0 in range(4,48,4): k=(r>6.4)&(r<7.2)&(W[2]>w0)&(W[2]<w0+4)&(Y>.3); b=(r<5.9)&(W[2]>w0)&(W[2]<w0+4)&(Y>.3); print('   sleeve wall w',w0,'fill r 6.4-7.2',D[k].mean().round(2),'inside bore',D[b].mean().round(3))
    del X,Y,Z,W,r
print('R-L fill difference mean abs',np.abs(Q['R']-Q['L']).mean(),'g',[(q.sum()*np.prod(H)*1.24e-3).round(2) for q in Q.values()])
