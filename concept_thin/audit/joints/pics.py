import numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
b=np.load('vox/C3O_R_air.npz')['F']/200.; a=np.load('vox/C3I_R_air.npz')['F']/200.; F=a.copy(); F[:,:,180:]=b[:,:,180:]
f,ax=plt.subplots(3,2,figsize=(20,17)); 
for q,y in zip(ax.ravel(),(410.7,408.8,406.5,404.6,400,389)): k=int((y-355)/.2); q.imshow(np.clip(F[:,:,k:k+3].mean(2),0,1.1).T,origin='lower',extent=(180,302,41.5,98.5),cmap='viridis'); q.set_title(f'C3 y {y}')
plt.tight_layout(); plt.savefig('c3.png',dpi=55)
z=np.load('vox/C6_R.npz'); F=z['F']/200.; O=z['O']; f,ax=plt.subplots(2,3,figsize=(22,13)); off=np.array([-922.6616,59.5669,0])
for q,x in zip(ax.ravel(),(893,899,902.2,904.3,910,917.5)): k=int((x+off[0]-O[0])/.25); q.imshow(np.clip(F[k:k+2].mean(0),0,1.1),origin='upper',extent=(0,F.shape[2]*.2,off[1]-(O[1]+F.shape[1]*.25),off[1]-O[1]),cmap='viridis'); q.set_title(f'C6 x {x}'); q.set_aspect('equal'); q.set_ylim(28,94)
plt.tight_layout(); plt.savefig('c6.png',dpi=55)
