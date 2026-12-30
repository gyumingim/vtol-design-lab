s=open(__file__.replace('move','bolts'),encoding='utf8').read(); a=s.index("def ev("); exec(compile(s[:a],'b','exec'))
G=H.grid; import copy
q0=copy.deepcopy(q)
for dx in (0.,-21.5):
    q['bar_x']=(q0['bar_x'][0],q0['bar_x'][1]+dx); q['foot']=[q0['foot'][0],(q0['foot'][1][0]+dx,*q0['foot'][1][1:])]
    for tag,cs in (('3deg',G(1.)),('5deg',G(1.,H.T5))):
        H.REC.clear(); rs=[H.solve(p,q,pt,tg,'',cs,fpk=f,mub=m)[1] for m,f in ((.05,.8),(.15,1.2))]
        out={k:(min if 'mm' in k or k=='frame_sf' else max)(r[k] for r in rs) for k in ('g','foot_N','screw_N','stroke','crushed','frame_sf','prop_mm','tail_mm','belly_mm','leg_Nm','bar_Nm','touch')}; print('dx',dx,tag,out,rs[1]['frame_part'])
        for i in (0,1):
            A=[a for a in H.REC if a[0]==i]; My,Mx,N=[np.concatenate([a[k].reshape(-1) for a in A]) for k in (1,2,3)]
            print('    ','FR'[i],{f'P{P}+toe{t}':round(float((My*1e3/(2*(P+t))+Mx*1e3/126-N/4).max())) for P,t in ((72,8),(72,14),(68,8),(68,14),(68,20))},flush=True)
