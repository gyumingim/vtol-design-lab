s=open(__file__.replace('side','bolts'),encoding='utf8').read(); a=s.index("def ev("); exec(compile(s[:a],'b','exec'))
G=H.grid
for tag,cs in (('3deg',G(1.)),('5deg',G(1.,H.T5))):
    o,r=H.solve(p,q,pt,tg,'',cs,fpk=1.2,mub=.15); F=o['F']
    for i in (0,1): S=F[:,:,2*i]+F[:,:,2*i+1]; print(tag,'FR'[i],'hoop side N',round(float(abs(S[...,1]).max())),'fore-aft',round(float(abs(S[...,0]).max())),'up',round(float(S[...,2].max())),'one foot up',round(float(F[:,:,2*i,2].max())),'side at that: ',round(float((abs(S[...,1])/__import__('numpy').maximum(S[...,2],50)).max()),2),flush=True)
