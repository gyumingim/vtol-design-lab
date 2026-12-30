# single bolt per corner at |y|=yb: pull incl. toe pivot; also side force per hoop
s=open(__file__.replace('bolts2','bolts'),encoding='utf8').read(); a=s.index("        for P,yo,yi in"); b=s.index("G=H.grid")
s=s[:a]+'''        for P,yb in ((72,41),(72,31.5),(66,31.5),(64,31.5)):
            L=P+8; t=My*1e3/(2*L)+Mx*1e3/(4*yb)-N/4; j=t.argmax(); print('   pitch',P,'y',yb,'pull/bolt',round(float(t.max())),'at My',round(float(My[j]),1),'Mx',round(float(Mx[j]),1),'N',round(float(N[j])),'push/corner max',round(float((My*1e3/(2*L)+Mx*1e3/(4*yb)+N/4).max())),flush=True)
'''+s[b:]
exec(compile(s,'b','exec'))
