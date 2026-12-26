"""얇은 몸통 밑그림의 중립점·면적 1차 계산 (AVL, 3D 보기 좌표, mm). 비점성, 몸통 두께·프롭·붐 영향 없음."""
import subprocess,re,json
AVL='C:/Users/a3162/Documents/GitHub/tiltrotor/tiltrotor/bin/avl.exe'
def geo(st,n):
    S=2*sum((b[0]-a[0])*(a[2]+b[2])/2 for a,b in zip(st,st[1:])); mac=2/S*sum((b[0]-a[0])*(a[2]**2+a[2]*b[2]+b[2]**2)/3 for a,b in zip(st,st[1:]))
    t=f'{n}\n0.05\n0 0 0\n{S} {mac} 2000\n216 0 60\n0.02\nSURFACE\nW\n10 1.0 40 1.0\nYDUPLICATE\n0\n'
    for y,x,c in st: t+=f'SECTION\n{x} {y} 66 {c} 2.0\nNACA\n2412\n'
    t+='SURFACE\nV\n8 1.0 14 1.0\nYDUPLICATE\n0\n'+f'SECTION\n850 12 52 100 0\nSECTION\n870 252 282 80 0\n'
    open(n+'.avl','w').write(t); return S,mac
new=[(0,-90,480),(45,-42,425),(95,22,350),(155,86,274),(225,130,224),(310,146,206),(1000,178,150)]
new2=[*new[:-1],(1000,146,206)]
old=[(0,146,206),(1000,146,206)]
for n,st in (('new',new),('new_notaper',new2),('old',old)):
    S,mac=geo(st,n); r={}
    for a in (0,3):
        o=subprocess.run([AVL],input=f'LOAD {n}.avl\nOPER\nA A {a}\nX\nST\n\n\nQUIT\n',capture_output=True,text=True,timeout=40).stdout
        g=lambda k:float(re.findall(k+r'\s*=\s*([-\d.]+)',o)[-1]); r[a]=(g('CLtot'),g('CDind'),g(r'Xnp'),g(r"Cma"),g('Cnb'),g(' e'))
    print(n,'S dm2',round(S/1e4,1),'MAC',round(mac),'NP x',round(r[3][2]),'CL0/3',r[0][0],r[3][0],'Cnb',r[3][4],'e',r[3][5])
