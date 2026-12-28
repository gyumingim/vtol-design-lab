import math
SB=5.67e-8
def h_air(dT,L,v,plate=True):
    n=1.42*(max(dT,1)/L)**.25
    if v: Re=v*L/1.75e-5; f=.664*Re**.5*.89*.027/L if plate else (.62*Re**.5*.892/1.32+.3)*.027/L; n=max(n,f)
    return n
print('ESC 겉 (공기 35)')
for P in(5,8,20):
  for v in(0,2,3.5,5):
    for faces,nm in((1,'한 면'),(2,'두 면')):
      for sun in(0,1.2):
        A=.068*.025*faces+2*.0087*(.068+.025); T=60
        for _ in range(200): T=.6*T+.4*(35+(P+sun)/(A*(h_air(T-35,.025,v)+.8*4*SB*(308+(T-35)/2)**3)))
        if sun==0 or v==5: print(P,'W',v,'m/s',nm,'해' if sun else '',round(T),end=' | ')
  print()
print('뚜껑 알루미늄 172x32, 10 W, 바깥 바람'); 
for v in(0,2,4):
  for fin in(1,2.5):
    A=.172*.032*fin;T=70
    for _ in range(300): T=.7*T+.3*(35+10/(A*(h_air(T-35,.032,v)+(.85/fin)*4*SB*(308+(T-35)/2)**3)))
    print(v,'핀' if fin>1 else '판',round(T),end=' | ')
print('\n직류선 두 가닥, 관 속')
for awg,A,d in((14,2.07e-6,.0035),(16,1.267e-6,.003)):
  R=1.724e-8*1.03/A
  for I,n in((11,'호버'),(20,'20A')):
    for base in(35,53):
      T=base+20; Tt=base+5
      for _ in range(300):
        q=2*(1.1*I)**2*R*(1+.00393*(T-20)); Tt=.7*Tt+.3*(base+q/(math.pi*.025*(h_air(Tt-base,.025,0)+.85*4*SB*(273+(Tt+35)/2)**3)))
        g=2*math.pi*.028/math.log(.023/(1.6*d))*1.3+(math.pi+2)*d*.85*4*SB*(273+(T+Tt)/2)**3+.05; T=.7*T+.3*(Tt+q/g+q/2*.06)
      print(awg,n,'관 처음',base,'-> 관',round(Tt,1),'선',round(T),end=' | ')
  for nm,L in(('앞',.385),('뒤',.435)):
    print('\n ',awg,nm,'전압 떨어짐',[(I,round(2*L*R*1.2*I,2)) for I in(11,20,38.4)],end='')
  print(' 38 A 10초 오름',round((38.4**2*R*1.3)*10/(A*8960*385+d*d*.6*1250*1200),0))
