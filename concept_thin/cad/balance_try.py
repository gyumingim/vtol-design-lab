"""배치 표 (layout.py 의 items) 로 코 납 무게마다 전체 무게와 안정 여유. python runjob.py 15 balance_try.py"""
import sys; pathlib=__import__('pathlib'); sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from layout import *
p=json.loads(json.dumps(P)); mac=G.ref()[1]
for b in (0,p['ballast'],4,6,8,10,12,15):
    q=dict(p,ballast=b); Q,i=packing(q); I,M,x,z=balance(q,{r['k']:r['c'] for r in Q if 'c' in r}); nt=aero.neutral(q,(x,z)); s=[round((float(aero.eta(nt,(x,z),e,mac))+q['np_prop']-x)/mac*100,2) for e in (.8,.9)]
    print('납',b,'무게',round(M,1),'cg',round(x,2),round(z,1),'여유% (.8,.9)',s,flush=True)
for q in sorted(I,key=lambda q:-q['m'])[:0]: print(q)
