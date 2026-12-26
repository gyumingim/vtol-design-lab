"""합격 범위 밖에서 어떻게 되나 (참고). python sens.py -> sens.json. 옆·뒤로 3 m/s 미끄러짐, 양쪽 날개, layout.json 의 무게를 씀."""
import json, datetime, layout as L, land; RES = []
o=json.load(open('layout.json',encoding='utf8')); p=json.loads(json.dumps(L.P)); pt,tg=L.points(p,o['items']); S=[L.cutset(p,pt,tg,s) for s in (1,-1)]
def one(n,a,mu=.4,v=2.,k=.9,pre=1.,R=8.,mb=.05,kb=4e5):
    land.F0,land.K,land.RING,land.MUS,land.KB=52*pre,902.5*k,R,mb,kb; m=9; st=g=0
    for F,C in S:
        for vx,vy in ((0,3.),(3.,0)):
            q=land.fall(pt,F,pitch=a,roll=a,mu=mu,vy=vy,vx=vx,v=v,dt=1e-4,T=.2); c=land.cuts(q,pt,F,C); st=max(st,max(h[5].max() for h in q['H'])); g=max(g,land.grf_g(q))
            for z in ('M','Md'): m=min(m,min(x['sf'] for x in L.parts_load({i:j[z] for i,j in c.items()},p).values() if 'sf' in x))
    RES.append(dict(case=n, g=round(g, 1), stroke_mm=round(st*1e3), sf=round(m, 1), pitch_roll=a, mu=mu, v=v, k=k, preload=52*pre, oring=R, bush=mb, stop=kb/1e3)); print(n,'g%.1f mm%.0f SF%.1f'%(g,st*1e3,m),flush=True)
one('6도 약',6); one('7도 약',7); one('6도 약 kb100',6,kb=1e5); one('7도 보통',7,k=1,R=16,mb=.1); one('5도 약 처음힘-10 보통마찰',5,pre=.9,R=16,mb=.1); one('3도 v2.3 약',3,v=2.3); one('3도 v2.3 보통',3,v=2.3,k=1,R=16,mb=.1); one('3도 mu.6 약',3,mu=.6); one('3도 mu.6 강',3,mu=.6,k=1.1,R=24,mb=.15)
json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), layout_made=o['made'], results=RES), open('sens.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
