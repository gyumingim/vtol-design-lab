exec(open(__file__.replace('gap.py','gen.py'),encoding='utf8').read().split("def rast")[0])
import check
B1=load('B1'); B5=load('B5'); E=union([load(f'E{i}') for i in range(1,8)]); W=union(list(check.wires().values())); pl=check.carbon(); print(list(pl)); 
ys=[0,4,8,12,16,20,24,28,31.5,34,37,41,44,47,50]
for x in (20,24,28,31,34,37,40,44,48,90,94,98,102,106,110,114,118):
    r=[]
    for y in ys:
        c=box((x-.1,y-.1,36),(x+.1,y+.1,58)); a=[d for d in (c^B1).decompose()]; top=max([d.bounding_box()[5] for d in a if d.bounding_box()[2]<52] or [0]); b=(c^B5); lo=b.bounding_box()[2] if b.volume()>0 else 99; w=(c^W); r.append(f"{top:.1f}/{lo:.1f}"+('w' if w.volume()>0 else ''))
    print(x,' '.join(r))
print('y',ys)
for k in ('옆판_2.0',):
    for x in (28,34,40,100,106,112): c=box((x-.1,31,36),(x+.1,32,58))^pl[k]; print(k,x,c.bounding_box()[2])
