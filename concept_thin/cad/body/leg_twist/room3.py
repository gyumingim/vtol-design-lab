exec(open(__file__.replace('room3.py','gen.py'),encoding='utf8').read().split("def rast")[0])
import check
n={k:load(k) for k in ('B1','B2','B5','B7F','B7R','ref_C45')}; n['carb']=union(list(check.carbon().values())); n['wire']=union(list(check.wires().values()))
def zr(m,x,y,lo,hi):
    b=(m^box((x-.2,y-.2,lo),(x+.2,y+.2,hi))); return None if b.is_empty() else np.round(b.bounding_box(),1)[[2,5]].tolist()
for x in (22,28,34,40,46,94,100,106,112,118,252,257,262,266,272,320,324,328,330,333,336):
    print('x',x)
    for y in (27.5,29.4,31.5,34,37): print('  y',y,{k:zr(m,x,y,28,71) for k,m in n.items() if zr(m,x,y,28,71)})
