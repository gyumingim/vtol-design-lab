"""안장 볼트 자리 개념 그림 (치수는 mm, 계산용 그림. 시험한 것 아님). python sketch.py -> concept.png"""
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as P, pathlib; from matplotlib.patches import Polygon as G, Rectangle as R
P.rcParams['font.family']='Malgun Gothic'; f,A=P.subplots(1,3,figsize=(15,6.2)); C=dict(carb='#333333',al='#7fb3e6',ny='#e8a33d',pla='#d9ead3',shell='#9bbf8a',st='#888888')
def sec(a,t,sh,ze,plates,crown,leg,zt,zs,c45,yo):      # 앞에서 본 단면
    y=[18,27.5,31.5,37,48]; a.add_patch(G(list(zip(y,sh))+[(v,s-1) for v,s in zip(y[::-1],sh[::-1])],fc=C['shell'],ec='k',lw=.5)); a.add_patch(G([(18,sh[0]-10)]+[(48,sh[4]-10)]+[(v,s-1.4) for v,s in zip(y[::-1],sh[::-1])],fc=C['pla'],ec='k',lw=.5))
    for y0,y1,z0 in plates: a.add_patch(R((y0,z0),y1-y0,zt+4-z0,fc=C['carb'],ec='w',lw=.6))
    a.add_patch(R((28.3 if c45 else 26,crown[0]),yo+3.1-(28.3 if c45 else 26),crown[1]-crown[0],fc=C['al'],ec='k',lw=.8)); a.add_patch(R((yo+.1,crown[1]),3,zt-crown[1],fc=C['al'],ec='k',lw=.8))
    a.add_patch(R((29.5,sh[2]-11),4,crown[1]-sh[2]+11,fc=C['ny'],ec='k',lw=.6)); a.add_patch(R((plates[0][0]-(0 if c45 else 2.4),zs-1.5),yo+5.6-plates[0][0]+(0 if c45 else 2.4),3,fc=C['st'],ec='k',lw=.5))
    if c45: a.add_patch(R((18,c45),10,zt+4-c45,fc=C['pla'],ec='k',lw=.5)); a.text(18.5,zt+2,'C45',fontsize=9)
    a.axvline(31.5,ls='-.',c='r',lw=.8); a.text(31.7,sh[2]-12.6,'볼트 중심 = 판 중심 y 31.5',color='r',fontsize=8); a.set_title(t,fontsize=11); a.set_xlim(17,49); a.set_ylim(sh[2]-14,zt+5); a.set_aspect('equal'); a.set_xlabel('y (오른쪽)'); a.set_ylabel('z (위)')
sec(A[0],'앞 (x 34). x 106 은 받침 두께 3',[42.6,43.2,43.5,44.0,45.0],47.9,[(30.5,32.5,47.9)],(43.9,47.6),0,60.5,54,None,32.5)
sec(A[1],'뒤쪽 뒤 (x 328)',[58.1,60.2,61.0,62.3,63.4],66,[(28.2,30.2,66.4),(30.5,32.5,66.1),(32.8,35.3,66.1)],(62.2,65.8),0,77.5,71.5,62,35.3)
a=A[2]; a.add_patch(R((232,60),102,18,fc=C['carb'],alpha=.35)); a.text(236,74,'옆판 (C45 와 접착, 334 까지)',fontsize=9); a.add_patch(P.Circle((308,45),10,fc='#555')); a.text(300,31.5,'가로관 x 308',fontsize=8)
for x,x0,x1,z,zs in ((256,242,270,57.8,67),(328,317,342,61.8,71.5)): a.add_patch(R((x0,z),x1-x0,3,fc=C['al'],ec='k')); a.add_patch(R((max(x0,x-14 if x<300 else 323.3),z+3),(270 if x<300 else 342)-max(x0,x-14 if x<300 else 323.3)-(2 if x<300 else 0),14,fc=C['al'],ec='k',alpha=.8)); a.add_patch(R((x-2,42),4,z+3-42,fc=C['ny'],ec='k')); a.plot(x+(.5 if x>300 else 0),zs,'o',c=C['st'],mec='k'); a.text(x-7,38,f'M4 x {x}',fontsize=8)
a.add_patch(R((242,43),104,14,fc=C['pla'],ec='k',alpha=.45)); a.text(262,49,'안장 B7R (PLA, 볼트 자리에서만 닿음)',fontsize=8); a.set_xlim(230,355); a.set_ylim(28,82); a.set_aspect('equal'); a.set_title('뒤 다리 자리, 옆에서',fontsize=11); a.set_xlabel('x (뒤쪽)')
f.suptitle('안 C: 볼트를 옆판 바로 밑에 놓고, 판을 잡는 알루미늄 ㄴ자 발에 조임 (파랑 알루미늄, 주황 나일론 볼트, 검정 카본). 계산만 했고 시험은 안 함',fontsize=11); f.tight_layout(); f.savefig(pathlib.Path(__file__).with_name('concept.png'),dpi=85)
