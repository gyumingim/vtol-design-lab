import pin; from tests2 import *
for s,t in SH.items():
    P=plant_(tilt=t); q=[fly(P._replace(opt=np.array([.03,1.,0.,1.,m])),ctl2(t),h=30,T=100,wind=(3,2,0,1),prog=(0,3,15,3,1,1)) for m in (1.,2.)]
    print(s,'시간 칸 절반 최대 차이',max(float(abs(q[0][i][j]-q[1][i][j])/max(abs(q[1][i][j]),1e-9)) for i,j in ((0,0),(0,21),(1,2),(1,13),(2,1),(2,14),(2,23),(2,31))))
