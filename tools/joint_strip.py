"""12-25 (사) 눕혀 뽑은 PLA 띠를 이음 바깥에 에폭시로 덧붙임. joint_tape 와 같은 풀이 (맞댄 풀은 이미 떨어졌다고 봄). 계산값"""
import sys; sys.path.insert(0,'tools'); import joint_tape as J
for t in (.3,.4,.6):
    for h in ((15.,) if t!=.4 else (12.5,15.)):
        R=[J.run(3.77,1.52,G,half=h,t=t,Et=3000.,Gt=1111.) for G in (.0275,.055,.11)]; r=J.run(3.56,2.5,.055,half=h,t=t,Et=3000.,Gt=1111.)
        print('PLA 띠 t',t,'폭',2*h,[a['버티는배수'] for a in R],'참고',r['버티는배수'],R[1]['필요한힘에서'],flush=True)
R=[J.run(3.77,1.52,G) for G in (.0275,.055,.11)]; print('유리 0.2 폭 25',[a['버티는배수'] for a in R],R[1]['필요한힘에서'],flush=True)
R=[J.run(2.76,.84,G,half=15.,t=.4,Et=3000.,Gt=1111.)['버티는배수'] for G in (.0275,.055,.11)]; print('2-3, 0.4 폭 30',R,flush=True)
R=J.run(3.77,1.52,.055,half=15.,t=.4,Et=3000.,Gt=1111.,dy=.125); print('칸 반',R,flush=True)
print('done')
