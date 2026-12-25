"""12-25 날개 이음 다른 안: (바) 안쪽 PLA 겹침 테두리 (joint_tape 의 띠 자리에 PLA 를 넣어 어림), (나) 두꺼운 끝면. 계산값"""
import sys; sys.path.insert(0,'tools'); import joint_tape as J, joint_czm as Z
EC0=J.EC
for ec in (EC0,.5):
    J.EC=ec
    for t in (.8,1.2):
        for h in (10.,15.):
            print('안쪽 테두리 t',t,'겹침',h,'속채움E',round(ec,1),[J.run(3.77,1.52,G,half=h,t=t,Et=3370.,Gt=1111.)['버티는배수'] for G in (.0275,.055,.11)],'참고',J.run(3.56,2.5,.055,half=h,t=t,Et=3370.,Gt=1111.)['버티는배수'],flush=True)
J.EC=EC0
for c in (2.,3.,4.): print('두꺼운 끝면',c,[Z.run(cap=c,Gc=G)['최대힘'] for G in (.0275,.055,.11)],flush=True)
