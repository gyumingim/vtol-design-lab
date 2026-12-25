"""12-25 띠 이음 (0.6 mm 계단 34/24/14) 이 껍질 휨 가정에 얼마나 갈리나: 옆을 잡음 / 속채움 5 % 가 받침 (지금까지 쓴 값) / 받침 없음 (껍질이 맘껏 휨). 낮은 쪽으로 판정. 풀 세기 2.5 도 봄. 계산값"""
import sys, json; sys.path.insert(0, 'tools'); import joint_tape as J
kw = dict(t=.6, Et=3000., Gt=1111., steps=(17., 12., 7.)); E0 = J.EC; R = {}
for nm, ld in (('1-2 (3.77, 1.52)', (3.77, 1.52)), ('2-3 (2.76, 0.84)', (2.76, .84))):
    for b, ec, h in (('옆 잡음', E0, True), ('속채움 받침', E0, False), ('받침 없음', E0*.02, False)):
        J.EC = ec; R[f'{nm} {b}'] = [J.run(*ld, G, hold=h, **kw)['버티는배수'] for G in (.0275, .055, .11)]+[J.run(*ld, .055, s0=2.5, hold=h, **kw)['버티는배수']]; print(nm, b, 'Gc 0.0275/0.055/0.11, 세기 2.5:', R[f'{nm} {b}'], flush=True)
import joint_czm as Z      # 띠가 없는 자리 (앞전, 2-3 아랫면 허브 자리): 끝면 0.4 mm 풀만
for b, k in (('옆 잡음', dict(hold=True)), ('속채움 받침', {}), ('받침 없음', dict(tcore=Z.EC*.02))): R['풀만 '+b+' N/mm'] = [Z.run(Gc=G, **k)['최대힘'] for G in (.0275, .055, .11)]+[Z.run(s0=2.5, **k)['최대힘']]; print('풀만', b, R['풀만 '+b+' N/mm'], flush=True)
json.dump(R, open('results_2m/joint_strip_bend.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
for c in (1.2, 2., 4.): R[f'풀만 받침 없음, 이음 끝면 {c} mm 꽉 채움 N/mm'] = [Z.run(cap=c, Gc=G, tcore=Z.EC*.02)['최대힘'] for G in (.0275, .055)]+[Z.run(cap=c, s0=2.5, tcore=Z.EC*.02)['최대힘']]; print('끝면', c, R[f'풀만 받침 없음, 이음 끝면 {c} mm 꽉 채움 N/mm'], flush=True)
json.dump(R, open('results_2m/joint_strip_bend.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
