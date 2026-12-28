"""승인 전 판만 슬라이스 (slice_all.py 와 같은 설정, 프린터로 안 보냄) -> 3mf/, out/slice_try.json. python ../runjob.py 14 slice_try.py [이름]  /  slice_try.py fill 이름 (꽉 채운 자리 검사)"""
import sys, slice_all as S; K, FULL = S.K, S.FULL
S.PLATES = {'C45_받침': [('C45', K(2, 15, 3))], 'C6_V블록': [(n, K(1, 3, 4, sparse_infill_anchor_max='8')) for n in ('C6_R', 'C6_L')], 'C3_허브안쪽_오른': [('C3I_R', K(2, 5, 4))], 'C3_허브바깥_오른': [('C3O_R', K(2, 5, 4))], 'C3_허브안쪽_왼': [('C3I_L', K(2, 5, 4))], 'C3_허브바깥_왼': [('C3O_L', K(2, 5, 4))], '틀_붐구멍': [('JIG_slot', K(3, 25, 3)), ('JIG_oval', K(3, 25, 3)), ('JIG_ovalgo', FULL)], '시편_풀': [('TEST_glue', K(4, 20, 3)), ('JIG_bush10', FULL), ('JIG_bush12', FULL)]}; S.OUT = 'slice_try.json'
if __name__ == '__main__':
    if sys.argv[1:2] == ['fill']: sys.argv = ['fill_check.py', sys.argv[2]]; import pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent)); import fill_check
    else: S.main()
