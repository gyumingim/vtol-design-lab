"""승인 전 판만 슬라이스 (slice_all.py 와 같은 설정, 프린터로 안 보냄) -> 3mf/, out/slice_try.json. python ../runjob.py 14 slice_try.py [이름]"""
import slice_all as S; K, FULL = S.K, S.FULL
S.PLATES = {'C45_받침': [('C45', K(2, 15, 3)), *[('PIN_plug', FULL)]*6], 'C6_V블록': [(n, K(1, 3, 4, sparse_infill_anchor_max='8')) for n in ('C6_R', 'C6_L')], '시편_풀': [('TEST_glue', FULL), ('JIG_bush10', FULL)]}; S.OUT = 'slice_try.json'
if __name__ == '__main__': S.main()
