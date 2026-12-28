"""C6b 만 슬라이스 (slice_all.py 와 같은 설정, 프린터로 안 보냄) -> 3mf/C6b_V블록.3mf, out/slice_try.json (승인 전 판은 slice.json 에 안 넣음). python ../runjob.py 14 slice_c6b.py"""
import sys, slice_all as S; S.PLATES = {'C6b_V블록': [(n, S.K(1, 3, 4, sparse_infill_anchor_max='8')) for n in ('C6b_R', 'C6b_L')]}; S.OUT = 'slice_try.json'; sys.argv = sys.argv[:1]; S.main()
