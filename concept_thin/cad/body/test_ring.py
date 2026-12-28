"""비행기 꺾쇠를 붙일 때 같이 만드는 접착 시편용 고리 20.3 여섯 개 (꺾쇠 4 + 여분 2) -> test/시험4_접착시편_고리.3mf + out/test.json 에 한 줄 더함 (시험1~3 은 안 건드림).  python ../runjob.py 13 test_ring.py
시험1 의 ring_20.3 과 같은 모양, 같은 설정"""
from test_parts import *
if __name__ == '__main__':
    P = [item(f'ring_20.3_{i}', ring(20.3), dict(wall_loops='4', brim_width='0', **SA.SOL)) for i in range(1, 7)]; t = '시험4_접착시편_고리'; f = OUT/'test.json'; J = json.load(open(f, encoding='utf8')); J[t] = slice_plate(t, P, HERE/f'test/{t}.3mf'); assert J[t]['ok'], J[t]; print(J[t]); json.dump(J, open(f, 'w', encoding='utf8'), ensure_ascii=False, indent=1, default=float)
