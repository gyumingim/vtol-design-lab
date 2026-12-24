"""온 기체 보 해석 (global.pkl) 의 날개 핀 위아래 힘 [오른쪽, 왼쪽] N 과 오른쪽 날개 뿌리 비틀림. python study_s7/pins.py -> study_s7/pins.json"""
import sys, pathlib, json, pickle, datetime; H = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(H.parent/'tools')); import fea_core as C
D = pickle.load(open(C.WORK/'global.pkl', 'rb'))['cases']; json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻=__doc__, 핀z={c: [float(q['link'][('f', 266), ('pin', s)][0][2]) for s in (1, -1)] for c, q in D.items()}), open(H/'pins.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
