"""c6_gusset.py 를 따로 돌린 결과들을 out/c6_gusset.json 하나로 모음 (지금 모양 것만 final). python c6_final.py 파일..."""
import json, sys, pathlib, datetime
O = []; [O.extend(dict(q, final=True, src=f) for q in json.load(open(f, encoding='utf8'))['rows']) for f in sys.argv[1:]]; t = {q['tag'].split('_t1_')[1] for q in O}; assert len(t) == 1, t
pathlib.Path('out/c6_gusset.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), rows=O), ensure_ascii=False, indent=1), encoding='utf8'); print(len(O), sorted({q['tag'] for q in O}))
