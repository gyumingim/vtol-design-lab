"""혼 판의 허공 줄 끝 보기: body/line_ends.py 를 그대로 쓰고 결과만 cad/horn_plate/ 에 둔다. python cad/runjob.py 15 cad/horn_plate_ends.py"""
import pathlib, sys
h = pathlib.Path(__file__).resolve().parent; s = h/'horn_plate'; p = h/'body/line_ends.py'; t = p.read_text(encoding='utf8'); a = 'H = pathlib.Path(__file__).resolve().parent;'; assert t.count(a) == 1
[(s/d).mkdir(exist_ok=True) for d in ('out', 'png')]; sys.path.insert(0, str(h/'body')); sys.argv = ['line_ends.py', str(s/'8_혼.3mf')]; __file__ = str(s/'x.py'); exec(compile(t, str(p), 'exec'))
