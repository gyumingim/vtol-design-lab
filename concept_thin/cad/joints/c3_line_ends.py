"""C3 판의 허공 줄 끝 보기: body/line_ends.py 를 그대로 쓰고 결과만 이 폴더 out/ 에 둠 (body 폴더를 안 건드림). python c3_line_ends.py 파일.3mf ... -> out/line_ends.json"""
import pathlib, sys
s = pathlib.Path(__file__).resolve().parent; p = s.parent/'body/line_ends.py'; t = p.read_text(encoding='utf8'); a = 'H = pathlib.Path(__file__).resolve().parent;'
assert t.count(a) == 1; (s/'png').mkdir(exist_ok=True); exec(compile(t.replace(a, a+f" sys.path.insert(0, str(H.parent/'body'));"), str(s/'c3_line_ends.py'), 'exec'))
