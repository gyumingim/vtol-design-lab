"""C6b: make_pod.py 를 고치지 않고 params_c6b.json 의 치수로 다시 만듦 -> stl/C6b_*.stl, step/C6b_*.step, step/TAIL_GUSSET_b_*.dxf, out/gusset_b.json. python make_c6b.py"""
import json, pathlib, sys
B = json.load(open('params_c6b.json', encoding='utf8'))['pod']; s = pathlib.Path('make_pod.py').read_text(encoding='utf8')
def rep(a, b, n=1):
    global s; assert s.count(a) == n, (a, s.count(a)); s = s.replace(a, b)
rep("P, F = C['pod'], C['fit'];", "P, F = C['pod'], C['fit']; P['gusset'].update(B['gusset']); P.update({k: v for k, v in B.items() if k not in ('gusset', 'glue')});")
rep("'TAIL_GUSSET_{nm}_carbon1'", "'TAIL_GUSSET_b_{nm}_carbon1'"); rep("'out/gusset.json'", "'out/gusset_b.json'"); rep("save('C6_R'", "save('C6b_R'"); rep("save('C6_L'", "save('C6b_L'")
rep("pbox(-6, 6, ", "pbox(-P['gusset']['rodx'], P['gusset']['rodx'], ", 2)
if __name__ == '__main__': exec(compile(s, 'make_pod.py', 'exec'), {'__name__': '__main__', '__file__': str(pathlib.Path('make_pod.py').resolve()), 'B': B})
