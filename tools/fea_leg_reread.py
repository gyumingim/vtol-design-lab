"""12-25 저장한 변위로 다리 07·08 새 겉면 읽기. python tools/fea_leg_reread.py leg h=3 tag=surf / corner h=1.5 tag=surf"""
import sys, runpy, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parent)); import fea_leg_reread_core
f = str(pathlib.Path(__file__).with_name('fea_local.py')); sys.argv[0] = f; runpy.run_path(f, run_name='__main__')
