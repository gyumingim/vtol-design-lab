"""코어 0-5 안, 낮은 우선순위. 모든 실행 스크립트가 맨 먼저 부름."""
import os, psutil
p = psutil.Process(); p.cpu_affinity([int(c) for c in os.environ.get('FL_CORES', '4,5').split(',')]); p.nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
NW = int(os.environ.get('FL_NW', 2))      # 일꾼 수 (결과는 일꾼 수와 무관: 씨앗이 일마다 정해짐)
