"""코어 0-5 안, 낮은 우선순위. 모든 실행 스크립트가 맨 먼저 부름."""
import psutil
p = psutil.Process(); p.cpu_affinity([4, 5]); p.nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
