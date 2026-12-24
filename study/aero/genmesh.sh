# 격자 만들기 (python 하나씩). bash genmesh.sh <이름> <도형 json> <h>
cd "$(dirname "$0")"; export PYTHONUTF8=1; n=$1; o=$2; h=$3
y1=$(python -c "print(round($h*.01333,4))"); r=$(python -c "print(round(1.28**($h/1.5),4))")
_dl/venv/Scripts/python mesh3d.py $n "$o" $h > _work/s_$n.log 2>&1 && _dl/venv/Scripts/python _work/vis.py $n > _work/v_$n.log 2>&1 && timeout 900 _dl/venv/Scripts/python -u prism3d.py $n $h $y1 7 $r > _work/p_$n.log 2>&1; echo "$n: $(tail -2 _work/s_$n.log | head -1) | 나쁜 점 $(wc -l < _work/v_$n.log) | $(tail -1 _work/p_$n.log | cut -c1-120)"
