cd /c/Users/a3162/AppData/Local/Temp/claude/s/947761769383/scratchpad; bash l2.sh put sad6.py
bash l2.sh run sad6.py B7F 1.5w cut=.05 tag=$1 > logs/$1_F2.log 2>&1
bash l2.sh run sad6.py B7R 1.25w cut=.1 kth=1e6 tag=$1 > logs/$1_R1.log 2>&1
bash l2.sh run sad6.py B7F 1.25w cut=.1 tag=$1 > logs/$1_F1.log 2>&1
bash l2.sh run sad6.py B7R 1.5w cut=.05 kth=1e6 tag=$1 > logs/$1_R2.log 2>&1; echo ALLDONE >> logs/$1_R2.log
