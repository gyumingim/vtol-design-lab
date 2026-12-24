#!/bin/bash
# 공력표가 바뀌면 이것 하나로 전부 다시: bash run_all.sh   (약 2시간 45분 (잰 값), 2코어). 진행 = results/log_all.txt
cd "$(dirname "$0")"; export PYTHONUTF8=1; PY=.venv/Scripts/python; cp ../aero/aero_db.json _work_db.json; export AERO_DB="$(cygpath -w "$PWD/_work_db.json")"; L=results/log_all.txt; : > $L
for c in "mass_model.py" "motor_fit.py" "verify.py" "verify_jsb.py" "tune_check.py save" "cruise.py" "tests.py all" "landing.py" "tip.py" "sens.py" "figs.py"; do echo "##### $c $(date +%H:%M:%S)" >> $L; $PY $c >> $L 2>&1 || { echo "STOP $c" >> $L; [ "$c" = "figs.py" ] || exit 1; }; done; echo "ALLDONE $(date +%H:%M:%S)" >> $L
