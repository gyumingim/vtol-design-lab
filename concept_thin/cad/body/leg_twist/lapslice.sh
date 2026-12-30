#!/bin/bash
# 노트북에서 자름 (창 없음, 자기 datadir). bash lapslice.sh "8_안장"
export MSYS_NO_PATHCONV=1; H="/c/Windows/System32/OpenSSH/ssh.exe -o BatchMode=yes a3162@100.76.94.7"; S=/c/Users/a3162/AppData/Local/Temp/claude/s/947761769383/scratchpad
cd /c/Users/a3162/Documents/GitHub/vtol-design-lab-thin; tar czf - --format=pax tools/gcode_net.py concept_thin/cad/body/{slicer.py,gcode_vox.py,leg_twist/sadvox.py,params.json,legparts.py,slice_all.py,body.py,body_lib.py,out/B7F.npz,out/B7R.npz} | $H "tar --options hdrcharset=UTF-8 -xzf - -C C:/Users/a3162/vtol_cad/body"
tar czf - --format=pax -C $S bu | $H "tar --options hdrcharset=UTF-8 -xzf - -C C:/Users/a3162/vtol_cad/body/bv"
$H "cd /d C:\\Users\\a3162\\vtol_cad\\body\\concept_thin\\cad\\body && (if not exist ..\\..\\..\\bv\\bdata mkdir ..\\..\\..\\bv\\bdata) & set PYTHONUTF8=1&& set PATH=C:\\Users\\a3162\\vtol_cad\\body\\bv\\blib;%PATH%&& set BAMBU_DIR=C:/Users/a3162/vtol_cad/Bambu Studio&& set BAMBU_USER=C:/Users/a3162/vtol_cad/body/bv/bu&& set BAMBU_DATA=C:/Users/a3162/vtol_cad/body/bv/bdata&& C:\\Users\\a3162\\vtol_cad\\venv\\Scripts\\python.exe C:\\Users\\a3162\\vtol_cad\\runjob_l.py 0 slice_all.py 8_" </dev/null 2>&1
