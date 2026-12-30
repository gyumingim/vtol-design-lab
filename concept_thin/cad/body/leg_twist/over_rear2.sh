S="/c/Windows/System32/OpenSSH/ssh.exe -o BatchMode=yes a3162@100.76.94.7"; export MSYS_NO_PATHCONV=1
r(){ $S "cd /d C:\\Users\\a3162\\vtol_cad\\body\\bv && set PYTHONUTF8=1&& C:\\Users\\a3162\\vtol_cad\\venv\\Scripts\\python.exe C:\\Users\\a3162\\vtol_cad\\runjob_l.py 0 rear8.py $1 $2 $3 x 0 296 $4" </dev/null 2>&1 | grep -v waiting; }
for h in 1 2/3; do echo "#### $h push328"; r $h 246,66.1,260+328.5,71.5,-413 sym p1; r $h 246,66.1,-40+328.5,71.5,-579 anti p1
echo "#### $h pull328"; r $h 246,66.1,67+328.5,71.5,-164 sym p2; r $h 246,66.1,136+328.5,71.5,674 anti p2; done; echo ALLDONE
