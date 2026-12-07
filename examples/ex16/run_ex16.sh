#!/bin/bash
# ====================================================
# ex16 : NVT PIM borosilicate glass (O Si B, 200 ions)
# ====================================================
EXEMDFF=mdff.x

echo "running mdff test (ex16)"
rm -rf mdff
mkdir -p mdff
cd mdff
cp ../config/control_md.F ../config/POSFF ../config/run_vmd .
mpirun -np 2 $EXEMDFF control_md.F > stdout_md
cd ..
echo "visualisation : cd mdff ; vmd -e run_vmd"
