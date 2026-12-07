#!/bin/bash
# ====================================================
# ex15 : NVE BKS SiO2 (102 ions) : g(r) mdff / DL_POLY / CP2K
# ====================================================
EXEDLPOLY=DLPOLY.X
EXECP2K=cp2k
EXEMDFF=mdff.x

dl_poly=true
cp2k=true
mdff=true

if $dl_poly; then
	echo "running DL_POLY test (ex15)"
	rm -rf dl_poly
	mkdir -p dl_poly
	cd dl_poly
	cp ../config/CONFIG ../config/CONTROL ../config/FIELD .
	$EXEDLPOLY
	# split RDFDAT in three blocks (O-O, O-Si, Si-Si) for gnuplot
	nn=129
	tail -n +3 RDFDAT | head -n $nn > OO.tmp
	tail -n +3 RDFDAT | head -n $((nn*2)) | tail -n $nn > OSi.tmp
	tail -n +3 RDFDAT | tail -n $nn > SiSi.tmp
	cat OO.tmp > RDFDAT.tmp ; echo -e "\n" >> RDFDAT.tmp
	cat OSi.tmp >> RDFDAT.tmp ; echo -e "\n" >> RDFDAT.tmp
	cat SiSi.tmp >> RDFDAT.tmp
	cd ..
fi

if $cp2k; then
	echo "running CP2K test (ex15)"
	rm -rf cp2k
	mkdir -p cp2k
	cd cp2k
	cp ../config/control_gr_cp2k.F ../config/*.POT ../config/input.cp2k .
	$EXECP2K -i input.cp2k -o output.cp2k
	xyztoff -i SiO2_BKS-1.xyz -o TRAJFF
	$EXEMDFF control_gr_cp2k.F > stdout_gr
	cd ..
fi

if $mdff; then
	echo "running mdff test (ex15)"
	rm -rf mdff
	mkdir -p mdff
	cd mdff
	cp ../config/control_md.F ../config/control_gr.F ../config/POSFF .
	mpirun -np 2 $EXEMDFF control_md.F > stdout_md
	$EXEMDFF control_gr.F > stdout_gr
	cd ..
fi

cat > plot.gr << eof
#!/usr/bin/gnuplot -persist
set multiplot layout 2,2 title "ex15 : radial distribution NVE BKS SiO2"
set title "ALL-ALL"
p 'mdff/GRTFF' u 1:2 w l title "mdff",'cp2k/GRTFF' u 1:2 w l title "CP2K"
set title "O-O"
p 'dl_poly/RDFDAT.tmp' index 0 u 1:2 w l title 'DL\_POLY','mdff/GRTFF' u 1:3 w l title 'mdff','cp2k/GRTFF' u 1:3 w l title "CP2K"
set title "O-Si"
p 'dl_poly/RDFDAT.tmp' index 1 u 1:2 w l title 'DL\_POLY','mdff/GRTFF' u 1:4 w l title 'mdff','cp2k/GRTFF' u 1:4 w l title "CP2K"
set title "Si-Si"
p 'dl_poly/RDFDAT.tmp' index 2 u 1:2 w l title 'DL\_POLY','mdff/GRTFF' u 1:5 w l title 'mdff','cp2k/GRTFF' u 1:5 w l title "CP2K"
eof
chmod u+x plot.gr
./plot.gr
