#!/bin/bash
# =====================================================================
# ex20 : Ewald sum on NaCl rock salt (8 ions), lattice parameter a from
#        5.0 to 6.0 A. Utot is compared with DL_POLY and with the
#        Madelung energy  U = - 4 * alpha * e^2 / (4 pi eps0 * a/2)
#        alpha = 1.747564594633 , e^2/(4 pi eps0) = 14.3996454 eV.A
# =====================================================================
EXEMDFF=mdff.x
EXEDLPOLY=DLPOLY.X
dl_poly=true
mina=5.0
maxa=6.0
n=10

rm -rf mdff ; mkdir -p mdff ; cd mdff
cp ../config/control.F ../config/POSFF_template .
echo "#       a         Utot(mdff)       Madelung" > Utot.dat
for ((i=0;i<=n;i++))
do
    a=$(awk -v i=$i -v a0=$mina -v a1=$maxa -v n=$n 'BEGIN{printf("%.6f",a0+i*(a1-a0)/n)}')
    sed -e "s/__a__/$a/g" POSFF_template > POSFF
    $EXEMDFF control.F > log_$i
    u=$(grep Utot log_$i | head -n 1 | awk '{print $NF}')
    awk -v a=$a -v u=$u 'BEGIN{printf("%12.6f %20.10f %20.10f\n",a,u,-4.0*1.747564594633*14.3996454/(a/2.0))}' >> Utot.dat
done
cat Utot.dat
cd ..

if $dl_poly; then
    rm -rf dl_poly ; mkdir -p dl_poly ; cd dl_poly
    cp ../config/dl_poly/* .
    for ((i=0;i<=n;i++))
    do
        a=$(awk -v i=$i -v a0=$mina -v a1=$maxa -v n=$n 'BEGIN{printf("%20f",a0+i*(a1-a0)/n)}')
        ha=$(awk -v a=$a 'BEGIN{printf("%20f",a*0.5)}')
        sed -e "s/__a__/$a/g" -e "s/__ha__/$ha/g" CONFIG_template > CONFIG
        rm -f STATIS
        $EXEDLPOLY
        echo "$a dl_poly = $(head -n 4 STATIS | tail -n 1 | awk '{printf("%.6f\n", $1)}')"
    done
    cd ..
fi
