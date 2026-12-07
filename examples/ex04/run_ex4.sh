#!/bin/bash

EXE=mdff.x
sep1='======================================================================================================================'
sep2='---------------------------------------------------------'

col() { # value of column $2 of ion 1 in file $1
    awk -v c=$2 '$1=="1" && NF>=5 {printf("%.7f", $c); exit}' $1
}

echo $sep1
echo "EXAMPLE 4 : testing electric field gradient / NMR"
echo $sep1
echo ""
echo $sep2
echo "First example: From [1] Nymand and Linse, J. Chem. Phys. 112, 6152 (2000) "
echo "               Two charges / two dipoles / Two charges and two polarizabilities (reduced units)"
echo "               Ewald with tin-foil boundary conditions, kES = 11 11 11 and alphaES = 0.8 from [1]"
echo $sep2
echo " "
cat > control_twocharges.F << eof
&controltag
        calc         = 'md'
        lcoulomb     = .true.
        longrange    = 'ewald'
        cutlongrange = 5.0d0
        lstatic      = .true.
        posff_data   = 'rvf'
        lreduced     = .true.
        lreducedN    = .false.
&end
&fieldtag
        qch        =  1.0 -1.0
        lwrite_efg = .true.
        lwrite_ef  = .true.
&end
&coulombtag
        kES      = 11 11 11
        alphaES  = 0.8
        doefg    = .true.
        doefield = .true.
&end
&pimtag
&end
&mdtag
&end
eof
cat > control_twodipoles.F << eof
&controltag
        calc         = 'md'
        lcoulomb     = .true.
        longrange    = 'ewald'
        cutlongrange = 5.0d0
        lstatic      = .true.
        posff_data   = 'rvf'
        lreduced     = .true.
        lreducedN    = .false.
&end
&fieldtag
        dip(1,1)   =  1.0
        dip(2,1)   =  1.0
        lwrite_efg = .true.
        lwrite_ef  = .true.
&end
&coulombtag
        kES      = 11 11 11
        alphaES  = 0.8
        doefg    = .true.
        doefield = .true.
&end
&pimtag
&end
&mdtag
&end
eof
cat > control_twocharges_twopola.F << eof
&controltag
        calc         = 'md'
        lcoulomb     = .true.
        longrange    = 'ewald'
        cutlongrange = 5.0d0
        lstatic      = .true.
        posff_data   = 'rvf'
        lreduced     = .true.
        lreducedN    = .false.
        lsurf        = .false.
&end
&fieldtag
        qch        =  1.0 -1.0
        lwrite_efg = .true.
        lwrite_ef  = .true.
&end
&coulombtag
        kES      = 11 11 11
        alphaES  = 0.8
        doefg    = .true.
        doefield = .true.
&end
&pimtag
        min_scf_pol_iter = 3
        max_scf_pol_iter = 200
        conv_tol_ind = 1e-12
        algo_moment_from_pola = 'scf'
        ldip_polar(3) = .true.
        poldip(3,1,1) = 0.1d0
        ldip_polar(4) = .true.
        poldip(4,1,1) = 0.1d0
        poldip(4,2,2) = 0.1d0
        poldip(4,3,3) = 0.1d0
&end
&mdtag
&end
eof

echo "Method           U              E1,x              V1,xx          V1,yy            f1,x"
for tag in twocharges twodipoles twocharges_twopola
do
    cp POSFF.$tag POSFF
    $EXE control_$tag.F > stdout_$tag
    cat EFGALL > EFGALL.$tag
    cat EFALL > EFALL.$tag
    cat CONTFF > CONTFF.$tag
    U=$(grep Utot stdout_$tag | head -1 | awk '{printf("%.7f", $NF)}')
    Fx=$(awk 'NR>9 && NF==10 {printf("%.7f", $8); exit}' CONTFF)
    case $tag in
        twocharges)
            echo "                                        Two Charges "
            echo "ES             -1.0021255      0.9956865        2.0003749       -1.0001874       0.9956865" ;;
        twodipoles)
            echo "                                        Two Dipoles"
            echo "ES             -2.0087525      2.0087525        5.9992460       -2.9996230       5.9992460 " ;;
        twocharges_twopola)
            echo "                                        Two charges and two polarizabilities"
            echo "ES             -1.012 " ;;
    esac
    echo "MDFF(this run) $U      $(col EFALL 3)       $(col EFGALL 3)       $(col EFGALL 4)       $Fx"
    echo ""
done

echo $sep1
echo $sep2
echo "Second example: cluster (9 atoms)"
echo "EFG Tensor principal components (NMR) :"
echo $sep2
echo ""

# calc = 'efg' : EFG of the configuration(s) given in TRAJFF
cp POSFF.cluster TRAJFF
cat > control_cluster.F << eof
&controltag
        calc         = 'efg'
        lcoulomb     = .true.
        longrange    = 'ewald'
        cutlongrange = 5.0d0
        trajff_data  = 'rvf'
&end
&fieldtag
        qch            =  0.1 -0.8
        lefg_vasp_sign = .true.     ! NMRFF with the sign convention of VASP / GULP
&end
&coulombtag
        lautoES  = .true.
        epsw     = 1e-12
&end
&pimtag
&end
&efgtag
        ncefg     = 1               ! number of configurations in TRAJFF
        lefg_stat = .true.          ! distributions of vzz, eta and U_i (DTVZZFF, DTETAFF, DTIBUFF)
        vzzmin    = -50.0
        umin      = -15.0
&end
&mdtag
&end
eof
$EXE control_cluster.F > stdout_cluster
cat EFGALL > EFGALL.cluster
cat NMRFF  > NMRFF.cluster
cat NMRFF
echo ""
echo ""
echo $sep2
echo "GULP output "
echo $sep2
echo ""
echo "  -------------------------------------------------------------------------------"
echo "     Site no.    Diagonalised EFGs (V/Angs**2)          Asymmetry"
echo "                   xx        yy        zz               Parameter"
echo "  -------------------------------------------------------------------------------"
echo "         1       15.2454   16.4848  -31.7301             0.0391"
echo "         2       13.1974   15.5994  -28.7968             0.0834"
echo "         3       20.5185   23.5380  -44.0565             0.0685"
echo "         4       12.0418   14.6251  -26.6669             0.0969"
echo "         5        8.6231   10.8748  -19.4979             0.1155"
echo "         6       22.1626   24.1320  -46.2946             0.0425"
echo "         7        7.7041    9.9389  -17.6430             0.1267"
echo "         8       16.7300   17.0914  -33.8214             0.0107"
echo "         9       -0.8228   -3.4544    4.2772             0.6153"
echo "  -------------------------------------------------------------------------------"
