! Example 13 : TiO2 anatase (3x3x2 supercell, 216 ions), PIM of Corradini et al. 2015
! positions relaxed at fixed cell (LBFGS) ; same as mdff23 examples/ex13/control_opt.s
&controltag
        calc          = 'opt'
        cutshortrange = 5.0d0
        cutlongrange  = 5.0d0
        skindiff      = 0.5d0
        lvnlist       = .false.
        lbmhftd       = .true.
        lcoulomb      = .true.
        trajff_data   = 'rnn'
&end
&opttag
        optalgo      = 'lbfgs'
        nconf        = 1
        nmaxopt      = 1
        epsrel_lbfgs = 1e-6
&end
&coulombtag
        lautoES       = .true.
        epsw          = 1e-6
&end
&fieldtag
        !        Ti          O
        mass = 47.867d0  15.99994d0
        qch  =  4.0d0    -2.0d0
&end
&pimtag
        algo_moment_from_pola = 'scf'
        conv_tol_ind     = 1e-6
        min_scf_pol_iter = 3
        max_scf_pol_iter = 10
        ! Corradini, Coslovich, Salanne et al., MSMSE 23 074005 (2015), table 2
        ! polarizabilities (A^3)
        ldip_polar(1) = .true.
        poldip(1,1,1) = 0.20442
        poldip(1,2,2) = 0.20442
        poldip(1,3,3) = 0.20442
        ldip_polar(2) = .true.
        poldip(2,1,1) = 1.59150
        poldip(2,2,2) = 1.59150
        poldip(2,3,3) = 1.59150
        ! Tang-Toennies damping (polarized ion, polarized ion, other ion)
        ! Ti - O
        ldip_damping(1,1,2) = .true.
        pol_damp_b(1,1,2) = 3.90122
        pol_damp_c(1,1,2) = -1.90330
        pol_damp_k(1,1,2) = 4
        ! O - Ti
        ldip_damping(2,2,1) = .true.
        pol_damp_b(2,2,1) = 3.90122
        pol_damp_c(2,2,1) = 2.13327
        pol_damp_k(2,2,1) = 4
        ! O - O
        ldip_damping(2,2,2) = .true.
        pol_damp_b(2,2,2) = 4.74888
        pol_damp_c(2,2,2) = 2.227
        pol_damp_k(2,2,2) = 4
&end
&non_bondedtag
        ! BMHFTD (table 1 of Corradini et al. 2015, Ha -> eV) ; Ti-Ti = 0
        !Ti-O
        Abmhftd(1,2)  = 1170.0896      !    43.0 Ha
        Bbmhftd(1,2)  = 2.86431
        !O-O
        Abmhftd(2,2)  = 7902.1866      !   290.4 Ha
        Bbmhftd(2,2)  = 4.54668
        Cbmhftd(2,2)  = 13.145549      !  0.48309 Ha A^6
        Dbmhftd(2,2)  = 71.279954      !  2.61949 Ha A^8
        BDbmhftd(2,2) = 2.64562
&end
