! Example 33 : induced dipoles of the PIM of ex12 / ex22 on the same configuration
! (without the Wannier centres)
! same as mdff23 examples/ex33/config/control_pim.s
&controltag
        calc          = 'md'
        lstatic       = .true.
        cutshortrange = 5.0d0
        cutlongrange  = 5.0d0
        lbmhftd       = .true.
        lcoulomb      = .true.
        posff_data    = 'rnn'
&end
&mdtag
&end
&coulombtag
        lautoES       = .true.
        epsw          = 1e-8
&end
&fieldtag
        !         O      Si
        mass=15.99994d0 28.084d0
        qch= -2.0d0      4.0d0
        lwrite_dip = .true.
&end
&pimtag
        algo_moment_from_pola = 'scf_kO_precond'
        omegakO       = 0.7
        conv_tol_ind  = 1e-8
        ! polar on O
        ldip_polar(1)=.true.
        poldip(1,1,1)=1.59150
        poldip(1,2,2)=1.59150
        poldip(1,3,3)=1.59150
        ! O - O
        ldip_damping(1,1,1) = .true.
        pol_damp_b(1,1,1) = 4.74888
        pol_damp_c(1,1,1) = 2.227
        pol_damp_k(1,1,1) = 4
        ! O - Si
        ldip_damping(1,1,2) = .true.
        pol_damp_b(1,1,2) = 3.66480
        pol_damp_c(1,1,2) = 1.44589
        pol_damp_k(1,1,2) = 4
&end
&non_bondedtag
        !O-O               eV               hartree
        Abmhftd(1,1)  = 7902.1862      !    290.4
        Bbmhftd(1,1)  = 4.54668
        Cbmhftd(1,1)  = 13.145548      !    0.48309
        Dbmhftd(1,1)  = 71.279951      !    2.61949
        BDbmhftd(1,1) = 2.64562
        !O-Si               eV           hartree
        Abmhftd(1,2)  = 1311.5888      ! 48.2
        Bbmhftd(1,2)  = 3.18568
&end
