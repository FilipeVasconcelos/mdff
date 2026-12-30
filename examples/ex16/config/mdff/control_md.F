! ex16 : NVT PIM borosilicate glass (O Si B, 200 ions, 2500 K)
!        same parameters as mdff23 examples/ex16
&controltag
        calc          = 'md'
        cutshortrange = 7.2
        cutlongrange  = 7.2
        skindiff      = 1.0d0
        lvnlist       = .true.
        posff_data    = 'rnn'
        lbmhftd       = .true.
        lcoulomb      = .true.
        ltraj         = .true.
        itraj_start   = 20000
        itraj_period  = 10
        trajff_data   = 'rnn'
        type_traj     = 'XDATCAR'
&end
&mdtag
        integrator    = 'nvt-nhcn'
        npas          = 40000
        dt            = 0.0005
        nprint        = 50
        fprint        = 10
        nhc_n         = 3
        nhc_yosh_order= 3
        nhc_mults     = 2
        timesca_thermo= 0.1
        temp          = 2500.0
&end
&coulombtag
        lautoES       = .true.
        epsw          = 1.e-5
&end
&fieldtag
        !          O         Si        B
        mass = 15.99994d0  28.084d0  10.811d0
        qch  = -2.0d0       4.0d0     3.0d0
&end
&pimtag
        algo_moment_from_pola = 'scf_kO_precond'
        omegakO           = 0.7
        conv_tol_ind      = 1e-5
        algo_ext_dipole   = 'aspc'
        extrapolate_order = 0
        min_scf_pol_iter  = 3
        max_scf_pol_iter  = 100
        ! ===========================================
        !               polar on O
        ldip_polar(1)  = .true.
        poldip(1,1,1)  = 0.93971813676926158987
        poldip(1,2,2)  = 0.93971813676926158987
        poldip(1,3,3)  = 0.93971813676926158987
        ! O - O
        ldip_damping(1,1,1) = .true.
        pol_damp_b(1,1,1)   = 5.58406251008641721012
        pol_damp_c(1,1,1)   = 2.8904937083
        pol_damp_k(1,1,1)   = 4
        ! O - Si
        ldip_damping(1,1,2) = .true.
        pol_damp_b(1,1,2)   = 3.66480
        pol_damp_c(1,1,2)   = 1.44589
        pol_damp_k(1,1,2)   = 4
        ! O - B
        ldip_damping(1,1,3) = .true.
        pol_damp_b(1,1,3)   = 4.48243215408077070621
        pol_damp_c(1,1,3)   = 1.365
        pol_damp_k(1,1,3)   = 4
&end
&non_bondedtag
        ! BMHFTD potential (eV, 1/A)
        ! O-O
        Abmhftd(1,1)  = 1.26277351E+04
        Bbmhftd(1,1)  = 5.0222184671669
        Cbmhftd(1,1)  = 15.177181
        Dbmhftd(1,1)  = 82.256749
        BDbmhftd(1,1) = 1.889
        ! O-Si
        Abmhftd(1,2)  = 1.31294927E+03
        Bbmhftd(1,2)  = 3.1860795159
        Cbmhftd(1,2)  = 1.1950537
        Dbmhftd(1,2)  = 4.1831138
        BDbmhftd(1,2) = 4.15739913
        ! O-B
        Abmhftd(1,3)  = 6.51712643E+02
        Bbmhftd(1,3)  = 3.251153569410612
&end
