! Example 33 : dipoles of the oxygens from the Wannier centres of a CP2K (PBE)
! calculation on liquid SiO2 (102 ions, 2500 K, configuration of ex22)
! types : O (4 centres per ion), Si (none), X (the centres)
! same as mdff23 examples/ex33/config/control_wfc.s
&controltag
        calc          = 'md'
        lstatic       = .true.
        cutlongrange  = 5.0d0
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
        !         O         Si       X
        mass = 15.99994d0 28.084d0 1.0d0
        qch  = -2.0d0     4.0d0    0.0d0
&end
&pimtag
        lwfc(1)        = 4
        lwfc(2)        = 0
        lwfc(3)        = -1
        rcut_wfc       = 0.71d0
        lwrite_dip_wfc = .true.
&end
