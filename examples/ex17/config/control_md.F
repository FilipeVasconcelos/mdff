! Example 17 : BMLJ (Kob-Andersen binary Lennard-Jones mixture A80B20)
! reduced units (epsilon_AA, sigma_AA, m) ; same parameters as mdff23 examples/ex17
! ======================================================================
! main parameters
! ======================================================================
&controltag
        lnmlj         = .true.
        lreduced      = .true.
        lreducedN     = .true.
        cutshortrange = 2.5d0
        lvnlist       = .false.
        skindiff      = 0.25d0
        posff_data    = '__FPOSFF__'
        ltraj         = __LTRAJ__
        trajff_data   = 'rvf'
        itraj_start   = __TSTART__
        itraj_period  = __TPERIOD__
&end
! ======================================================================
! parameters for the molecular dynamics
! ======================================================================
&mdtag
        integrator    = 'nve-vv'
        npas          = __NPAS__
        dt            = 0.003d0
        temp          = 1.0d0
        nequil        = __NEQUIL__
        nequil_period = 1
        tauTberendsen = 0.003d0
        nprint        = 10000
        fprint        = 1000
&end
! ======================================================================
! parameters for the force-field
! ======================================================================
&fieldtag
        mass(1) = 1.0d0
        mass(2) = 1.0d0
&end
&non_bondedtag
        ctrunc       = 'notrunc'
        epslj(1,1)   = 1.0d0
        epslj(1,2)   = 1.5d0
        epslj(2,2)   = 0.5d0
        sigmalj(1,1) = 1.0d0
        sigmalj(1,2) = 0.8d0
        sigmalj(2,2) = 0.88d0
&end
