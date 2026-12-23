! BMLJ with the Kob-Andersen parameters, no charge in the dynamics
! reduced units (epsilon_AA, sigma_AA, m), NVT with the CSVR thermostat
&controltag
        calc          = 'md'
        lnmlj         = .true.
        lreduced      = .true.
        lreducedN     = .true.
        cutshortrange = 2.5d0
        lvnlist       = .true.
        skindiff      = 0.3d0
        lcsvr         = .true.
        posff_data    = 'rvf'
        ltraj         = .false.
        trajff_data   = 'rnn'
        itraj_start   = 0
        itraj_period  = 150000
        lwrite_restart= .false.
        seed          = 1
&end
&mdtag
        integrator    = 'nve-vv'
        npas          = 150000
        dt            = 0.004d0
        temp          = 0.5d0
        nequil        = 150000
        nequil_period = 1
        taucsvr       = 0.1d0
        nprint        = 7500
        fprint        = 7500
&end
&fieldtag
        mass(1) = 1.0d0
        mass(2) = 1.0d0
&end
&non_bondedtag
        ctrunc       = 'linear'
        epslj(1,1)   = 1.0d0
        epslj(1,2)   = 1.5d0
        epslj(2,2)   = 0.5d0
        sigmalj(1,1) = 1.0d0
        sigmalj(1,2) = 0.8d0
        sigmalj(2,2) = 0.88d0
&end
