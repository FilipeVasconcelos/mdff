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
        posff_data    = '@FPOSFF@'
        ltraj         = @LTRAJ@
        trajff_data   = 'rnn'
        itraj_start   = 0
        itraj_period  = @TPERIOD@
        lwrite_restart= .false.
        seed          = @SEED@
&end
&mdtag
        integrator    = 'nve-vv'
        npas          = @NPAS@
        dt            = @DT@
        temp          = @TEMP@
        nequil        = @NPAS@
        nequil_period = 1
        taucsvr       = @TAU@
        nprint        = @NPRINT@
        fprint        = @NPRINT@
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
