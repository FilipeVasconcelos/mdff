! Example 23 : LJ argon, integrator npe-vv : Berendsen barostat during equilibration, then NVE (same as mdff23 examples/ex23)
&controltag
        calc          = 'md'
        lnmlj         = .true.
        cutshortrange = 8.5d0
        lvnlist       = .false.
        posff_data    = 'rnn'
        seed          = 12345
&end
&mdtag
        integrator    = 'npe-vv'
        npas          = 5000   ! number of md steps
        dt            = 0.002d0   ! time step [ps]
        temp          = 90d0   ! target temperature [K]
        nprint        = 1000
        fprint        = 10   ! OSZIFF every 10 steps (for the plot)
        nequil        = 2500
        nequil_period = 1
        press         = 0.1d0   ! target pressure [GPa]
        tauPberendsen = 0.01d0   ! barostat time [ps]
&end
&fieldtag
        mass = 39.95d0
&end
&non_bondedtag
        ctrunc       = 'linear'         ! smooth truncation : energy conservation
        epslj(1,1)   = 0.010323576d0    ! 119.8 K in eV
        sigmalj(1,1) = 3.405d0
&end
