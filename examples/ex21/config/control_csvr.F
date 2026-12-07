! Example 21 : LJ argon, NVT with the CSVR thermostat (same as mdff23 examples/ex21)
! ======================================================================
! main parameters
! ======================================================================
&controltag
        lnmlj         = .true.
        cutshortrange = 8.5d0
        lvnlist       = .false.
        posff_data    = 'rnn'
        lcsvr         = .true.          ! stochastic velocity rescaling
&end
! ======================================================================
! parameters for the molecular dynamics
! ======================================================================
&mdtag
        integrator    = 'nve-vv'        ! csvr acts on top of velocity verlet
        npas          = 20000
        dt            = 0.001d0         ! [ps]
        temp          = 90.0d0          ! [K]
        nprint        = 1000
        fprint        = 1               ! OSZIFF every step (needed by check_csvr)
        nequil        = 20000           ! thermostat active during the whole run (NVT)
        nequil_period = 1               ! thermostat applied every step
        taucsvr       = 0.1d0           ! csvr relaxation time [ps]
&end
! ======================================================================
! parameters for the force-field
! ======================================================================
&fieldtag
        mass = 39.95d0
&end
&non_bondedtag
        ctrunc       = 'linear'         ! smooth truncation : needed to see Htot conservation
        epslj(1,1)   = 0.010323576d0    ! 119.8 K in eV
        sigmalj(1,1) = 3.405d0
&end
