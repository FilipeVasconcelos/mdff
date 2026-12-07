! Example 21 : LJ argon, NVE reference run (same as mdff23 examples/ex21)
! ======================================================================
! main parameters
! ======================================================================
&controltag
        lnmlj         = .true.
        cutshortrange = 8.5d0
        lvnlist       = .false.
        posff_data    = 'rnn'
&end
! ======================================================================
! parameters for the molecular dynamics
! ======================================================================
&mdtag
        integrator    = 'nve-vv'        ! NVE ensemble velocity verlet
        npas          = 20000
        dt            = 0.001d0         ! [ps]
        temp          = 90.0d0          ! [K]
        nprint        = 1000
        fprint        = 1               ! OSZIFF every step (needed by check_csvr)
        nequil        = 0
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
