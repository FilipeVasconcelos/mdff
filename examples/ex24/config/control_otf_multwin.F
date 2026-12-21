! Example 24 : liquid argon (Rahman 1964), MSD and VACF on the fly, msdalgo otf_multwin
! (same as mdff23 examples/ex24)
&controltag
        calc          = 'md'
        lnmlj         = .true.
        cutshortrange = 8.5d0
        lvnlist       = .false.
        posff_data    = 'rnn'
        seed          = 12345
        lmsd          = .true.            ! mean square displacement -> MSDFF
        lvacf         = .true.            ! velocity auto-correlation -> VACFFF
&end
&mdtag
        integrator    = 'nve-vv'
        npas          = 25000             ! 50 ps
        dt            = 0.002d0           ! [ps]
        temp          = 94.4d0            ! [K] Rahman 1964
        nprint        = 5000
        fprint        = 10
        nequil        = 5000              ! 10 ps of velocity rescaling
        nequil_period = 10
        npropr        = 1                 ! msd/vacf sampled every step
        npropr_start  = 5000              ! after the equilibration
&end
&msdtag
        msdalgo       = 'otf_multwin'
        nblcel        = 10
        nblocks       = 5
        tcormax       = 40.0d0            ! [ps]
&end
&vacftag
        it0           = 10                ! a time origin every 10 samples
        tdifmax       = 2.0d0             ! [ps]
&end
&fieldtag
        mass = 39.95d0
&end
&non_bondedtag
        ctrunc       = 'linear'
        epslj(1,1)   = 0.010323576d0      ! 119.8 K in eV
        sigmalj(1,1) = 3.405d0
&end
