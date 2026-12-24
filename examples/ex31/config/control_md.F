! Example 31 : liquid argon (108 atoms, Lennard-Jones), 120 K
! step 1 : MD, 20 configurations in TRAJFF (every 1 ps)
! same as mdff23 examples/ex31/config/control_md.s
&controltag
        calc          = 'md'
        lnmlj         = .true.
        cutshortrange = 8.5d0
        lvnlist       = .true.
        skindiff      = 0.3d0
        posff_data    = 'rnn'
        ltraj         = .true.
        itraj_start   = 2000
        itraj_period  = 200
        itraj_format  = 1
        trajff_data   = 'rnn'
        seed          = 1234
&end
&mdtag
        integrator    = 'nve-vv'
        npas          = 6000
        dt            = 0.005d0
        temp          = 120.0d0
        nequil        = 2000
        nequil_period = 10
        nprint        = 1000
        fprint        = 10
&end
&fieldtag
        mass(1) = 39.948d0
&end
&non_bondedtag
        ctrunc       = 'linear'
        epslj(1,1)   = 0.010323d0
        sigmalj(1,1) = 3.405d0
&end
