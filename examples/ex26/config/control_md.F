! Example 26 : fcc copper, Morse potential (Girifalco and Weizer 1959)
! 2 ps of velocity rescaling at 300 K, then 4 ps of NVE (relaxed crystal)
! same as mdff23 examples/ex26/config/control_md.s
&controltag
        calc          = 'md'
        lmorse        = .true.
        cutshortrange = 8.5d0
        lvnlist       = .true.
        skindiff      = 0.5d0
        posff_data    = 'rnn'
        seed          = 12345
&end
&mdtag
        integrator    = 'nve-vv'
        npas          = 3000
        dt            = 0.002d0
        temp          = 300d0
        nprint        = 1000
        fprint        = 10
        nequil        = 1000
        nequil_period = 10
&end
&fieldtag
        mass = 63.546d0
&end
&non_bondedtag
        epsmor(1,1)   = 0.3429d0
        sigmamor(1,1) = 2.866d0
        rhomor(1,1)   = 1.3588d0
&end
