! ex15 : NVE BKS SiO2 (102 ions, 3500 K), same parameters as mdff23 examples/ex15
&controltag
        calc          = 'md'
        cutshortrange = 5.0
        cutlongrange  = 5.0
        skindiff      = 1.0d0
        lvnlist       = .true.
        posff_data    = 'rnn'
        lbmhft        = .true.
        lcoulomb      = .true.
        lcsvr         = .true.
        seed          = 12345     ! fixed seed: reproducible initial velocities
        ltraj         = .true.
        itraj_start   = 0
        itraj_period  = 10
        trajff_data   = 'rvf'
&end
&mdtag
        integrator    = 'nve-vv'
        npas          = 10000
        dt            = 0.0016
        nprint        = 1000
        fprint        = 10
        temp          = 3500.0
        nequil        = 10000          ! CSVR thermostat during all the run
        nequil_period = 1
        taucsvr       = 0.1            ! ps (CP2K CSVR TIMECON 100 fs, DL_POLY Nose-Hoover 0.1 ps)
&end
&coulombtag
        lautoES       = .true.
        epsw          = 1.e-5
&end
&fieldtag
        !         O           Si
        mass = 15.99994d0  28.084d0
        qch  = -1.2d0      2.4d0
&end
&pimtag
&end
&non_bondedtag
        ! BKS : A exp(-B r) - C / r^6   (eV, 1/A, eV A^6)
        ! O-O
        Abmhftd(1,1) = 1388.773
        Bbmhftd(1,1) = 2.760
        Cbmhftd(1,1) = 175.00
        ! O-Si
        Abmhftd(1,2) = 18003.7572
        Bbmhftd(1,2) = 4.87318
        Cbmhftd(1,2) = 133.5381
&end
