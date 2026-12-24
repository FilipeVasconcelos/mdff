! Example 31 : fcc argon (32 atoms), configurations displaced along each normal mode
! quantum harmonic oscillator at tempmod = 20 K
! same as mdff23 examples/ex31/config/control_gmod_20K.s
&controltag
        calc          = 'vib+gmod'
        cutshortrange = 5.2d0
        lnmlj         = .true.
        trajff_data   = 'rnn'
        seed          = 7
&end
&vibtag
        nconf        = 1
        resdos       = 0.1d0
        omegamax     = 2.0d0
        ncell        = 1
        ngconf       = 50
        tempmod      = 20.0d0
&end
&mdtag
&end
&fieldtag
        mass(1) = 39.948d0
&end
&non_bondedtag
        ctrunc       = 'linear'
        epslj(1,1)   = 0.010323d0
        sigmalj(1,1) = 3.405d0
&end
