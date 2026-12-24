! Example 31 : hessian of the 20 inherent structures and vibrational free energy
! reads ISCFF and ISTHFF
! same as mdff23 examples/ex31/config/control_fvib.s
&controltag
        calc          = 'vib+fvib'
        cutshortrange = 8.5d0
        lnmlj         = .true.
        trajff_data   = 'rnn'
&end
&vibtag
        nconf        = 20
        resdos       = 0.1d0
        omegamax     = 2.0d0
        ncell        = 1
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
