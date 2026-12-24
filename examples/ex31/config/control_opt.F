! Example 31 : inherent structures of the 20 configurations of TRAJFF (L-BFGS)
! writes ISCFF and ISTHFF
! same as mdff23 examples/ex31/config/control_opt.s
&controltag
        calc          = 'opt'
        cutshortrange = 8.5d0
        lnmlj         = .true.
        lvnlist       = .false.
        trajff_data   = 'rnn'
&end
&opttag
        optalgo      = 'lbfgs'
        optvar       = 'pos'
        nconf        = 20
        nmaxopt      = 20
        epsrel_lbfgs = 1e-8
        nopt_print   = 1
&end
&fieldtag
        mass(1) = 39.948d0
&end
&non_bondedtag
        ctrunc       = 'linear'
        epslj(1,1)   = 0.010323d0
        sigmalj(1,1) = 3.405d0
&end
