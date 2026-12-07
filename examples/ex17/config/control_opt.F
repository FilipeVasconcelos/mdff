! Example 17 : inherent structures (local minima) of the TRAJFF configurations
&controltag
        calc          = 'opt'
        lnmlj         = .true.
        lreduced      = .true.
        lreducedN     = .true.
        cutshortrange = 3.0d0
        lvnlist       = .false.
        skindiff      = 0.25d0
        trajff_data   = 'rvf'
&end
&opttag
        optalgo      = 'lbfgs'
        nconf        = __NCONF__
        nmaxopt      = __NCONF__
        epsrel_lbfgs = 1e-5        ! as opt_eps_tol in mdff23
        nopt_print   = 1000
&end
&fieldtag
        mass(1) = 1.0d0
        mass(2) = 1.0d0
&end
&non_bondedtag
        ctrunc       = 'linear'
        epslj(1,1)   = 1.0d0
        epslj(1,2)   = 1.5d0
        epslj(2,2)   = 0.5d0
        sigmalj(1,1) = 1.0d0
        sigmalj(1,2) = 0.8d0
        sigmalj(2,2) = 0.88d0
&end
