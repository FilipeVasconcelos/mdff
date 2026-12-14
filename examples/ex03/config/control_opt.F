&controltag
        calc          = 'opt'
        cutshortrange = 50.0d0
        skindiff      = 1.0d0
        posff_data  = 'rnn'
        lnmlj         = .true.
        lvnlist       = .false.
        ltraj         = .true.
        itraj_start   = 0 
        itraj_period  = 5
        lreduced = .true.
&end
&opttag
        nconf =1
        nmaxopt=10
        optalgo='lbfgs'
        nopt_print=1
        epsrel_lbfgs = 1e-8 
        opt_traj = .true.
        nopt_print=2

&end
&fieldtag
&end
&non_bondedtag
        ctrunc = 'notrunc'
        epslj(1,1)  = 1.0d0
        sigmalj(1,1)= 3.405d0

&end
