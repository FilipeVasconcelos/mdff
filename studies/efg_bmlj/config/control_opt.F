! inherent structures (LBFGS) of the TRAJFF configurations, same model as control_md.F
&controltag
        calc          = 'opt'
        lnmlj         = .true.
        lcoulomb      = @LCOUL@
        longrange     = 'ewald'
        lreduced      = .true.
        lreducedN     = .true.
        cutshortrange = 2.5d0
        cutlongrange  = 2.8d0
        lvnlist       = .false.
        trajff_data   = 'rnn'
&end
&opttag
        optalgo      = 'lbfgs'
        nconf        = @NCONF@
        nmaxopt      = @NCONF@
        epsrel_lbfgs = 1e-4
        nopt_print   = 1000
&end
&fieldtag
        mass(1) = 1.0d0
        mass(2) = 1.0d0
        qch     = @QA@ @QB@
&end
&coulombtag
        lautoES = .true.
        epsw    = 1.d-5
&end
&pimtag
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
