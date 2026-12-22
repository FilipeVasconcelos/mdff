! Example 25 : relaxation of a distorted fcc argon crystal (256 atoms)
! positions and cell alternated (m1qn3), until the energy does not change
! same as mdff23 examples/ex25/config/control_cell.s
&controltag
        calc          = 'opt'
        cutshortrange = 8.5d0
        lnmlj         = .true.
        lvnlist       = .false.
        trajff_data   = 'rnn'
&end
&opttag
        optalgo      = 'm1qn3'
        optvar       = 'all'
        nconf        = 1
        nmaxopt      = 1
        epsrel_lbfgs = 1e-6
        epsrel_m1qn3 = 1e-6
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
