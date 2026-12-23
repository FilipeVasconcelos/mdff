! Example 26 : fcc copper, Morse potential (Girifalco and Weizer 1959)
! positions and cell relaxed (m1qn3, optvar = 'all') from a distorted crystal
! same as mdff23 examples/ex26/config/control_opt.s
&controltag
        calc          = 'opt'
        lmorse        = .true.
        cutshortrange = 8.5d0
        lvnlist       = .false.
        trajff_data   = 'rnn'
&end
&opttag
        optalgo      = 'm1qn3'
        optvar       = 'all'
        nconf        = 1
        nmaxopt      = 1
        epsrel_m1qn3 = 1e-6
        nopt_print   = 1000
&end
&fieldtag
        mass = 63.546d0
&end
&non_bondedtag
        epsmor(1,1)   = 0.3429d0    ! well depth D (eV)
        sigmamor(1,1) = 2.866d0     ! position of the minimum r0 (A)
        rhomor(1,1)   = 1.3588d0    ! alpha (A^-1)
&end
