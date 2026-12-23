! EFG tensor of every ion for the configurations of TRAJFF (Ewald sum)
! unit of the EFG : e / sigma_AA^3 with q_A = 1, q_B = -4 ; file NMRFF : principal
! components and eta, sign : positive along the axis
! towards a positive charge
&controltag
        calc         = 'efg'
        lcoulomb     = .true.
        longrange    = 'ewald'
        lreduced     = .true.
        cutlongrange = 4.0d0
        cutshortrange= 2.5d0
        lvnlist      = .false.
        trajff_data  = 'rnn'
&end
&fieldtag
        qch          = 1.0d0 -4.0d0
        lefg_vasp_sign = .true.     ! NMRFF, DT*FF : V_ab = + d2V / dx_a dx_b
&end
&coulombtag
        lautoES      = .true.
        epsw         = 1.d-8
&end
&pimtag
&end
&efgtag
        ncefg        = @NCONF@
        lefg_stat    = .true.
        vzzmin       = -60.0d0
        umin         = -30.0d0
        resvzz       = 0.5d0
        resu         = 0.5d0
        reseta       = 0.02d0
&end
&mdtag
&end
