&controltag
        calc         = 'efg'
        lcoulomb     = .true.
        longrange    = 'ewald'
        cutlongrange = 5.0d0
        trajff_data  = 'rvf'
&end
&fieldtag
        qch            =  0.1 -0.8
        lefg_vasp_sign = .true.     ! NMRFF with the sign convention of VASP / GULP
&end
&coulombtag
        lautoES  = .true.
        epsw     = 1e-12
&end
&pimtag
&end
&efgtag
        ncefg     = 1               ! number of configurations in TRAJFF
        lefg_stat = .true.          ! distributions of vzz, eta and U_i (DTVZZFF, DTETAFF, DTIBUFF)
        vzzmin    = -50.0
        umin      = -15.0
&end
&mdtag
&end
