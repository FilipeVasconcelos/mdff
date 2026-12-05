&controltag
        calc         = 'md'
        lcoulomb     = .true.
        longrange    = 'ewald'
        cutlongrange = 5.0d0
        lstatic      = .true.
        posff_data   = 'rvf'
&end
&fieldtag
        qch        =  0.1 -0.8
        lwrite_efg = .true.
        lwrite_ef  = .true.
        lefg_vasp_sign = .true.     ! NMRFF with the sign convention of VASP / GULP
&end
&coulombtag
        lautoES  = .true.
        epsw     = 1e-12
        doefg    = .true.
        doefield = .true.
&end
&pimtag
&end
&mdtag
&end
