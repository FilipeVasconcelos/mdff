&controltag
        calc         = 'md'
        lcoulomb     = .true.
        longrange    = 'ewald'
        cutlongrange = 5.0d0
        lstatic      = .true.
        posff_data   = 'rvf'
        lreduced     = .true.
        lreducedN    = .false.
&end
&fieldtag
        dip(1,1)   =  1.0
        dip(2,1)   =  1.0
        lwrite_efg = .true.
        lwrite_ef  = .true.
&end
&coulombtag
        kES      = 11 11 11
        alphaES  = 0.8
        doefg    = .true.
        doefield = .true.
&end
&pimtag
&end
&mdtag
&end
