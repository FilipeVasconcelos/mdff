&controltag
        calc         = 'md'
        lcoulomb     = .true.
        longrange    = 'ewald'
        cutlongrange = 5.0d0
        lstatic      = .true.
        posff_data   = 'rvf'
        lreduced     = .true.
        lreducedN    = .false.
        lsurf        = .false.
&end
&fieldtag
        qch        =  1.0 -1.0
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
        min_scf_pol_iter = 3
        max_scf_pol_iter = 200
        conv_tol_ind = 1e-12
        algo_moment_from_pola = 'scf'
        ldip_polar(3) = .true.
        poldip(3,1,1) = 0.1d0
        ldip_polar(4) = .true.
        poldip(4,1,1) = 0.1d0
        poldip(4,2,2) = 0.1d0
        poldip(4,3,3) = 0.1d0
&end
&mdtag
&end
