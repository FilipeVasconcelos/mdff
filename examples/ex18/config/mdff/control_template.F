&controltag
        calc          = 'md'
        lstatic       = .true.
        cutshortrange = __RCUT__
        cutlongrange  = __RCUT__
        skindiff      = 1.0d0
        lvnlist       = .false.
        posff_data    = 'rnn'
        lbmhft        = __BMHFT__
        lbmhftd       = __BMHFTD__
        lcoulomb      = __COUL__
        longrange     = 'ewald'
&end
&mdtag
&end
&fieldtag
        lwrite_dip    = __PIM__     ! induced dipoles written to DIPFF (with PIM only)
        !         O         Si
        mass = 15.99994d0  28.084d0
        !INCLUDE <IONS.POT>
&end
&non_bondedtag
        ctrunc = 'notrunc'
        !INCLUDE <BMHFTD.POT>
        !INCLUDE <BMHFT.POT>
&end
&coulombtag
        lautoES = .true.
        epsw    = __EPSW__
&end
&pimtag
        algo_moment_from_pola = 'scf_kO_precond'
        omegakO           = 0.7
        conv_tol_ind      = __CONV_SCF__
        algo_ext_dipole   = 'aspc'
        extrapolate_order = 2
        min_scf_pol_iter  = 10
        max_scf_pol_iter  = 100
        !INCLUDE <PIM.POT>
        !INCLUDE <PIMD.POT>
&end
