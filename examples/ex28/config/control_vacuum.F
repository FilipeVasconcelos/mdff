! Example 28 : NaCl (rigid ions, Born-Mayer + Ewald), Na sublattice shifted by 0.05 A
! NVE from rest : oscillation of the two sublattices (uniform TO mode)
! boundary : vacuum (sphere of cells in vacuum) : surface term on
! same as mdff23 examples/ex28/config/control_vacuum.s
&controltag
        calc          = 'md'
        lcoulomb      = .true.
        longrange     = 'ewald'
        lsurf         = .true.
        lbmhftd       = .true.
        cutshortrange = 7.5d0
        cutlongrange  = 7.5d0
        lvnlist       = .true.
        skindiff      = 0.5d0
        posff_data    = 'rvn'
&end
&mdtag
        integrator    = 'nve-vv'
        npas          = 1000
        dt            = 0.001d0
        temp          = 0.0d0
        nequil        = 0
        nprint        = 1000
        fprint        = 1
&end
&coulombtag
        lautoES       = .true.
        epsw          = 1e-6
&end
&fieldtag
        !          Na          Cl
        mass = 22.98977d0  35.453d0
        qch  =  1.0d0      -1.0d0
&end
&pimtag
&end
&non_bondedtag
        ! Born-Mayer repulsion A exp(-B r) of Tosi and Fumi (rho = 0.317 A), no dispersion
        Abmhftd(1,1) =  424.097d0
        Abmhftd(1,2) = 1256.31d0
        Abmhftd(2,2) = 3488.98d0
        Bbmhftd(1,1) = 3.154574d0
        Bbmhftd(1,2) = 3.154574d0
        Bbmhftd(2,2) = 3.154574d0
&end
