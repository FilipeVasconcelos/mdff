! Example 29 : molten NaCl (216 rigid ions, Born-Mayer + Ewald), 1500 K
! step 1 : MD, 20 configurations written in TRAJFF (every 0.2 ps)
! same as mdff23 examples/ex29/config/control_md.s
&controltag
        calc          = 'md'
        lcoulomb      = .true.
        longrange     = 'ewald'
        lbmhftd       = .true.
        cutshortrange = 8.0d0
        cutlongrange  = 8.0d0
        lvnlist       = .true.
        skindiff      = 0.5d0
        posff_data    = 'rnn'
        ltraj         = .true.
        itraj_start   = 2000
        itraj_period  = 100
        itraj_format  = 1
        trajff_data   = 'rnn'
        seed          = 2912
&end
&mdtag
        integrator    = 'nve-vv'
        npas          = 4000
        dt            = 0.002d0
        temp          = 1500.0d0
        nequil        = 2000
        nequil_period = 10
        nprint        = 500
        fprint        = 10
&end
&coulombtag
        lautoES       = .true.
        epsw          = 1e-6
&end
&fieldtag
        mass = 22.98977d0  35.453d0
        qch  =  1.0d0      -1.0d0
&end
&pimtag
&end
! Born-Mayer repulsion A exp(-B r) of Tosi and Fumi, no dispersion
&non_bondedtag
        Abmhftd(1,1) =  424.097d0
        Abmhftd(1,2) = 1256.31d0
        Abmhftd(2,2) = 3488.98d0
        Bbmhftd(1,1) = 3.154574d0
        Bbmhftd(1,2) = 3.154574d0
        Bbmhftd(2,2) = 3.154574d0
&end
