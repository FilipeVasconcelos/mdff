&controltag
        calc          = 'md'
        cutshortrange = 6.5
        cutlongrange  = 8.0
        skindiff      = 0.3d0
        lcsvr         = .false.
        lvnlist       = .true.
        lwrite_restart= .false.
        posff_data    = 'rvf' 
        lbmhft        = .true.
        lcoulomb      = .true.
        ltraj         = .true.
        itraj_start   = 0
        itraj_period  = @TPRINT@ 
        seed          = @SEED@
&end

&mdtag
        integrator    = 'npt-nhcnp'
        npas          = @NPAS@
        dt            = 0.0016
        press         = 0.0
        nhc_n         = 3
        nhc_yosh_order= 3
        nhc_mults     = 2
        timesca_thermo= 0.5
        timesca_baro  = 1.0
        nprint        = 10 
        fprint        = 10

        temp          = @TEMP@
&end
&coulombtag
        ! ewald summation
        lautoES       = .true.
        epsw          = 1.e-5
&end

&fieldtag
        !         O      Si 
        mass=15.99994d0 28.084d0
        !         O       Si
        qch= -0.955209d0 1.910418d0
&end
&pimtag
&end
&non_bondedtag
        ! CHIK (Carre, Horbach, Ispas, Kob, EPL 82, 17001 (2008))
        ! V = A exp(-B r) - C / r^6 + D24 / r^24, shifted and smoothed at rc = 6.5 A
        ! V_s = ( V(r) - V(rc) ) exp ( - gamma2 / ( r - rc )^2 ), gamma2 = 0.05 A^2
        ! (Carre, Ispas, Horbach, Kob, Comput. Mater. Sci. 124, 323 (2016))
        lsmooth_bmhft = .true.
        gamma2_bmhft  = 0.05
        ! O-O
        Abmhftd(1,1)  = 659.595398
        Bbmhftd(1,1)  = 2.590066
        Cbmhftd(1,1)  = 26.836679
        D24bmhft(1,1) = 113.0
        ! O-Si
        Abmhftd(1,2)  = 27029.419922
        Bbmhftd(1,2)  = 5.158606
        Cbmhftd(1,2)  = 148.099091
        D24bmhft(1,2) = 29.0
        ! Si-Si
        Abmhftd(2,2)  = 3150.462646
        Bbmhftd(2,2)  = 2.851451
        Cbmhftd(2,2)  = 626.751953
        D24bmhft(2,2) = 3423200.0
&end
