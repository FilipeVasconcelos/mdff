&controltag
        calc          = 'md'
        cutshortrange = __CUTOFF_SR__
        cutlongrange  = __CUTOFF_LR__
        skindiff      = 0.1d0
        lvnlist       = .true.
        lwrite_restart= __RESTART__
        posff_data    = __DATA__ 
        lbmhftd       = .true.
        lcoulomb      = .true.
        ltraj         = __LTRAJ__ 
        itraj_start   = 0 
        itraj_period  = __ITRAJ_PERIOD__
&end

&mdtag
        integrator    = __INTEGRATOR__ 
        npas          = __NPAS__
        dt            = __DT__
        nprint        = __NPRINT__
        fprint        = __FPRINT__

        !INCLUDE <thermostat>
        !INCLUDE <barostat>
        !INCLUDE <rescaling>

&end

&coulombtag
        ! ewald summation
        lautoES       = .true.
        epsw          = 1.e-6
&end

&fieldtag
        !INCLUDE <IONS.POT>
&end

&pimtag
        ! scf induced dipole convergence criteria
        min_scf_pol_iter = 6
        max_scf_pol_iter = 6
        conv_tol_ind     = 1e-4

        !INCLUDE <PIM.POT>
&end

&non_bondedtag
        !INCLUDE <BMHFTD.POT>  
&end
