! Example 29 : electric field gradients of the 20 configurations of TRAJFF
! point charges +-1, Ewald ; distributions of vzz, eta and of the Czjzek components U_i
! same as mdff23 examples/ex29/config/control_efg.s
&controltag
        calc          = 'efg'
        lcoulomb      = .true.
        longrange     = 'ewald'
        cutlongrange  = 8.0d0
        lvnlist       = .true.
        skindiff      = 0.5d0
        trajff_data   = 'rnn'
&end
&mdtag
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
&efgtag
        ncefg     = 20
        lefg_stat = .true.
        vzzmin    = -4.0
        umin      = -2.0
        reseta    = 0.05
        resvzz    = 0.1
        resu      = 0.1
&end
