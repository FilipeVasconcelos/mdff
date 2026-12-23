! Example 30 : first neighbours, solid angle nearest neighbours (SANN, no parameter)
! candidates within 0.75 cutshortrange
! same as mdff23 examples/ex30/config/control_sann.s
&controltag
        calc          = 'vois1'
        cutshortrange = 8.0d0
        trajff_data   = 'rnn'
&end
&vois1tag
        vois1algo     = 'sann'
        nconf         = 20
        nbmax         = 20
&end
