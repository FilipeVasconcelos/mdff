! Example 30 : first neighbours, fixed distance
! Na-Cl pairs closer than 4.0 A (first minimum of g_NaCl) ; Na-Na and Cl-Cl excluded (0.5 A)
! same as mdff23 examples/ex30/config/control_fixed.s
&controltag
        calc          = 'vois1'
        trajff_data   = 'rnn'
&end
&vois1tag
        vois1algo     = 'fixed'
        nconf         = 20
        nbmax         = 20
        cutvois1(1,1) = 0.5d0
        cutvois1(1,2) = 4.0d0
        cutvois1(2,2) = 0.5d0
&end
