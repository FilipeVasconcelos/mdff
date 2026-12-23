! Example 30 : radial distribution functions of the 20 configurations of TRAJFF
! same as mdff23 examples/ex30/config/control_gr.s
&controltag
        calc          = 'gr'
        trajff_data   = 'rnn'
&end
&grtag
        resg  = 0.05d0
        nconf = 20
&end
