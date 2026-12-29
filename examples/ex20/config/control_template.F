! ex20 : NaCl rock salt (8 ions), Ewald sum only : Madelung energy
!        same parameters as mdff23 examples/ex20
&controltag
        calc          = 'md'
        lstatic       = .true.
        cutshortrange = 2.5
        cutlongrange  = 2.5
        skindiff      = 1.0d0
        lvnlist       = .true.
        posff_data    = 'rnn'
        lcoulomb      = .true.
        longrange     = 'ewald'
&end
&mdtag
&end
&coulombtag
        lautoES = .true.
        epsw    = __EPSW__
&end
&fieldtag
        !          Na          Cl
        mass = 22.989769d0  35.453d0
        qch  =  1.0d0       -1.0d0
&end
&pimtag
&end
&non_bondedtag
&end
