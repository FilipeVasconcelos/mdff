mdff
====

This code perform molecular dynamics simulation with simple non-bonding potentials 
( Lennard-jones, Buckingham, Morse, Born-Huggins-Meyer, Coulombic, Polarizable Ion )

Thermostat NVT Molecular Dynamics : CSVR, Nose Hoover, Nose Hoover Chain

Installation des dépendances (Ubuntu / Debian)
----------------------------------------------

    ./install_deps.sh --gnu     # gfortran + OpenMPI + LAPACK + FFTW3
    ./install_deps.sh --intel   # Intel oneAPI : ifx + Intel MPI + MKL
    ./install_deps.sh --ifort   # Intel oneAPI 2024.2 : ifort + Intel MPI + MKL

Voir l'en-tête du script pour la commande `make` correspondante.
