mdff
====

This code perform molecular dynamics simulation with simple non-bonding potentials 
( Lennard-jones, Buckingham, Morse, Born-Mayer-Huggins, Coulombic, Polarizable Ion )

Thermostat NVT Molecular Dynamics : CSVR, Nose Hoover, Nose Hoover Chain

Documentation
-------------

[Mots-clés, unités, valeurs par défaut et fichiers](https://filipevasconcelos.github.io/mdff23/),
pour mdff et mdff23. Les sources sont dans le dossier `docs/` de
[mdff23](https://github.com/FilipeVasconcelos/mdff23/tree/main/docs).
Elle remplace `doc/mdff.tex`, dont une partie des mots-clés a changé de nom.

Installation des dépendances (Ubuntu / Debian)
----------------------------------------------

    ./install_deps.sh --gnu     # gfortran + OpenMPI + LAPACK + FFTW3
    ./install_deps.sh --intel   # Intel oneAPI : ifx + Intel MPI + MKL
    ./install_deps.sh --ifort   # Intel oneAPI 2024.2 : ifort + Intel MPI + MKL

Voir l'en-tête du script pour la commande `make` correspondante.
