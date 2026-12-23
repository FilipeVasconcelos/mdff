mdff
====

This code perform molecular dynamics simulation with simple non-bonding potentials 
( Lennard-jones, Buckingham, Morse, Born-Mayer-Huggins, Coulombic, Polarizable Ion )

Thermostat NVT Molecular Dynamics : CSVR, Nose Hoover, Nose Hoover Chain

Documentation
-------------

[Mots-clés, unités, valeurs par défaut et fichiers](https://filipevasconcelos.github.io/mdff/)
(sources dans le dossier `docs/`).

Algorithmes tels qu'ils sont programmés, avec leurs références :
[doc/mdff.pdf](doc/mdff.pdf). À recompiler après une modification de `doc/mdff.tex`
(`cd doc ; pdflatex mdff ; bibtex mdff ; pdflatex mdff ; pdflatex mdff`).

Installation des dépendances (Ubuntu / Debian)
----------------------------------------------

    ./install_deps.sh --gnu     # gfortran + OpenMPI + LAPACK + FFTW3
    ./install_deps.sh --intel   # Intel oneAPI : ifx + Intel MPI + MKL
    ./install_deps.sh --ifort   # Intel oneAPI 2024.2 : ifort + Intel MPI + MKL

Voir l'en-tête du script pour la commande `make` correspondante.
