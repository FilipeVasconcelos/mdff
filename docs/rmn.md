---
title: Gradients de champ électrique et RMN
---

Le gradient du champ électrique sur un noyau fixe son couplage quadrupolaire, que
mesure la RMN. mdff le calcule à partir des charges et des dipôles, par
[somme d'Ewald](coulomb.html).

Le tenseur est diagonalisé et ses composantes rangées dans l'ordre
|V<sub>xx</sub>| ≤ |V<sub>yy</sub>| ≤ |V<sub>zz</sub>|. L'asymétrie est
η = (V<sub>xx</sub> − V<sub>yy</sub>) / V<sub>zz</sub>. Les tenseurs sont écrits dans
[EFGALL](fichiers.html#sorties), les composantes et η dans NMRFF, en V/Å².

Il y a deux façons de faire : pendant un calcul statique ou une dynamique, avec
[[doefg]], ou après coup sur une trajectoire, avec [[calc]] = `'efg'`.

## Calcul du gradient

{% include mots.html theme="rmn" groupe="calcul" %}

## Sur une trajectoire

{% include mots.html theme="rmn" groupe="trajectoire" %}

## Distributions

Avec [[lefg_stat]], les distributions de V<sub>zz</sub> (DTVZZFF), de η (DTETAFF) et
des cinq composantes U<sub>i</sub> de Czjzek (DTIBUFF) sont écrites pour l'ensemble
des ions puis pour chaque type, normées à 1 :

U<sub>1</sub> = V<sub>zz</sub>/2, U<sub>2</sub> = V<sub>xz</sub>/√3,
U<sub>3</sub> = V<sub>yz</sub>/√3, U<sub>4</sub> = V<sub>xy</sub>/√3,
U<sub>5</sub> = (V<sub>xx</sub> − V<sub>yy</sub>)/(2√3),

calculées dans le repère de la boîte. Dans un système désordonné, le gradient est
une somme de nombreuses contributions aléatoires : les U<sub>i</sub> sont alors des
gaussiennes indépendantes de même largeur (modèle de Czjzek), et η suit la loi
p(η) = 3η(1 − η²/9)/(1 + η²/3)<sup>5/2</sup>, de moyenne 0,61. L'[exemple ex29](https://github.com/FilipeVasconcelos/mdff/tree/master/examples/ex29) le
vérifie sur NaCl fondu.

{% include mots.html theme="rmn" groupe="distributions" %}
