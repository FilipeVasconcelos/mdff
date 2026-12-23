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

{% include mots.html theme="rmn" groupe="distributions" %}
