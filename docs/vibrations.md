---
title: Vibrations
---

Le programme calcule et diagonalise la matrice dynamique de configurations
minimisées, lues dans [ISCFF](fichiers.html#entrees). Ce fichier vient d'une
[optimisation](optimisation.html). Seul le potentiel de
[Lennard-Jones](potentiels.html#lennard-jones) est pris en charge.

Le calcul se choisit par [[calc]].

<div class="note" markdown="1">
Les fréquences écrites sont les racines carrées des valeurs propres de la matrice des
dérivées secondes, en (eV/Å²)<sup>1/2</sup>. Les masses n'y entrent pas : pour un seul type
d'atome, diviser par la racine de la masse pour obtenir une pulsation.
</div>

## Réglages généraux

{% include mots.html theme="vibrations" groupe="general" %}

## Bandes et densité d'états de phonons

{% include mots.html theme="vibrations" groupe="phonons" %}

## Trajectoires le long des modes

{% include mots.html theme="vibrations" groupe="modes" %}
