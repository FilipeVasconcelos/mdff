---
title: Vibrations
---

Le programme calcule et diagonalise la matrice dynamique de configurations
minimisées, lues dans [ISCFF](fichiers.html#entrees). Ce fichier vient d'une
[optimisation](optimisation.html). Seul le potentiel de
[Lennard-Jones](potentiels.html#lennard-jones) est pris en charge.

Le calcul se choisit par [[calc]].

<div class="note" markdown="1">
La matrice dynamique est celle des dérivées secondes, divisée par
(m<sub>i</sub> m<sub>j</sub>)<sup>1/2</sup>. Les masses sont données par [[mass]] ; elles valent 1
par défaut. Les fréquences sont des pulsations ω, en (eV/u)<sup>1/2</sup>/Å : multiplier par
15,6333 pour obtenir ω/2π en THz. EIGFF contient ω².

VECTFF contient les vecteurs propres e de la matrice dynamique. Le déplacement de l'ion i dans
le mode est e<sub>i</sub>/m<sub>i</sub><sup>1/2</sup>.
</div>

## Réglages généraux

{% include mots.html theme="vibrations" groupe="general" %}

## Bandes et densité d'états de phonons

{% include mots.html theme="vibrations" groupe="phonons" %}

## Trajectoires le long des modes

{% include mots.html theme="vibrations" groupe="modes" %}
