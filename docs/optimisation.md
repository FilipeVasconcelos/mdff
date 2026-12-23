---
title: Optimisation
---

L'optimisation cherche le minimum d'énergie de configurations. Elle lit
[TRAJFF](fichiers.html#entrees), pas POSFF : pour une seule configuration, copier POSFF
sous le nom TRAJFF. Les configurations minimisées sont écrites dans ISCFF, que la page
[Vibrations](vibrations.html) utilise ensuite.

Elle se lance avec [[calc]] = `'opt'`.

## Méthode

{% include mots.html theme="optimisation" groupe="methode" %}

## Configurations

{% include mots.html theme="optimisation" groupe="configurations" %}

## Affichage et trajectoire

{% include mots.html theme="optimisation" groupe="sorties" %}
