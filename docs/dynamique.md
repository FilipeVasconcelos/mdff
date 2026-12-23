---
title: Dynamique moléculaire
---

Ces mots-clés servent avec [[calc]] = `'md'`. Ils vont dans la section
[`&mdtag`](syntaxe.html#sections), sauf [[lcsvr]].

## Intégration

{% include mots.html theme="dynamique" groupe="integration" %}

## Température et équilibration

Au départ, les vitesses sont tirées au hasard selon [[setvel]], à la température
[[temp]]. Pendant les [[nequil]] premiers pas, elles sont renormalisées. Ensuite,
seul l'intégrateur choisi agit.

{% include mots.html theme="dynamique" groupe="temperature" %}

## Chaînes de Nosé-Hoover {#nose-hoover}

{% include mots.html theme="dynamique" groupe="nosehoover" %}

## Pression

{% include mots.html theme="dynamique" groupe="pression" %}

## Affichage et sauvegarde

La trajectoire se règle sur la page [Fichiers et formats](fichiers.html#écriture-de-la-trajectoire).

{% include mots.html theme="dynamique" groupe="sorties" %}
