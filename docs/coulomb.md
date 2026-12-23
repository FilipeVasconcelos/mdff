---
title: Coulomb et somme d'Ewald
---

Les interactions coulombiennes sont activées par [[lcoulomb]]. Le réglage courant
tient en trois mots-clés, plus les charges :

```
&controltag
  lcoulomb     = .true.
  cutlongrange = 8.0
&end
&coulombtag
  lautoES      = .true.
  epsw         = 1e-6
&end
&fieldtag
  qch          = -2.0 4.0
&end
&pimtag
&end
```

(extrait : il faut aussi les autres mots-clés du calcul)

## Charges, dipôles et quadrupôles

{% include mots.html theme="coulomb" groupe="moments" %}

## Somme d'Ewald

La somme est partagée en une partie directe, coupée à [[cutlongrange]], et une
partie dans l'espace réciproque. Avec [[lautoES]], le programme choisit ce partage
lui-même. Un rayon [[cutlongrange]] plus grand allège l'espace réciproque et
alourdit l'espace direct.

{% include mots.html theme="coulomb" groupe="ewald" %}

## Champ électrique

Le gradient du champ est décrit sur la page [Gradients de champ et RMN](rmn.html).

{% include mots.html theme="coulomb" groupe="champ" %}

## Fonctions de Thole

{% include mots.html theme="coulomb" groupe="thole" %}
