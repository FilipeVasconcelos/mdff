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

## Terme de surface {#surface}

La somme d'Ewald suppose le cristal périodique entouré d'un conducteur parfait.
Avec [[lsurf]], il est entouré de vide : c'est une sphère de boîtes, et le dipôle
total de la boîte M = Σ q<sub>i</sub> r<sub>i</sub> + Σ μ<sub>i</sub> ajoute un terme :

<div class="formule">U<sub>surf</sub> = 2π |M|² / 3V , E<sub>surf</sub> = − 4π M / 3V , F<sub>i</sub> = q<sub>i</sub> E<sub>surf</sub></div>

Le champ E<sub>surf</sub> est le même pour tous les ions, il polarise aussi les ions
polarisables. La contrainte suit : τ<sub>αβ</sub> = (U<sub>surf</sub> δ<sub>αβ</sub> − 4π M<sub>α</sub> M<sup>q</sup><sub>β</sub> / 3V) / V,
avec M<sup>q</sup> = Σ q<sub>i</sub> r<sub>i</sub>. M change de q L quand un ion
traverse le bord de la boîte : ce terme sert aux cristaux, pas aux liquides.
L'[exemple ex28](https://github.com/FilipeVasconcelos/mdff/tree/master/examples/ex28)
montre son effet sur la vibration des deux sous-réseaux de NaCl.

{% include mots.html theme="coulomb" groupe="ewald" %}

## Champ électrique

Le gradient du champ est décrit sur la page [Gradients de champ et RMN](rmn.html).

{% include mots.html theme="coulomb" groupe="champ" %}

## Fonctions de Thole

{% include mots.html theme="coulomb" groupe="thole" %}
