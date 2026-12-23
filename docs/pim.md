---
title: Ions polarisables (PIM)
---

Dans le modèle PIM (*polarizable ion model*), chaque ion polarisable porte un dipôle
induit par le champ des autres ions :

<div class="formule">μ<sub>i</sub> = α<sub>i</sub> · E<sub>i</sub>( charges, dipôles )</div>

Comme le champ dépend des dipôles, l'équation est résolue à chaque pas de façon
auto-cohérente. Le modèle demande [[lcoulomb]]. Les mots-clés vont dans la
section [`&pimtag`](syntaxe.html#sections).

Exemple pour la silice, avec un oxygène (type 1) polarisable et l'amortissement entre
oxygène et silicium :

```
&pimtag
  ldip_polar(1)       = .true.
  poldip(1,1,1)       = 1.59150
  poldip(1,2,2)       = 1.59150
  poldip(1,3,3)       = 1.59150
  ldip_damping(1,1,2) = .true.
  pol_damp_b(1,1,2)   = 3.66480
  pol_damp_c(1,1,2)   = 1.44589
  pol_damp_k(1,1,2)   = 4
  algo_moment_from_pola = 'scf_kO_precond'
  conv_tol_ind        = 1e-6
  extrapolate_order   = 4
&end
```

## Polarisabilités

{% include mots.html theme="pim" groupe="polarisabilites" %}

## Amortissement à courte portée

À courte distance, les nuages électroniques se recouvrent et le champ de la charge
d'un voisin est multiplié par :

<div class="formule">f(r) = 1 − c e<sup>−b r</sup> Σ<sub>n=0…k</sub> (b r)<sup>n</sup> / n!</div>

{% include mots.html theme="pim" groupe="amortissement" %}

## Auto-cohérence

{% include mots.html theme="pim" groupe="autocoherence" %}

## Centres de Wannier

mdff peut lire les centres de Wannier d'un calcul de structure électronique comme un
type d'ion supplémentaire de [POSFF](fichiers.html#format), et en déduire les dipôles
des ions. Voir aussi l'[exemple ex22](https://github.com/FilipeVasconcelos/mdff/tree/master/examples/ex22),
qui ajuste un potentiel PIM sur des dipôles de Wannier calculés avec CP2K.

{% include mots.html theme="pim" groupe="wannier" %}
