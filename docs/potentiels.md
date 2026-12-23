---
title: Potentiels à courte portée
---

Le potentiel est choisi par [[lnmlj]], [[lbmhft]] ou [[lbmhftd]], et coupé au rayon
[[cutshortrange]]. Les paramètres vont dans la section
[`&non_bondedtag`](syntaxe.html#sections). Les charges sont décrites sur la page
[Coulomb et Ewald](coulomb.html).

Pour deux types d'ions, par exemple O et Si, un paramètre de paire s'écrit :

```
Abmhftd(1,1) = 1388.773    ! O-O
Abmhftd(1,2) = 18003.7572  ! O-Si
Abmhftd(2,2) = 0.0         ! Si-Si
```

## Masses et troncature

{% include mots.html theme="potentiels" groupe="ions" %}

## Lennard-Jones {#lennard-jones}

<div class="formule">V(r) = ε / (q − p) · [ p (σ*/r)<sup>q</sup> − q (σ*/r)<sup>p</sup> ], avec σ* = 2<sup>1/6</sup> σ</div>

Le minimum vaut −ε, à la distance σ*. Avec les exposants par défaut, 12 et 6, on
retrouve la forme habituelle 4ε [ (σ/r)<sup>12</sup> − (σ/r)<sup>6</sup> ].

{% include mots.html theme="potentiels" groupe="lj" %}

## Born-Mayer-Huggins-Fumi-Tosi, BKS et CHIK {#bmhft}

<div class="formule">V(r) = A e<sup>−B r</sup> − f<sub>6</sub>(r) C / r<sup>6</sup> − f<sub>8</sub>(r) D / r<sup>8</sup> + D24 / r<sup>24</sup></div>

Avec [[lbmhft]], f<sub>6</sub> = f<sub>8</sub> = 1. Avec [[lbmhftd]], la dispersion est amortie
à courte distance par les fonctions de Tang et Toennies :

<div class="formule">f<sub>n</sub>(r) = 1 − e<sup>−b r</sup> Σ<sub>k=0…n</sub> (b r)<sup>k</sup> / k!</div>

BKS correspond à D = 0 et D24 = 0. CHIK ajoute le terme D24 et le lissage
[[lsmooth_bmhft]], qui remplace V(r) par :

<div class="formule">V<sub>s</sub>(r) = [ V(r) − V(r<sub>c</sub>) ] · exp( −γ² / (r − r<sub>c</sub>)² )</div>

L'[exemple ex27](https://github.com/FilipeVasconcelos/mdff/tree/master/examples/ex27)
donne les paramètres CHIK de la silice.

{% include mots.html theme="potentiels" groupe="bmhft" %}

## Morse {#morse}

<div class="formule">V(r) = ε e<sup>−2ρ (r − σ)</sup> − 2 ε e<sup>−ρ (r − σ)</sup></div>

Le potentiel est coupé à [[cutshortrange]] sans décalage. L'[exemple ex26](https://github.com/FilipeVasconcelos/mdff/tree/master/examples/ex26)
l'applique au cuivre, avec les paramètres de Girifalco et Weizer.

{% include mots.html theme="potentiels" groupe="morse" %}
