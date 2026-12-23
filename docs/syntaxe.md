---
title: Fichier de contrôle
---

Le fichier de contrôle contient les paramètres du calcul. Son nom est donné en
argument au programme.

## Des sections Fortran {#sections}

```
mdff.x control.F
```

Les paramètres sont rangés dans des sections (des *namelists* Fortran) qui
commencent par `&nom` et finissent par `&end` :

```
&mdtag
  integrator = 'nvt-nhcn'     ! commentaire
  dt         = 0.001
&end
&fieldtag
  mass       = 15.999 28.084
&end
```

- Les majuscules et les minuscules sont équivalentes dans les noms. Les textes se
  mettent entre apostrophes, les logiques s'écrivent `.true.` et `.false.`.
- `!` commence un commentaire. Le texte situé hors des sections est ignoré.
- L'ordre des sections et celui des mots-clés est libre.
- Un mot-clé inconnu, ou placé dans la mauvaise section, arrête le programme avec
  le message `wrong tag`.
- Les types d'ions sont numérotés à partir de 1, dans l'ordre de
  [POSFF](fichiers.html#format). On peut remplir un tableau élément par élément,
  `sigmalj(1,2) = 3.4`, ou d'un coup, `mass = 15.999 28.084`. Il peut y avoir
  16 types au plus.

Une section nécessaire au calcul doit être présente, même vide :

| Section | Contenu | Nécessaire pour |
|---|---|---|
| `&controltag` | [type de calcul, interactions, fichiers](calcul.html) | tous les calculs |
| `&fieldtag` | [masses](potentiels.html), [charges](coulomb.html) | tous les calculs avec interactions |
| `&mdtag` | [dynamique](dynamique.html) | [[calc]] = `'md'` |
| `&non_bondedtag` | [potentiels à courte portée](potentiels.html) | [[lnmlj]], [[lbmhft]], [[lbmhftd]], [[lmorse]] |
| `&coulombtag` | [somme d'Ewald](coulomb.html) | [[lcoulomb]] |
| `&pimtag` | [ions polarisables](pim.html) | [[lcoulomb]], même sans ion polarisable |
| `&opttag` | [optimisation](optimisation.html) | [[calc]] = `'opt'` |
| `&vibtag` | [vibrations](vibrations.html) | [[calc]] = `'vib'` et ses variantes |
| `&efgtag` | [gradients de champ](rmn.html) | [[calc]] = `'efg'` |
| `&grtag` | [g(r)](analyse.html) | [[calc]] = `'gr'` |
| `&msdtag` | [déplacement quadratique moyen](analyse.html) | [[lmsd]] |
| `&vacftag` | [autocorrélation des vitesses](analyse.html) | [[lvacf]] |
| `&vois1tag` | [premiers voisins](analyse.html) | [[calc]] = `'vois1'` |
| `&stochiotag` | [composition](stochio.html) | [[calc]] = `'stochio'` |
