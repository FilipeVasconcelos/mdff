---
title: Composition d'un système
---

Avec [[calc]] = `'stochio'`, mdff calcule le nombre d'ions de chaque type et la taille de
la boîte à partir d'une composition et d'une masse volumique. Les mots-clés vont dans la section
[`&stochiotag`](syntaxe.html#sections).

```
&controltag
  calc         = 'stochio'
&end
&stochiotag
  sio2         = 70.0
  na2o         = 30.0
  density      = 2.5
  target_nions = 300
&end
```

## Composition

{% include mots.html theme="stochio" groupe="composition" %}

## Taille

{% include mots.html theme="stochio" groupe="boite" %}
