Distribution des EFG dans un BMLJ chargé
========================================

Question : quand la distribution des gradients de champ électrique (EFG) d'un
mélange désordonné de deux charges ponctuelles suit-elle le modèle de Czjzek
(gaussien isotrope) ?

Système : Kob-Andersen A80B20, 1000 particules, densité 1,2, unités réduites,
4 configurations de départ indépendantes, 10 configurations par cas.
Charges q_B = -4 q_A (neutralité), de deux façons :

- charges témoins : elles servent à calculer l'EFG, pas les forces ;
- charges actives : q_A = 0,2 et 0,4 agissent aussi sur la dynamique (Ewald).

L'EFG est toujours calculé avec q_A = 1 et q_B = -4 (unité e / sigma_AA^3), pour
que seule la structure change d'un cas à l'autre. « Trempé » = structure inhérente
(LBFGS) du liquide.

![distributions](efg_distributions.png)

Résultats
---------

| cas | A : P(Vzz>0) | A : <η> | B : P(Vzz>0) | B : <η> |
|---|---|---|---|---|
| modèle de Czjzek | 0,500 | 0,610 | 0,500 | 0,610 |
| espèces mélangées au hasard (positions T = 1) | 0,323 | 0,567 | 0,328 | 0,572 |
| sans charge, T = 3 | 0,279 | 0,543 | 0,309 | 0,563 |
| sans charge, T = 1 | 0,301 | 0,542 | 0,344 | 0,578 |
| sans charge, T = 0,5 | 0,350 | 0,549 | 0,376 | 0,586 |
| sans charge, trempé depuis T = 1 | 0,348 | 0,539 | 0,337 | 0,579 |
| sans charge, trempé depuis T = 0,5 | 0,370 | 0,543 | 0,385 | 0,593 |
| q_A = 0,2, T = 1 | 0,298 | 0,538 | 0,325 | 0,568 |
| q_A = 0,2, trempé depuis T = 1 | 0,346 | 0,531 | 0,344 | 0,577 |
| q_A = 0,4, T = 1 | 0,295 | 0,529 | 0,342 | 0,573 |
| q_A = 0,4, trempé depuis T = 1 | 0,346 | 0,512 | 0,355 | 0,575 |

Erreur statistique (4 départs) : 0,012 au plus sur P, 0,005 au plus sur <η>.
Table complète : `table.txt`, `results.json`.

1. **Aucun cas ne suit le modèle de Czjzek**, même quand les espèces sont
   mélangées au hasard : quelques charges -4 proches dominent la somme. Vzz est
   négatif pour 61 à 72 % des sites, au lieu de 50 %.
2. **L'espèce majoritaire A s'écarte surtout par η.** Un quart des A n'a qu'un B
   en contact ; pour eux Vzz est négatif dans 88 à 97 % des cas (hors mélange au
   hasard) et <η> tombe à 0,37-0,46. C'est le mécanisme décrit par Lines (1981)
   pour F dans FeF3 amorphe.
3. **Les charges actives accentuent cet écart.** Entre q_A = 0 et 0,4, les A à
   deux contacts B passent de 36 à 43 % à T = 1, et <η> baisse. Après trempe, un
   maximum apparaît vers η = 0,2, comme chez Lines (0,2-0,3).
4. **L'espèce minoritaire B s'écarte peu par η, mais nettement par Vzz**
   (asymétrie du signe, queue vers les grandes valeurs). Lines trouvait au
   contraire des signes équilibrés sur Fe.
5. **Le modèle de Czjzek étendu retrouve bien l'environnement local** des A à un
   seul contact : Vzz(0) ajusté à 1-4 % de la contribution exacte du voisin. Le
   bruit gaussien est surestimé de 10 à 25 %, car il absorbe aussi la dispersion
   de la distance A-B. Pour les espèces mélangées au hasard, l'écart sur Vzz(0)
   est plus grand (16 %).

Limites : une seule composition et une seule densité ; charges et géométrie d'un
modèle d'alliage, pas d'un oxyde ; q_A = 0,4 n'est étudié qu'à partir de T = 1.
« En contact » = distance A-B < 1,2.

Fichiers
--------

- `config/` : fichiers de contrôle, départ cubique, mélange des espèces
- `outputs/s<départ>/<cas>/` : contrôles utilisés, OSZIFF, ISTHFF, DTVZZFF,
  DTETAFF, DTIBUFF et les configurations (`TRAJFF.xz`)
- `run` : tout refaire (environ 1 h 15 sur 4 coeurs)
- `run efg` puis `analyse.py` : refaire EFGALL et NMRFF (non versionnés, 100 Mo)
  à partir de `outputs/`, puis la figure et les tables (quelques minutes)

Signe : `lefg_vasp_sign = .true.`, Vzz positif vers une charge positive. L'EFG de
mdff a été comparé à une somme d'Ewald indépendante sur 40 ions : écart maximal
4e-6 pour des composantes allant jusqu'à 15.

Références : M. E. Lines, J. Non-Cryst. Solids 46, 1 (1981) ; G. Czjzek et al.,
Phys. Rev. B 23, 2513 (1981) ; F. Vasconcelos et al., J. Phys.: Condens. Matter
25, 255402 (2013) ; L. Hecht et al., arXiv:2103.01082 (Kob-Andersen chargé).
