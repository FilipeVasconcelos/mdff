Distribution des EFG dans un mélange A_xB_(1-x) de charges ponctuelles
======================================================================

Question : quand la distribution des gradients de champ électrique (EFG) d'un
mélange désordonné de deux charges ponctuelles suit-elle le modèle de Czjzek
(gaussien isotrope), et comment dépend-elle de T, de la densité et de x ?

Structure et EFG sont découplés : les charges sont des témoins, elles servent à
calculer l'EFG mais n'agissent jamais sur les forces.

Configurations
--------------

Potentiel de Kob-Andersen (BMLJ), 1000 particules, unités réduites, ensemble NVT
(thermostat CSVR), 4 départs indépendants, x = 0,9, 0,8, 0,7, 0,6 et 0,5.

1. Réseau cubique simple avec espèces tirées au hasard, fondu à T = 3.
2. À rho = 1,2 : T = 3 puis 1 ; T = 0,7 et T = 0,5 partent chacune de T = 1. À
   chaque température, équilibrage puis production.
3. À rho = 1,0 et 1,3 (x = 0,8 et 0,5) : fusion à T = 3 puis T = 1.
4. « Trempé » : structures inhérentes (minimisation LBFGS) du liquide.
5. « Mélangé » : positions du liquide à T = 1, espèces redistribuées au hasard.

| étape | équilibrage | production |
|---|---|---|
| T = 3 | 40 | 100 |
| T = 1 et 0,7 | 80 (200 pour rho = 1,0 et 1,3) | 200 |
| T = 0,5 | 600 | 600 |

(durées en unités réduites, pas de 0,002 à T = 3 et 0,004 ensuite)

2000 configurations par cas (4 x 500), 200 pour les structures trempées. Charges
neutres : q_A = 1, q_B = -x/(1-x). L'EFG est linéaire dans les charges : la
contribution de B seul est calculée à part, ce qui donne n'importe quel rapport
q_B/q_A sur les mêmes structures.

Pour x = 0,8 et 0,5, les liquides de `outputs/` prolongent une première série plus
courte (graines 11 à 14) ; les structures trempées et le 50:50 à T = 0,5 viennent de
cette première série (graines 1 à 4). `run` fait tout d'un seul tenant : résultats
équivalents statistiquement, pas identiques.

Résultats
---------

P = P(Vzz > 0). sigma = largeur du modèle de Czjzek, tirée de <Vzz^2 (1 + eta^2/3)>.

| T = 1, rho = 1,2 | A : P | A : <η> | A : sigma | B : P | B : <η> | B : sigma |
|---|---|---|---|---|---|---|
| modèle de Czjzek | 0,500 | 0,610 | | 0,500 | 0,610 | |
| 90:10 | 0,226 | 0,478 | 5,45 | 0,302 | 0,556 | 3,05 |
| 80:20 | 0,308 | 0,545 | 3,19 | 0,342 | 0,577 | 1,98 |
| 70:30 | 0,389 | 0,590 | 2,13 | 0,353 | 0,585 | 1,55 |
| 60:40 | 0,445 | 0,605 | 1,50 | 0,392 | 0,597 | 1,31 |
| 50:50 | 0,486 | 0,609 | 1,08 | 0,446 | 0,606 | 1,15 |

| T = 1 | voisins B par A | 0 B | 1 B | 2 B | 3 B et plus |
|---|---|---|---|---|---|
| 90:10 | 1,0 | 34 % | 41 % | 20 % | 5 % |
| 80:20 | 2,0 | 7 % | 26 % | 35 % | 32 % |
| 70:30 | 3,1 | 1 % | 7 % | 22 % | 70 % |
| 60:40 | 4,3 | < 1 % | 1 % | 6 % | 92 % |
| 50:50 | 5,4 | < 1 % | < 1 % | 1 % | 99 % |

1. **L'écart au modèle de Czjzek grandit avec x, sans seuil net.** À 50:50 le liquide
   le suit presque ; à 60:40, P(η) de A n'a pratiquement pas bougé ; l'écart est net
   à 70:30 et très fort à 90:10.
2. **Il vient des A qui ont peu de voisins B** (A-B < 1,2). Avec un seul voisin B, Vzz
   est presque toujours négatif et η faible. Sans voisin B, l'EFG est petit.
3. **Double pic de Vzz pour A.** À 80:20 (épaulement) et surtout à 90:10 (quatre pics),
   les petits pics près de zéro sont les A sans voisin B, les grands les autres.
4. **À 90:10, P(η) de A a son maximum vers 0,2**, comme Lines (1981) pour F dans FeF3
   amorphe (0,2 à 0,3), et pour la même raison : un seul contact domine.
5. **Rapport de charges ou structure ?** À structure fixée (T = 1), passer à
   q_B/q_A = -1 ne ramène <η> de A qu'à 0,535 à 90:10 et 0,571 à 80:20. Sur les
   structures 50:50 avec -8, il reste à 0,607. Le nombre de voisins compte d'abord,
   les charges inégales amplifient.

![composition](fig_composition.png)
![voisins](fig_voisins.png)
![rapport de charges](fig_charges.png)

### Température

| rho = 1,2 | A : P | A : <η> | A : sigma | B : P | B : <η> | B : sigma |
|---|---|---|---|---|---|---|
| 90:10, mélangé | 0,240 | 0,520 | 4,65 | 0,238 | 0,519 | 4,63 |
| 90:10, T = 3 | 0,219 | 0,484 | 5,64 | 0,285 | 0,543 | 3,71 |
| 90:10, T = 1 | 0,226 | 0,478 | 5,45 | 0,302 | 0,556 | 3,05 |
| 90:10, T = 0,7 | 0,219 | 0,464 | 5,43 | 0,314 | 0,564 | 2,74 |
| 90:10, T = 0,5 | 0,246 | 0,485 | 5,36 | 0,324 | 0,572 | 2,89 |
| 90:10, trempé depuis T = 1 | 0,237 | 0,468 | 5,39 | 0,295 | 0,556 | 2,94 |
| 90:10, trempé depuis T = 0,5 | 0,249 | 0,479 | 5,32 | 0,320 | 0,577 | 2,84 |
| 80:20, mélangé | 0,326 | 0,570 | 3,19 | 0,326 | 0,569 | 3,19 |
| 80:20, T = 3 | 0,280 | 0,542 | 3,42 | 0,310 | 0,565 | 2,51 |
| 80:20, T = 1 | 0,308 | 0,545 | 3,19 | 0,342 | 0,577 | 1,98 |
| 80:20, T = 0,7 | 0,322 | 0,547 | 3,13 | 0,355 | 0,582 | 1,80 |
| 80:20, T = 0,5 | 0,345 | 0,547 | 3,06 | 0,374 | 0,590 | 1,67 |
| 80:20, trempé depuis T = 1 | 0,346 | 0,538 | 3,08 | 0,346 | 0,579 | 1,80 |
| 80:20, trempé depuis T = 0,5 | 0,363 | 0,543 | 3,00 | 0,375 | 0,587 | 1,63 |
| 70:30, mélangé | 0,396 | 0,593 | 2,49 | 0,397 | 0,593 | 2,48 |
| 70:30, T = 3 | 0,355 | 0,581 | 2,37 | 0,346 | 0,584 | 1,97 |
| 70:30, T = 1 | 0,389 | 0,590 | 2,13 | 0,353 | 0,585 | 1,55 |
| 70:30, T = 0,7 | 0,404 | 0,593 | 2,06 | 0,362 | 0,588 | 1,43 |
| 70:30, T = 0,5 | 0,417 | 0,595 | 1,98 | 0,375 | 0,591 | 1,31 |
| 70:30, trempé depuis T = 1 | 0,448 | 0,594 | 1,96 | 0,370 | 0,590 | 1,30 |
| 70:30, trempé depuis T = 0,5 | 0,449 | 0,594 | 1,92 | 0,378 | 0,590 | 1,22 |
| 60:40, mélangé | 0,451 | 0,605 | 2,02 | 0,452 | 0,605 | 2,02 |
| 60:40, T = 3 | 0,417 | 0,600 | 1,73 | 0,400 | 0,599 | 1,64 |
| 60:40, T = 1 | 0,445 | 0,605 | 1,50 | 0,392 | 0,597 | 1,31 |
| 60:40, T = 0,7 | 0,456 | 0,606 | 1,42 | 0,395 | 0,597 | 1,20 |
| 60:40, T = 0,5 | 0,479 | 0,607 | 1,34 | 0,402 | 0,600 | 1,10 |
| 60:40, trempé depuis T = 1 | 0,510 | 0,607 | 1,37 | 0,402 | 0,597 | 1,12 |
| 60:40, trempé depuis T = 0,5 | 0,512 | 0,606 | 1,33 | 0,399 | 0,595 | 1,06 |
| 50:50, mélangé | 0,500 | 0,608 | 1,66 | 0,500 | 0,608 | 1,66 |
| 50:50, T = 3 | 0,467 | 0,608 | 1,29 | 0,462 | 0,608 | 1,41 |
| 50:50, T = 1 | 0,486 | 0,609 | 1,08 | 0,446 | 0,606 | 1,15 |
| 50:50, T = 0,7 | 0,495 | 0,609 | 1,00 | 0,439 | 0,605 | 1,05 |
| 50:50, trempé depuis T = 1 | 0,532 | 0,607 | 0,92 | 0,435 | 0,605 | 0,94 |

En refroidissant, sigma baisse et, de 80:20 à 60:40, les signes de Vzz de A se
rééquilibrent en partie. La forme de P(η) change peu.

![température](fig_temperature.png)

### Densité

| T = 1 | A : P | A : <η> | A : sigma | B : P | B : <η> | B : sigma |
|---|---|---|---|---|---|---|
| 80:20, rho = 1,0 | 0,284 | 0,539 | 2,88 | 0,323 | 0,570 | 1,98 |
| 80:20, rho = 1,2 | 0,308 | 0,545 | 3,19 | 0,342 | 0,577 | 1,98 |
| 80:20, rho = 1,3 | 0,322 | 0,547 | 3,35 | 0,354 | 0,582 | 1,94 |
| 50:50, rho = 1,0 | 0,471 | 0,608 | 1,04 | 0,460 | 0,608 | 1,12 |
| 50:50, rho = 1,2 | 0,486 | 0,609 | 1,08 | 0,446 | 0,606 | 1,15 |
| 50:50, rho = 1,3 | 0,494 | 0,609 | 1,09 | 0,440 | 0,605 | 1,15 |

![densité](fig_densite.png)

L'effet est faible et va dans le même sens qu'un refroidissement.

### Modèle de Czjzek étendu (x = 0,9, 0,8 et 0,7, T = 1)

Le modèle étendu ajoute à un tenseur local fixe un bruit gaussien isotrope. Peut-il
décrire les A ? Part des sites mal placés dans la distribution (Vzz / η) :

| modèle | 90:10 | 80:20 | 70:30 |
|---|---|---|---|
| Czjzek | 44 % / 23 % | 21 % / 11 % | 11 % / 4 % |
| un seul Czjzek étendu | 37 % / 21 % | 13 % / 10 % | 4 % / 3 % |
| somme de 4 modèles (0, 1, 2, 3+ voisins B) | 17 % / 11 % | 8 % / 6 % | 4 % / 2 % |
| voisins B simulés + bruit gaussien | 6 % / 2 % | 2 % / 1 % | 3 % / < 1 % |
| bruit statistique | 1 % / 1 % | 1 % / 1 % | 1 % / < 1 % |

Un tenseur local fixe ne suffit pas à 90:10 et 80:20, même par nombre de voisins B :
la distance A-B fluctue (EFG en 1/r^3) et l'ajustement compense par trop de bruit.
Avec les positions simulées des voisins B, le reste de l'EFG se comporte bien comme un
bruit gaussien isotrope, dont la largeur est mesurée et non ajustée. L'écart restant à
90:10 vient surtout des A sans voisin B, dont Vzz est négatif à 65 %. La dernière
ligne utilise la structure simulée : elle valide le principe, ce n'est pas un modèle
ajustable sur un spectre.

![Czjzek étendu](fig_czjzek_etendu.png)

### Taille de la boîte (T = 1, rho = 1,2)

500, 1000 et 4000 particules, 2 millions de sites pour chaque taille.

| A | P | <η> | sigma | A sans voisin B | écart à 1000 (Vzz / η) |
|---|---|---|---|---|---|
| 90:10, N = 500 | 0,229 | 0,478 | 5,45 | 33,7 % | 0,8 % / 0,3 % |
| 90:10, N = 1000 | 0,226 | 0,478 | 5,45 | 34,0 % | bruit : 0,7 % / 0,3 % |
| 90:10, N = 4000 | 0,229 | 0,477 | 5,45 | 33,7 % | 0,7 % / 0,3 % |
| 80:20, N = 500 | 0,307 | 0,545 | 3,20 | 7,1 % | 0,4 % / 0,3 % |
| 80:20, N = 1000 | 0,308 | 0,546 | 3,19 | 7,3 % | bruit : 0,4 % / 0,2 % |
| 80:20, N = 4000 | 0,308 | 0,546 | 3,20 | 7,3 % | 0,4 % / 0,3 % |

L'écart est la part des sites mal placés par rapport à N = 1000 ; le bruit est l'écart
attendu entre deux échantillons de la même distribution. **Pas d'effet de taille
visible entre 1000 et 4000 particules** pour A ni pour B (`taille.json`). À 500, seul
Vzz de B s'écarte un peu plus que le bruit (2,3 % pour 1,3 % à 90:10, 1,1 % pour 0,6 %
à 80:20).

![taille](fig_taille.png)

### Précautions

- **Le 50:50 cristallise à T = 0,5** dans les quatre départs (pic de S(k) à 640-720 au
  lieu de 10-36, type CsCl). Ces cas (200 configurations) sont dans `outputs/` et
  `table.txt`, mais exclus des tables et figures ci-dessus.
- **90:10 à T = 0,7 et 0,5** : pas de pic de cristal, mais les quatre départs diffèrent
  davantage (jusqu'à 0,015 sur P et 0,014 sur <η>). Relaxation lente ou début de mise
  en ordre, non tranché : les écarts entre T = 1, 0,7 et 0,5 n'y sont pas significatifs.
- **90:10 à T = 1 est surfondu** : à 500 particules, un départ sur quatre commence à
  s'ordonner dans le dernier tiers (pic de S(k) de 25 à 110). Rien de tel à 1000 et 4000.
- Erreur statistique ailleurs (4 départs) : 0,006 au plus sur P, 0,003 au plus sur <η>.
- Géométrie d'un alliage, pas d'un oxyde ; paramètres de Kob-Andersen optimisés pour
  80:20. Effet de taille testé à 90:10 et 80:20 seulement. Les cas non neutres de fig_charges.png utilisent un
  fond uniforme compensateur.

Fichiers
--------

- `config/` : fichiers de contrôle, départ cubique, mélange des espèces
- `run` : tout refaire (environ 5 h sur 4 coeurs)
- `analyse.py <dossier runs>` : tables et figures, à partir de TRAJFF, EFGALL_q
  et EFGALL_B (environ 10 minutes)
- `czjzek_etendu.py <dossier runs>` : test du modèle étendu (2 minutes) ; résultats dans
  `czjzek_etendu.json`. `efg_tools.py` : fonctions communes aux deux scripts
- `run_taille` (environ 1 h 30) puis `taille.py <dossier runs> <dossier runs_taille>` :
  effet de taille ; sorties de mdff dans `outputs/taille/`
- `outputs/s<départ>/x<x>_rho<rho>_T<T>/` : contrôles, OSZIFF, ISTHFF, DTVZZFF,
  DTETAFF, DTIBUFF (charges neutres)
- `table.txt`, `results.json` : tous les cas, erreurs, distances au modèle

Les graines des scripts awk n'avaient pas d'effet avec certaines versions de mawk (srand
ignoré) : les départs de `outputs/s*` sont bien indépendants, mais pas reproductibles à
l'identique. Corrigé depuis (`outputs/taille` et la suite).

Les trajectoires et les EFGALL (plus de 10 Go) ne sont pas versionnés.

Signe : `lefg_vasp_sign = .true.`, Vzz positif vers une charge positive. L'EFG de
mdff a été comparé à une somme d'Ewald indépendante sur 40 ions : écart maximal
4e-6 pour des composantes allant jusqu'à 15.

Références : M. E. Lines, J. Non-Cryst. Solids 46, 1 (1981) ; G. Czjzek et al.,
Phys. Rev. B 23, 2513 (1981) ; F. Vasconcelos et al., J. Phys.: Condens. Matter
25, 255402 (2013).
