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
(thermostat CSVR), 4 départs indépendants.

1. Réseau cubique simple avec espèces tirées au hasard, fondu à T = 3.
2. À rho = 1,2 : T = 3, puis 1, puis 0,5. Chaque température part de la précédente,
   avec équilibrage puis production. Pour x = 0,5, une branche à T = 0,7 en plus.
3. À rho = 1,0 et 1,3 : fusion à T = 3 puis T = 1.
4. « Trempé » : structures inhérentes (minimisation LBFGS) du liquide.
5. « Mélangé » : positions du liquide à T = 1, espèces redistribuées au hasard.

| étape | équilibrage | production |
|---|---|---|
| T = 3 | 40 | 100 |
| T = 1 et 0,7 | 80 (200 pour rho = 1,0 et 1,3) | 200 |
| T = 0,5 | 600 | 600 |

(durées en unités réduites, pas de 0,002 à T = 3 et 0,004 ensuite)

200 configurations par cas (4 x 50), soit 200 000 sites. Charges neutres : q_A = 1 et
q_B = -4 pour x = 0,8 ; q_A = 1 et q_B = -1 pour x = 0,5. L'EFG est linéaire dans les
charges : la contribution de B seul est calculée à part, ce qui donne n'importe quel
rapport q_B/q_A sur les mêmes structures.

Résultats
---------

P = P(Vzz > 0). sigma = largeur du modèle de Czjzek, tirée de <Vzz^2 (1 + eta^2/3)>.

| x = 0,8 (80:20) | A : P | A : <η> | A : sigma | B : P | B : <η> | B : sigma |
|---|---|---|---|---|---|---|
| modèle de Czjzek | 0,500 | 0,610 | | 0,500 | 0,610 | |
| mélangé | 0,326 | 0,568 | 3,20 | 0,321 | 0,568 | 3,19 |
| T = 3 | 0,279 | 0,540 | 3,42 | 0,309 | 0,565 | 2,50 |
| T = 1 | 0,306 | 0,545 | 3,20 | 0,334 | 0,577 | 1,97 |
| T = 0,5 | 0,339 | 0,548 | 3,06 | 0,371 | 0,589 | 1,71 |
| trempé depuis T = 0,5 | 0,363 | 0,543 | 3,00 | 0,375 | 0,587 | 1,63 |
| rho = 1,0, T = 1 | 0,285 | 0,541 | 2,88 | 0,327 | 0,573 | 2,01 |
| rho = 1,3, T = 1 | 0,322 | 0,548 | 3,36 | 0,354 | 0,582 | 1,94 |

| x = 0,5 (50:50) | A : P | A : <η> | A : sigma | B : P | B : <η> | B : sigma |
|---|---|---|---|---|---|---|
| mélangé | 0,500 | 0,608 | 1,66 | 0,500 | 0,608 | 1,66 |
| T = 3 | 0,468 | 0,608 | 1,29 | 0,460 | 0,609 | 1,41 |
| T = 1 | 0,486 | 0,608 | 1,08 | 0,446 | 0,606 | 1,15 |
| T = 0,7 | 0,492 | 0,608 | 1,00 | 0,440 | 0,605 | 1,05 |
| trempé depuis T = 1 | 0,532 | 0,607 | 0,92 | 0,435 | 0,605 | 0,94 |
| rho = 1,0, T = 1 | 0,472 | 0,608 | 1,04 | 0,460 | 0,607 | 1,12 |
| rho = 1,3, T = 1 | 0,495 | 0,609 | 1,09 | 0,440 | 0,604 | 1,15 |

Erreur statistique (4 départs) : 0,006 au plus sur P, 0,002 au plus sur <η>.

1. **La composition compte le plus.** À 50:50 le liquide suit presque le modèle de
   Czjzek (η identique, seul le signe de Vzz garde un petit déséquilibre). À 80:20,
   Vzz est négatif pour 63 à 72 % des sites et la distribution de η de A est déformée.
2. **La température change surtout la largeur.** En refroidissant, sigma baisse et,
   à 80:20, les signes se rééquilibrent en partie. La forme de P(η) bouge peu.
3. **La densité a un effet faible.** De rho = 1,0 à 1,3 (T = 1), <η> varie de moins de
   0,01 et P de moins de 0,04.
4. **Rapport de charges ou structure ?** Sur les structures 80:20 à T = 1, passer de
   q_B/q_A = -4 à -1 ne ramène A qu'à P = 0,337 et <η> = 0,570. Sur les structures
   50:50 avec -4, A reste à P = 0,461 et <η> = 0,607. L'écart de A vient donc d'abord
   du nombre de voisins B (2,0 en moyenne à 80:20, 5,4 à 50:50), que les charges
   inégales amplifient.
5. **Origine locale à 80:20.** Environ un quart des A n'a qu'un B en contact (A-B < 1,2) :
   Vzz y est négatif dans 89 à 95 % des cas et <η> tombe à 0,42-0,46. C'est le
   mécanisme de Lines (1981) pour F dans FeF3 amorphe.

**Le 50:50 cristallise à T = 0,5** dans les quatre départs (pic de S(k) à 640-720 au
lieu de 10-20, 8 voisins B par A, type CsCl). Ces cas sont dans `outputs/` et
`table.txt`, mais ne décrivent pas un amorphe et sont exclus de la discussion.

![température](fig_temperature.png)
![densité](fig_densite.png)
![rapport de charges](fig_charges.png)

Limites : géométrie d'un alliage, pas d'un oxyde ; paramètres de Kob-Andersen
optimisés pour 80:20, utilisés tels quels à 50:50. Les cas hors neutralité de la
figure 3 utilisent un fond uniforme compensateur.

Fichiers
--------

- `config/` : fichiers de contrôle, départ cubique, mélange des espèces
- `run` : tout refaire (environ 2 h 30 sur 4 coeurs)
- `analyse.py <dossier runs>` : tables et figures, à partir de TRAJFF, EFGALL_q
  et EFGALL_B (4 minutes)
- `outputs/s<départ>/x<x>_rho<rho>_T<T>/` : contrôles, OSZIFF, ISTHFF, DTVZZFF,
  DTETAFF, DTIBUFF (charges neutres)
- `table.txt`, `results.json` : tous les cas, erreurs, distances au modèle

Les trajectoires (70 Mo compressées) et les EFGALL (1 Go) ne sont pas versionnés.

Signe : `lefg_vasp_sign = .true.`, Vzz positif vers une charge positive. L'EFG de
mdff a été comparé à une somme d'Ewald indépendante sur 40 ions : écart maximal
4e-6 pour des composantes allant jusqu'à 15.

Références : M. E. Lines, J. Non-Cryst. Solids 46, 1 (1981) ; G. Czjzek et al.,
Phys. Rev. B 23, 2513 (1981) ; F. Vasconcelos et al., J. Phys.: Condens. Matter
25, 255402 (2013).
