# Croissance secondaire TreeCity : modèle, sources et limites

Ce document est la référence unique sur la croissance secondaire (`secondary_growth/`, `tree/species.py`, `grid.py`, XML des 3 espèces). Il remplace `secondary_root_growth_math.md` : les points vérifiés de ce dernier sont repris ici, le reste est listé au §17. Il note, pour chaque choix, ce qui a été fait, pourquoi, et sur quelle source ou quel essai cela repose.

État : 28 octobre 2026. Proxy d'effilement Betula appliqué aux feuillus ; option B du §2 (collet calé sur le DBH du projet) appliquée et testée à 5, 20, 50 et 120 ans (c = 1,0 ; sensibilité à c = 1,2) ; les résultats du §13 sont ceux de l'option B ; commit en attente.

Statuts utilisés :
- **Sourcé** : valeur ou loi retrouvée dans une publication relue (la source et la page ou le tableau sont indiqués).
- **Proxy** : valeur d'une autre espèce, provisoire, à signaler.
- **Choix** : décision de modélisation, justifiée par un essai ou un raisonnement, sans source.
- **À recontrôler** : source ou valeur non vérifiée, ou vérifiée avec une réserve.
- **À corriger** : incohérence constatée, décision en attente.

Conditions des essais cités : `sandbox_v3`, sol 1 `loose_uniform`, sans rue, 50 arbres, graine 7, 120 ans sauf mention contraire. `analyse_vtp_vti.py` donne les mesures détaillées sur 3 arbres (ordres de grandeur) et reprend le résumé sur 50 arbres écrit par `sandbox_v3.py` (`_summary.txt`).

## 0. Contexte

CPlantBox donne à chaque segment un rayon `a` statique, tiré à la création de la racine et gardé pendant toute la simulation. Il n'y a donc pas d'épaississement radial dans la version de CPlantBox du dépôt du projet (`CPlantBox-master/src`, état du 16 nov. 2026 : le rayon d'un organe est lu dans `param_->a`, fixe, et aucune croissance radiale n'y figure ; commit amont de CPlantBox non déterminé). Schnepf et al. 2018 (*Ann. Bot.* 121(5):1033-1053) décrit CRootBox, dont CPlantBox (Zhou et al. 2020, texte non lu) est le successeur : le §4.1 de son preprint de 2017 dit que le modèle ne calcule pas la croissance secondaire pendant la simulation et qu'elle peut se calculer a posteriori, par exemple d'après l'âge du segment (**Levé avec réserves** : preprint lu, version publiée non lue). Une branche de recherche de CPlantBox (`perennial2026`, Fichtl et al. 2026, preprint) implémente par ailleurs un épaississement radial par segment pour la vigne (§15). Pour un arbre de 120 ans c'est inacceptable : le cambium épaissit les racines structurales toute leur vie. La croissance secondaire est donc un post-traitement qui réaffecte les rayons après la simulation, sans rétroaction sur la croissance (limite assumée : un segment plus épais ne change ni la conductance ni l'élongation).

Données du post-traitement : graphe de segments reconstruit depuis le `.vtp`, avec pour chaque segment son âge, son sous-type, son rayon primaire `r0` (le `a` du XML) et ses enfants. Sous-types structuraux : ST1 (collet ou pivot), ST2, ST4, ST6, ST7. Fines : ST3, ST5.

## 1. Chaîne de calcul

Pour chaque nœud d'un arbre racinaire :

1. **Loi d'âge** : `r_age = r0 + k · t^α`, appliquée aux structurales ; les fines gardent leur rayon primaire. Elle donne la taille du collet (§2).
2. **Section conservée** d'exposant Δ = 2,0 (§3) : schéma par organe (§6) pour ST2/4/6/7, récurrence par nœud pour ST1 (§5).
3. **Fusion quadratique** (§8) : la loi d'âge donne la magnitude au collet, la section conservée donne la répartition dans la hiérarchie.
4. **Continuité** : aucune racine plus fine que son rayon primaire ni plus épaisse que son porteur, puis plafond de rayon (§10).

Le pipe model (κ = 0,8) et la règle de da Vinci × SGC (0,8), d'abord calculés et écrits dans le `.vtp` comme témoins (`radius_pipe`, `radius_da_vinci`), ont été **supprimés** du code (`pipe_efficiency`, `area_conservation`, les deux fonctions de rayon et les deux tableaux) : ils n'entraient dans aucun rayon final et, à l'ordre près, donnaient les rayons primaires (mesure sur un Picea de 120 ans). Leurs formules et sources (Shinozaki et al. 1964 ; McMahon & Kronauer 1976 ; Pagès et al. 2014 pour SGC) ne sont donc plus utilisées ici.

## 2. Loi d'âge et taille du collet

**Quoi (état du code avant l'option B).** `r_age = r0 + k · t^α`, t en jours, k = 0,021 cm·j^-α, α = 0,6 (`PICEA_SECONDARY_GROWTH`, repris par les feuillus). Au collet à 120 ans : 12,8 cm + r0, soit un diamètre de 26,0 cm (Picea), 26,4 cm (Quercus, r0 = 0,40) et 28,4 cm (Aesculus, r0 = 1,40).

**Ajustement d'origine.** Diamètre de souche D0 de Picea à 15, 28 et 41 ans : 7,9 / 11,7 / 14,7 cm (Kalliokoski, Nygren & Sievänen 2008, *Silva Fennica* 42(2):189-210, Tableau 1 ; mêmes valeurs dans Kalliokoski, Sievänen & Nygren 2010, *Trees* 24:219-236, Tableau 2). Le modèle donne 7,7 / 11,1 / 13,8 cm (-3 à -6 %). Les valeurs sont **confirmées** ; le choix des points ne l'est pas.

**Ce que les sources montrent.**

| Peuplement (Silva Fennica 2008, Tableau 1) | Âge | D0 observé | Modèle k = 0,021 / α = 0,6 |
|---|---|---|---|
| Picea sapling MT (planté) | 15 | 7,9 cm | 7,7 |
| Picea pole MT (naturel) | 28 | 11,7 | 11,1 |
| Picea pole OMT (planté) | 34 | 18,2 | 12,4 |
| Picea pole VT (naturel, supprimé) | 41 | 14,7 | 13,8 |
| Picea mature MT (planté, éclairci) | 55 | 29,2 | 16,4 |
| Betula sapling / pole / mature MT | 13 / 29 / 48 | 8,1 / 16,1 / 30,0 | ajusté α = 0,6 : ×1,31 / ×1,04 / ×0,74 |

- Les 3 points retenus viennent de 3 peuplements différents. Le gradient d'âge de l'étude est celui des peuplements **MT** (15, 30, 50 ans) ; le VT appartient au gradient de fertilité, et ses épicéas ont été supprimés une vingtaine d'années (§3.2.3 et §4.4.1 de l'article : « à traiter avec prudence »). Les deux plus gros épicéas (34 ans OMT, 55 ans MT) ne sont pas utilisés : le modèle les sous-estime de 32 % et 44 %.
- Betula MT donne D0 / âge = 0,62 / 0,56 / 0,62 cm par an : croissance **linéaire** (pente log-log 1,0). Ajustement libre sur ces 3 points : α = 1,05. Pour Picea MT (15, 28, 55 ans) : α ≈ 1,0 aussi. Aucune série de l'article ne donne α = 0,6 ; avec α fixé à 0,6, le meilleur k est 0,026 (Picea MT) ou 0,031 (Betula MT), avec des résidus de +22 % à -30 %.
- Les peuplements diffèrent par la densité (530 à 6 480 arbres/ha), la fertilité et le mode de régénération : l'âge est confondu avec ces facteurs, ce n'est pas une série de croissance. k n'est qu'une échelle approximative.
- **Thamm et al. 2019** (*R. Soc. Open Sci.* 6:190126), cité par l'ancien .md pour α = 0,4-0,6, porte sur le xylème secondaire d'*Arabidopsis* à un stade précoce (exposant 2/5 entre l'aire de la base et la hauteur du cône de xylème). Ce n'est pas une loi rayon-âge d'arbre : **ne soutient pas α**.
- **Fichtl et al. 2026** (preprint bioRxiv, vigne *Vitis vinifera*, extension de CPlantBox) : sur 54 racines principales de vignes de 48 ans (âges de segment de 3 à 23 ans), le diamètre croît linéairement avec l'âge du segment (D = D0 + g_D · âge ; 0,83 mm par an en diamètre, R² = 0,97). Appui qualitatif pour une loi quasi linéaire en âge (α proche de 1) et écrite en âge de segment, comme ici. **Proxy** : plante non arborée, racines de 23 ans au plus, aucune valeur reprise ; ne soutient ni α = 0,85 ni k. Preprint lu en entier, DOI non vérifié auprès du service DOI.

**Incohérence avec le DBH du projet (corrigée par l'option B).** `tree/attributes.py` donne DBH = 1,2 · âge^0,85 cm, soit 70,2 cm à 120 ans. Le collet du modèle racinaire fait 26-28 cm de diamètre au même âge (rapport 0,37-0,40) alors qu'un diamètre de souche est en général au moins égal au DBH. Le DBH n'est qu'une entrée de conditionnement du réseau, mais il contredit les racines simulées.

| Âge | D0 boréal (Kalliokoski) | DBH du projet |
|---|---|---|
| Picea 15 / 28 / 55 ans | 7,9 / 11,7 / 29,2 | 12,0 / 20,4 / 36,2 |
| Betula 13 / 29 / 48 ans | 8,1 / 16,1 / 30,0 | 10,6 / 21,0 / 32,2 |

L'allométrie du projet est de 1,1 à 1,7 fois supérieure aux diamètres de souche boréaux et s'en rapproche à 48-55 ans. Pour un arbre urbain à croissance libre, elle est plus plausible que la forêt dense de Hyytiälä.

**Décision (28 oct. 2026) : option B, collet calé sur le DBH du projet.** Les trois options étudiées étaient : A, garder k = 0,021 / α = 0,6 et documenter l'écart ; B, caler le collet sur l'allométrie du projet ; C, ajuster k = 0,026 (α = 0,6) sur la chronoséquence MT (collet de 16 cm à 120 ans, encore moitié du DBH). B est retenue parce que c'est la seule qui rend l'arbre simulé cohérent avec lui-même.

**Loi retenue.** Diamètre au collet D0 = c · DBH(âge), avec DBH(âge) = `DBH_COEFFICIENT` · âge^`DBH_AGE_EXPONENT` (1,2 · âge^0,85 cm, `tree/attributes.py`) et c = 1,0. En termes de la loi d'âge `r0 + k · t^α` (t en jours) : α = `DBH_AGE_EXPONENT` = 0,85 et k = 0,5 · c · `DBH_COEFFICIENT` / `DAYS_PER_YEAR`^α = 0,00398 cm·j^-0,85. Rayon de collet (hors r0) : 2,4 cm à 5 ans, 35,1 cm à 120 ans. k et α sont **calculés** à partir des constantes de `attributes.py` (pas saisis), pour qu'un changement d'allométrie par l'équipe 2 se répercute sur les racines.

**Pourquoi c'est le plus réaliste.**
1. **Cohérence de l'arbre.** Le DBH est une entrée de conditionnement du réseau ; un collet de 26 cm sous un DBH de 70 cm est impossible (souche ≥ DBH).
2. **Arbre urbain.** L'allométrie du projet (spécification, à remplacer par les mesures de l'équipe 2) décrit des arbres à croissance libre, plus gros que ceux des peuplements boréaux denses de Hyytiälä (1,1 à 1,7 fois les D0 de Kalliokoski à âge égal), et proche d'eux à 48-55 ans (+7 % pour Betula, +24 % pour Picea mature MT, planté et éclairci).
3. **Forme de la loi.** Les séries de Kalliokoski donnent α ≈ 1,0 (Betula 1,05 ; Picea MT ≈ 1,0) ; α = 0,85 en est proche et corrige le défaut de α = 0,6, qui surestime les jeunes arbres et sous-estime de 30 à 45 % les gros. Fichtl et al. 2026 (vigne, proxy) trouvent aussi une croissance linéaire en âge de segment.
4. **Un seul fil conducteur** âge → DBH → collet pour l'affinage par tranches d'âge (2 à 120 ans).

**Écarts avec la littérature, assumés.**
- **Valeur absolue de D0** : à 15-28 ans, l'allométrie donne 1,5 à 1,7 fois les D0 de Picea (12,0 contre 7,9 cm ; 20,4 contre 11,7 cm), mesurés en peuplements denses. Les tranches jeunes seront donc plus épaisses que la littérature boréale ; elles sont cohérentes avec le DBH du projet.
- **α = 0,85 au lieu de 1,0** : choix de cohérence avec l'allométrie ; les ajustements de la littérature reposent sur 3 points de peuplements confondus (âge, densité, régénération).
- **c = 1,0 non sourcé** : borne basse (souche ≥ DBH). Aucune source ne donne D0 / DBH sur les mêmes arbres (dans le Tableau 1 de Kalliokoski, D1,3 est une moyenne de peuplement, pas celle des arbres échantillons). Un empattement du collet (c de 1,1 à 1,3) est plausible mais non sourcé par des mesures de peuplement : test de sensibilité ci-dessous. Un seul arbre donne les deux diamètres : un *P. abies* isolé de 34 ans (17 m) du jardin botanique de Petrozavodsk (Carélie) avait un diamètre au collet de 47 cm et un DBH de 38 cm, soit D0 / DBH = 1,24 (calcul) (Kabonen et al. 2024, G28 ; relayé du md épicéa ; 1 arbre, sans portée statistique ; définition du « diamètre au collet » non précisée dans le md épicéa). Le DBH du projet à 34 ans est de 24,0 cm (calcul : 1,2 · 34^0,85), 1,58 fois moins que ce DBH mesuré sur arbre isolé. Le c = 1,2 de l'essai T-B5 est proche de ce rapport de 1,24.
- **Extrapolation à 120 ans** : aucune donnée racinaire au-delà de 55 ans.

**Résultats des tests (28 oct. 2026, c = 1,0).** Appliqué dans `tree/species.py` (`COLLAR_TO_DBH_RATIO`, k et α calculés). Détail au §13.
1. **T-B1** : le rayon de collet vaut DBH/2 + r0 à 5, 20, 50 et 120 ans. L'écart à DBH/2 est constant d'un âge à l'autre (0,20 cm Picea, 0,39 Quercus, 1,50 Aesculus), soit le `a` du XML.
2. **T-B2** : Σ D² des ST2 / D² du collet entre 0,96 et 1,03 (Picea, Quercus) et 0,97-0,98 (Aesculus à 50 et 120 ans) ; hors plage (0,86-1,87) pour Aesculus à 5 ans (0,65), avec r0 = 1,4 cm, et en bas de plage à 20 ans (0,91). Le XML actuel a r0 = 0,40 cm (non re-mesuré).
3. **T-B3** : aucun ST2 plus épais que le collet (ST2 le plus épais / collet de 0,40 à 0,58) ; part major/total en forte hausse à 120 ans (Picea 49 %, Quercus 74 %, Aesculus 47 %, contre 18 / 31 / 21 % avant l'option B).
4. **T-B4** : masses en hausse de 17 à 27 % (Picea +17 %, Aesculus +20 %, Quercus +27 %) ; aucune saturation (20 à 28 voxels ≥ 0,99 sur 139 264, autour du collet) ; plafond de 40 cm jamais atteint (§10).
5. **T-B5** (c = 1,2) : pour Picea (collet de 42,3 cm), s est multiplié par 1,44, la masse monte de 4,7 % et la part major passe à 54 % ; pour Quercus et Aesculus le plafond de 40 cm est resté actif, donc ces deux essais ne sont exploitables qu'en qualitatif (§10, §13).
6. **Géométrie** identique (segments, profondeurs, tortuosités, hors grille).

Restent vrais : c = 1,0 non sourcé ; s = 12,6 / 85 / 59 à 120 ans (§8, §14.4).

Statut : **Choix** (cohérence avec l'allométrie du projet, forme appuyée sur Kalliokoski 2008), appliqué et testé.


## 3. Exposant de la section conservée (Δ = 2,0)

**Quoi.** Δ = 2,0 pour les 3 espèces : c'est la règle de Léonard (da Vinci), pas la loi de Murray (Δ = 3, hydraulique).

**Sources.**
- Kalliokoski et al. 2010, *Trees* 24:219-236, Éq. 6 : ajustement de `(D_dist parent)^Δ = c · Σ (D_prox enfant)^Δ` sur tous les nœuds. Δ moyen = 2,18 (*B. pendula*), 2,19 (*P. abies*), 2,01 (*P. sylvestris*) ; la valeur 2 est dans l'intervalle de confiance à 95 % des 3 espèces. **Sourcé** pour Picea et pour Betula (proxy des feuillus).
- Même article : la section distale du parent égale la somme des sections proximales des enfants (p_branch médian 0,99 / 1,02 / 1,02, Éq. 5). La conservation de section aux nœuds est donc vérifiée, et l'effilement se fait à l'intérieur des segments.
- Kalliokoski et al. 2008, Tableau 3 : RelSumD² (somme des D² des racines proximales / D² de la souche) : Picea 1,02 / 0,96 / 1,31 / 1,87 / 1,87 (stades sapling MT, pole MT, mature MT, pole OMT, pole VT) ; Betula 0,86 / 1,02 / 0,88 / 1,75 / 1,29 ; Pinus 1,11 / 1,21 / 1,05 / 1,68 / 1,35. Pas de différence significative entre stades. Mature MT : Picea 1,31 ± 0,50, Betula 0,88 ± 0,08.
- Oppelt, Kurth & Godbold 2001, *Tree Physiol.* 21:117-128 : la théorie « pipe-stem » (règle de Léonard) est conforme aux mesures « avec une précision raisonnable » (résumé seulement ; arbres fruitiers et arbuste africains sans lien avec les 3 espèces du projet : appui générique à la règle de Léonard). **Limite connue** : texte intégral introuvable en libre accès.
- **Section des racines descendantes rapportée à la section du tronc** (Jentschke et al. 2001, *Plant Soil* 237:91-108, Tableau 5, G25 ; relayé du md épicéa, texte intégral lu côté épicéa). *P. abies* de 35 à 53 ans, 4 peuplements bien drainés, racines verticales excavées jusqu'à 5 mm : rapport entre la section des racines verticales coupées à une profondeur donnée et la section du tronc à 1,30 m = 0,38 / 0,25 / 0,23 / 0,14 à 40 cm et 0,063 / 0,020 / 0,006 / 0 à 90 cm (Ebergötzen, Barbis : sous-sol riche en bases ; Fichtelgebirge, Harz : sous-sol très acide). Cinq sites acides supplémentaires : 0,15 à 0,29 à 40 cm et 0,008 à 0,015 à 90 cm. Entre 20 et 60 cm, la section est divisée par 6,9 à 7,3 (Fichtelgebirge, Harz) et par 2,1 à 3,0 (Ebergötzen, Barbis). Une seule étude, sol acide de forêt et non sol urbain. Aucune comparaison n'est faite ici : la mesure équivalente dans la simulation n'est pas définie dans ce md.
- **Part de la section portée par les plus grosses racines** (Coutts, Nielsen & Nicoll 1999, *Plant Soil* 217:1-15, G26 ; relayé du md épicéa). *P. sitchensis* de 18 ans (17 systèmes, plants repiqués, sol tourbeux) : 50 % de la section à 20 cm du collet dans les 1 à 4 plus grosses racines et 80 % dans les 3 à 10 plus grosses. Proxy d'une autre espèce ; ce n'est pas défini comme la part « major/total » du §13 (rayon ≥ 1 cm, §8) : non comparable en l'état.

Dans le code : Σ D² des ST2 / D² du collet = 1,00 (Picea) et 0,97 (Quercus, Aesculus), dans la plage mesurée (0,86-1,87) mais en bas. Aucune mesure pour Quercus ni Aesculus.

## 4. Loi d'effilement par groupe d'axes

**Quoi.** `T(D) = 1 / (1 + a·D + b·D²)`, D en m depuis la base de l'axe. Trois groupes dans `SecondaryGrowthParameters` : `main_axis_taper` (ST2), `secondary_axis_taper` (ST4, ST6, ST7), `primary_axis_taper` (ST1, neutre, voir §5). Pour b < 0, D est plafonné à -a/2b (maximum du dénominateur).

**Source.** Kalliokoski et al. 2008, Éq. 2 et Tableau 7 (a, b par essence, stade et type de station ; RMSE donnés).

| Essence, stade | Axe principal (a ; b ; RMSE) | Axes secondaires (a ; b ; RMSE) |
|---|---|---|
| Picea mature MT | 1,739 ; -0,043 ; 0,074 | 1,409 ; -0,095 ; 0,154 |
| Betula mature MT | 1,112 ; -0,022 ; 0,067 | 1,801 ; -0,462 ; 0,145 |

Les deux lignes sont **confirmées** à la relecture de l'article.

**Vérifications.**
- **Unité de D** : le mètre. L'axe horizontal de la Fig. 4 porte « Distance (m) » (lu sur capture le 8 déc., §18) ; aucune unité n'est imprimée pour a, b et RMSE. Le mètre est confirmé en outre par les exemples de racines isolées du Tableau 4 de Kalliokoski et al. 2010. Picea mature MT : diamètre 8,13 cm au début, 3,49 cm après 53 + 21 = 74 cm, soit 0,429 ; T(0,74 m) = 0,442. Betula mature MT : 6,30 → 3,52 cm après 69 cm, soit 0,559 ; T(0,69 m) = 0,569. Ces deux exemples lèvent aussi l'ambiguïté de définition (le texte de 2008 parle d'un rapport « début d'axe / avant le nœud », supérieur à 1, alors que l'Éq. 2 donne T ≤ 1) : T = d(D) / d(0). Le Tableau 4 de 2010 compte aussi deux lignes de stade sapling MT, non utilisées ici (génération 1 : 2,09 puis 1,01 cm sur 109 cm, p = 3,55 ; génération 2 : 0,99 puis 0,97 cm sur 59 cm, p = 1,28 ; valeurs relayées du md épicéa).
- Les ZRT (zones d'effilement rapide) se limitent aux axes d'ordre 2 et 3 (Kalliokoski 2010) : cohérent avec deux groupes (principal, secondaire) ; l'article de 2008 sépare en réalité les axes secondaires en deux groupes (départ à moins de 1,5 m du collet ou non), mais le Tableau 7 n'en donne qu'un. Lecture sur capture le 8 déc. : le tableau n'a bien qu'un groupe « Secondary axes » (un triplet a, b, RMSE par ligne). La séparation en deux groupes (premier groupe : branches qui partent de l'axe principal à moins de 1,5 m du collet ; second groupe : toutes les autres) est **vérifiée** dans le texte de l'article (p. 199, §3.2.1, relu côté épicéa le 16 déc. ; elle n'est ni dans le §3.2.3 ni dans le §4.4.1). Elle n'est pas dans les captures, qui ne couvrent que le Tableau 7 et la Fig. 4. Le tableau 7 n'a qu'une colonne « axes secondaires » et le texte ne dit ni si elle regroupe les deux groupes ni lequel elle décrit : un seul groupe d'axes secondaires dans le code est donc un choix, non sourcé sur ce point. Le texte définit l'axe principal comme la chaîne des entre-nœuds les plus épais et ne donne aucune unité pour D.
- **Réserves sur le Tableau 7** : lecture sur captures le 8 déc. (§18). (i) La légende de la Fig. 4A donne a = 2,026 et b = 0,878 pour *P. sylvestris* OMT, alors que le tableau attribue ces valeurs (axes principaux, RMSE 0,102) à Picea pole OMT ; la ligne *Pinus* pole OMT donne a = 3,865, b = -0,410, RMSE 0,143. Réserve **maintenue** : les captures ne disent pas laquelle des deux attributions est fautive. (ii) 6 lignes sur 15 d'axes principaux ont un b positif (Picea pole MT +1,011, pole OMT +0,878, pole VT +0,005 ; Pinus pole MT +0,309, mature MT +4,084 avec a = -0,170, pole VT +1,990), aucune pour Betula ; les 15 b des axes secondaires sont négatifs. Réserve **maintenue**. (iii) Un seul groupe d'axes secondaires dans le tableau (voir plus bas). Les lignes utilisées (Picea et Betula mature MT) ne sont pas concernées : leurs valeurs lues sur capture sont identiques à celles du tableau ci-dessus.
- **Dépendance au stade** : l'effilement de l'axe principal est plus lent dans les vieux peuplements (Picea a = 3,359 / 2,884 / 1,739 pour sapling / pole / mature MT ; Betula 2,860 / 2,332 / 1,112). Le code applique la loi du peuplement mature à tous les âges ; à regarder pour l'affinage par tranches d'âge. Le secondaire est irrégulier, sans tendance claire.
- **Nuance sur le stade (calcul du projet, axe principal, T à 1 / 2 m)** : Picea sapling 0,25 / 0,17, pole 0,20 / 0,09, mature 0,37 / 0,23 ; Betula sapling 0,29 / 0,20, pole 0,33 / 0,22, mature 0,48 / 0,32. La baisse de a avec l'âge ne suffit pas à ordonner les stades : chez Picea, le b positif du stade pole (+1,011) rend l'effilement plus raide qu'au stade sapling ; seul le stade mature est nettement plus lent.

**Autre forme de conicité, par segment (p et q ; relayée du md épicéa, texte intégral lu côté épicéa ; non utilisée dans le code, §14.11).** Kalliokoski et al. 2010 (G2, Tableau 3 et texte) : p = section proximale du segment parent / somme des sections proximales de ses segments enfants ; le diamètre distal d'un segment vaut son diamètre proximal divisé par √p ; q = part de la somme des carrés des diamètres des enfants attribuée au plus gros. Moyennes sur tous les nœuds (bouleau / épicéa / pin) : p = 1,53 / 1,80 / 2,63 et q = 0,70 / 0,72 / 0,74 (mêmes valeurs dans la thèse de Kalliokoski 2011, Tableau 5, G3). p est toujours supérieur à 1, il baisse avec l'ordre, l'axe principal (ordre 2) se distingue des axes latéraux et le diamètre du segment prédit mal p (R² < 0,2 dans la plupart des cas). Épicéa par peuplement et par ordre (p / q ; erreur-type entre parenthèses ; effectifs par cellule non donnés) :

| Peuplement (âge) | p moyen | q moyen | Ordre 2 : p / q | Ordre 3 : p / q | Ordre 4 : p / q | Ordre 5 : p / q | Ordre 6 : p / q |
|---|---|---|---|---|---|---|---|
| Sapling MT (15 ans) | 2,71 | 0,67 | 3,24 (0,37) / 0,70 (0,01) | 1,60 (0,19) / 0,63 (0,01) | 0,99 (0,23) / 0,56 (0,02) | non observé | non observé |
| Pole MT (28 ans) | 1,99 | 0,72 | 2,11 (0,14) / 0,75 (0,02) | 1,87 (0,26) / 0,68 (0,02) | 1,31 (0,37) / 0,68 (0,04) | non observé | non observé |
| Pole OMT (34 ans) | 1,64 | 0,76 | 1,84 (0,18) / 0,78 (0,02) | 1,45 (0,11) / 0,79 (0,02) | 1,67 (0,17) / 0,66 (0,02) | 1,25 (0,29) / 0,65 (0,03) | non observé |
| Pole VT (41 ans) | 1,45 | 0,74 | 2,07 (0,28) / 0,78 (0,02) | 1,24 (0,07) / 0,75 (0,01) | 1,19 (0,08) / 0,71 (0,02) | 0,84 (0,10) / 0,61 (0,03) | 1,39 / 0,62 (une valeur) |
| Mature MT (55 ans) | 1,93 | 0,68 | 2,82 (0,44) / 0,73 (0,01) | 1,29 (0,09) / 0,66 (0,01) | 1,25 (0,09) / 0,62 (0,01) | 0,91 (0,09) / 0,62 (0,03) | non observé |

Fig. 2 de 2010 (épicéa, p selon la génération, **lecture graphique** relayée, ± 0,05) : 3,10 à la génération 1, 1,63 à la 2, puis entre 0,87 et 1,51 de la génération 3 à la 15 (forte variation aux générations élevées, faute d'observations). La zone de rapide diminution du diamètre (ZRT) est limitée aux ordres 2 et 3 et aux premiers segments ; sa longueur est de 2 m ou moins chez les arbres de 50 ans (thèse, Tableau 5, pas l'article de 2010). Le Tableau 7 de 2008 (T(D)) et ces p et q décrivent la conicité sous deux formes différentes : aucune conversion n'a été faite ici, donc aucune comparaison de valeurs avec les T du tableau ci-dessus. Une troisième forme, la décroissance du diamètre par mètre de racine (Dec, Vennetier et al. 2015, G38), est relayée au §12.1 ; c'est une pente moyenne sur toute la racine, hors zone de décroissance rapide du pied, et elle n'est pas non plus convertie en T.

**Feuillus : proxy Betula pendula mature MT (appliqué le 27 oct. 2026).** Quercus et Aesculus utilisaient les valeurs de Picea (`BROADLEAF_PROVISIONAL`) ; ils utilisent maintenant (1,112 ; -0,022) pour ST2 et (1,801 ; -0,462) pour ST4/6/7. Statut : **Proxy**, provisoire (essence pionnière à pores diffus, mesurée dans les mêmes fouilles que Picea).

Valeurs de T à 1 / 2 / 4 m :

| | ST2 | ST4/6/7 |
|---|---|---|
| Picea | 0,37 / 0,23 / 0,14 | 0,43 / 0,29 / 0,20 |
| Betula | 0,48 / 0,32 / 0,20 | 0,43 / 0,363 (plateau) / 0,363 |

La loi secondaire de Betula atteint son maximum de dénominateur à D = 1,95 m : au-delà, T reste à 0,363, alors que celle de Picea continue de décroître.

**Pourquoi une loi par axe.** Sans effilement le long de la racine, une racine sans latérale garde un rayon constant et le major/total est trop haut. Essais d'origine (sol 1, Picea / Quercus / Aesculus) :

| Option | Major/total | Remarque |
|---|---|---|
| A : pointes au rayon primaire, sans effilement | 26 % / 84 % / 18 % | Quercus aberrant |
| B : `taper_per_cm` = 0,004 | 28 % / 36 % / 41 % | |
| B : `taper_per_cm` = 0,008 | 13 % / 16 % / 21 % | rayons médians ST4/6/7 de 0,04-0,09 cm |
| C : loi de Kalliokoski par axe | 12 % / 14 % / 17 % | retenue, puis affinée (§6) |

## 5. ST1 neutre

ST1 (tronçon de collet chez Picea et Aesculus, pivot chez Quercus) reste sur la récurrence par nœud, sans loi d'effilement. Aucune loi de pivot n'est sourcée. Chez Quercus : rayon 13,2 cm au collet, puis ST1 à 0,08 fois cela à 1 m (crayon) : sous la jonction des ST2, le pivot ne porte que ses sinkers. Impact sur les cibles : au plus une vingtaine de voxels dans la colonne centrale, moins de 7 % des voxels major (mesuré avant le proxy Betula).

Le point de départ était la loi principale appliquée à ST1 aussi : Σ D² des ST2 / D² du collet de 0,56 (Picea), 0,30 (Quercus), 0,62 (Aesculus), contre 0,86 à 1,87 mesuré. En sortant ST1 de cette loi, on passe à 1,00 / 1,05 / 1,12 (valeurs d'alors).

Observation indirecte : Di Iorio et al. 2005 (*Ann. Bot.* 95:351-361, *Quercus pubescens*) rapportent, en citant Lyford 1980 (*Quercus rubra*, non lu), que le pivot s'efface devant les racines latérales supérieures chez les feuillus, et notent que « taproots and all horizontally orientated roots tapered quite rapidly ». Cela va dans le sens d'un pivot fin à 1 m, sans donner de loi. Statut : **Choix**.

Observations complémentaires sur *Q. rubra* (Lyford 1980, *Harvard Forest Paper* 21, G23 ; même genre ; texte non lu ici, valeurs relayées du md chêne, lues par le md marronnier ; peuplements de 40 à 70 ans). Pivot : environ 1 cm de diamètre en haut à 3-5 ans et 70 cm de profondeur ou plus en sol friable bien drainé ; à 6-8 ans, environ 3 cm en haut et 1 à 1,5 cm à 30-40 cm de profondeur ; chez l'adulte (10-12 cm de diamètre, 30-40 ans), pivot éclipsé par des latérales qui descendent aussi profond, 5 à 10 racines ligneuses de premier ordre au pied et conicité rapide (section de 2 à 5 cm vers 1 m du pied). Un pivot qui s'efface est donc décrit chez un chêne du même genre, sans loi chiffrée de pivot. Compléments sur *Q. rubra* (Lyford 1980, G23 ; annexe R.3 du md marronnier, relayé) : le pivot atteint 45 cm de profondeur à la fin de la première saison ; chez l'adulte, les 5 à 10 racines ligneuses de premier ordre au pied (30 cm de diamètre ou plus au collet) descendent obliquement jusqu'à 20-40 cm de profondeur à 1-1,5 m de l'arbre, puis s'étendent à l'horizontale, jusqu'à 17 m ; deux racines de 17 m et 16,6 m (arbres voisins de 60 ans, DBH de 30 cm), excavées sur toute leur longueur, ont une profondeur moyenne de 30 cm (5 à 50 cm) ; la pénétration est rarement au-delà de 1 m dans ces sols (horizon C ferme), sauf dans d'anciens canaux de racines ou des zones remuées par un chablis ; ordre de ramification maximal observé : 5 (compté depuis le pivot). Comparaison avec la profondeur simulée : §14.7. Effilement d'une charpentière de 17 m : §14.16.

## 6. Schéma par organe (schéma B)

Pour chaque organe ST2, ST4, ST6, ST7 : `r(D) = B · T(D)`, D en m depuis le premier nœud de l'organe. B est le plus petit rayon de base qui laisse, à chaque nœud, une section au moins égale à celle de la pointe et des latérales rattachées en aval :

`B = max sur les nœuds de (r_pointe^Δ + Σ c_k^Δ)^(1/Δ) / T(D)`, somme sur les latérales rattachées en D_k ≥ D,

avec c_k = B_k pour une latérale structurale et son rayon primaire pour une fine. Les organes sont traités du plus récent au plus ancien (les identifiants suivent l'ordre de création).

Avec la récurrence par nœud, l'effilement mesuré était trop raide par rapport à la loi (Aesculus avant le schéma B : ST4/6/7 à 1 m de 0,29 / 0,42 / 0,30, contre T de 0,43). Dans le schéma B, le profil de chaque organe est B·T(D) par construction et Σ D² reste de 0,97 à 1,00 (testé aussi sur arbres synthétiques). Statut : **Choix**, appuyé sur le §4.

## 7. Racines fines à leur rayon primaire

Dans la somme de section, les fines (ST3, ST5) entrent à leur rayon primaire. Un drapeau `fine_roots_in_sum` a été testé puis retiré : Quercus (a = 0,023) sans les fines dans la somme : s = 89, effilement ST4/6 de 0,20/0,27, major/total inchangé ; les exclure dégrade l'échelle de fusion sans régler le major/total. Statut : **Choix** (essai).

## 8. Fusion quadratique

`fused² = p² + s · (r_murray² − p²)` pour les structurales (p = rayon primaire), avec s choisi pour que le collet vaille la loi d'âge (§2). Exposant 2,0.

Mesure sur un Picea de 120 ans (rayon médian par ordre 0 à 3) : la loi d'âge donne 4,785 / 4,423 / 4,255 / 4,231 cm, plat, car elle ne dépend que du temps ; la section conservée donne 0,542 / 0,192 / 0,098 / 0,060 cm, bonne hiérarchie mais collet 6 fois trop fin, car bâtie sur les rayons primaires de CPlantBox. On garde le profil de la section conservée et on l'ancre sur le collet de la loi d'âge.

**s > 1 est structurel**, et dépend des lois d'effilement : à structure égale, un effilement moins raide réduit le rayon de base B demandé par la section, donc le collet de la section conservée, donc augmente s. Avec le proxy Betula, s passe de 5,36 à 11,73 (Quercus) et de 3,00 à 8,71 (Aesculus) ; Picea reste à 1,70. Avec l'option B (§2, §13), s à 120 ans vaut 12,6 (Picea), 85 (Quercus) et 59 (Aesculus), et il croît avec l'âge (Picea 0,73 à 5 ans, 1,12 à 20 ans, 3,16 à 50 ans) : le nombre de segments varie peu entre 50 et 120 ans (Picea 15 367 → 15 914 ; Quercus 35 572 → 36 139 ; Aesculus 29 013 → 33 976) alors que le collet suit le DBH.

**Alternative écartée : homothétie sur l'aire entière** (`fused² = s · r_murray²`). Elle donnerait un effilement exactement T, mais gonflerait les pointes de √s (×1,3 Picea, ×1,7 Aesculus, ×2,3 Quercus avant le proxy Betula ; ×3,4 et ×3,0 maintenant), éloignées du seuil de 2 mm, et ferait monter les masses.

**Argument à revoir.** Jusqu'ici l'écart d'effilement de ST4/6/7 (mesuré 0,27 / 0,32 / 0,37 contre 0,43 attendu) était jugé sans effet sur les cibles, parce que ces organes restaient sous le seuil major (rayon ≥ 1 cm, diamètre ≥ 2 cm). Avec le proxy Betula, l'écart est plus grand (Quercus 0,21 / 0,26 / 0,30 ; Aesculus 0,34 / 0,35 / 0,31) et les rayons montent : ST4 maximum 1,84 cm (Quercus) et 1,71 cm (Aesculus), p90 de 0,79 et 0,91 ; ST6 maximum 1,04 et 1,31 cm. L'argument ne tient plus pour ST4 ni ST6 des feuillus. L'écart vient de la forme additive sur l'excès d'aire : `r'(D)/r'(0) ≈ √((r(D)² − p²)/(r(0)² − p²))`, pire pour les organes sans latérale, les grands p et les grands s. Statut : **Choix**, **À recontrôler** pour les feuillus.

## 9. Paramètres XML et nombre de ST2

Le `a` de CPlantBox est le rayon primaire : plancher et pointe dans le schéma B.

| Espèce | ST1 | ST2 | ST4 | ST6 | ST7 |
|---|---|---|---|---|---|
| Quercus | 0,40 (pivot) | 0,10 (dev 0,01) | 0,10 (dev 0,01) | 0,10 (dev 0,01) | 0,05 (dev 0,01) |
| Aesculus | 0,40 | 0,10 | 0,10 | 0,10 | 0,05 |
| Picea | 0,20 | 0,25 | 0,08 | 0,09 | 0,05 |

Fines : Quercus ST3/ST5 0,0225, Aesculus 0,045 / 0,025, Picea 0,035 / 0,0145.

- **Structurales de Quercus et Aesculus à 0,10 cm** : le seuil de 2 mm de diamètre des racines grossières est **Sourcé** (Kalliokoski 2008 : excavation jusqu'à 2 mm, « lower limit for the coarse root system », et même seuil en 2010) ; son application aux feuillus est un **Choix**. Avant : Quercus 0,023, valeur du rapport de sourçage (Pagès 1995, jeunes chênes ; non revérifiée). À 0,023 : s = 36,7 ; avec 0,10 : s = 8,6, puis 5,36 avec 3 règles ST2 (avant le proxy Betula).
- **ST7 à 0,05** (3 espèces) : **Choix**, non sourcé.
- **Nombre de ST2 de Quercus** : 3 règles à 0,60 sur les 5 premiers points du pivot (`where="0,1,2,3,4"`, ruleId 0, 4, 5), soit 9,3 ST2 par arbre (5,3 avec 2 règles). Effet mesuré (avant le proxy Betula) : s de 8,6 à 5,36, major/total de 29 % à 21 %.

**Ce que disent les sources sur le nombre de racines proximales (statut : Proxy).**

| Source | Espèce | Nombre par arbre |
|---|---|---|
| Kalliokoski 2008, Tableau 3 (hors adventices) | Picea | 8 à 21 (10 / 11 / 21 / 12 / 8) |
| idem | Betula pendula | 11 à 28 (11 / 20 / 25 / 28 / 16) |
| idem | Pinus sylvestris | 9 à 22 |
| Kalliokoski 2010, Fig. 9 (simulations ; valeurs écrites dans la légende, pas lues sur le dessin, §18) | Picea sapling / pole / mature | 9 / 14 / 21 (nombres de racines donnés en entrée de la simulation, pas un résultat prédit) |
| Di Iorio 2005, Fig. 3 (nombres écrits sur la figure, recopiés, §18) | *Quercus pubescens*, 10 arbres de 25-50 ans, DBH 7-18 cm | 17 à 36 racines de premier ordre (excavation jusqu'à 1 cm) ; pente faible 32 / 36 / 29 / 31 / 25, pente forte 19 / 28 / 18 / 21 / 17 |
| Vennetier et al. 2015, texte p. 83 (G38 ; relayé) | 106 arbres de digues de 25-70 cm de diamètre, 10 espèces | 10 à plus de 50 racines primaires (pivots et latérales de 1er ordre) ; 50 à plus de 250 grosses branches (excavation ; seuil de diamètre non donné) |
| Day et al. 2010a, p. 150 (G39 ; relayé) | Revue sur les arbres en général (*Aesculus* non traité) | 5 à 15 (ou plus) racines structurales forment normalement le collet ; phrase sans source primaire |
| Lyford 1980 (G23 ; relayé) | *Q. rubra* adulte (40 à 70 ans) | 5 à 10 racines ligneuses de 1er ordre au pied |

La plage « 8 à 21 » est celle de **Picea seul** (l'ancien texte la disait mesurée sur Picea et Betula). Le nombre augmente avec le stade (Picea 10 → 11 → 21, Betula 11 → 20 → 25 de sapling à mature MT). Chez *Q. pubescens*, il n'est pas corrélé au DBH et il est plus élevé sur pente faible (P < 0,01). Dans le code : Picea 12,0 (dans la plage), Quercus 9,3 et Aesculus 7,7 (sous les plages de Betula et de *Q. pubescens*). Les définitions diffèrent (premier ordre ≥ 1 cm contre proximales > 2 mm, adventices exclues), donc ce n'est pas un test. Les 5 à 15 de Day et les 5 à 10 de Lyford, phrases de revue ou d'observation sans définition commune, englobent les valeurs du code pour Quercus (9,3) et Aesculus (7,7) ; les 10 à plus de 50 de Vennetier (arbres de digues, sans seuil de diamètre) et les 11 à 28 de *Betula* sont plus hauts. La fourchette dépend de la source et de la définition. Autres valeurs de *Picea* (Kalliokoski 2008, Tableau 3, relayé du md épicéa, âges 15 / 28 / 34 / 41 / 55 ans) : diamètre moyen à la base des racines proximales 2,3 / 3,1 / 6,8 / 6,4 / 6,4 cm ; 5 à 18 racines adventives par arbre (0,5 à 1,2 cm) ; 10 % de racines proximales verticales en moyenne ; pas de pivot (les auteurs attribuent le fort épaississement des racines proximales à une réaction mécanique). Angle : seul chiffre relevé pour un feuillu, *Betula pendula* mature MT (48 ans), 28 % des racines proximales à plus de 45° de l'horizontale, pivots exclus (Kalliokoski 2008, G1 ; relayé du md marronnier, tableau non précisé).

## 10. Plafonds de rayon

Plafond de **40 cm pour les 3 espèces** (avant l'option B : 20 cm pour Picea et 30 cm pour les feuillus, sans base). Simple garde-fou appliqué par `enforce_continuity`, **non sourcé**. Avec l'option B, le rayon de collet à 120 ans vaut 35,1 cm + r0 : 35,3 cm (Picea), 35,5 cm (Quercus) et 36,6 cm (Aesculus, r0 ≈ 1,5 cm). Il reste sous le plafond à tous les âges testés (5, 20, 50 et 120 ans) ; un plafond de 20 ou 30 cm aurait écrêté le collet. Avec c = 1,2, le collet vaudrait 42,3 cm : le plafond de 40 cm l'écrête (constaté sur Quercus et Aesculus, collet à 40,00 cm). Si c est relevé, le plafond doit l'être. Statut : **Choix**.

## 11. Tolérance du fond de grille

`FLOOR_TOLERANCE_CM = 1,0` dans `grid.py` : les points jusqu'à 1 cm sous le fond (360 cm, 40 couches de 9 cm) sont rangés dans la dernière couche au lieu d'être comptés hors grille. CPlantBox arrête une racine au plancher de la boîte de sol, mais son dernier segment le dépasse de 0,1 à 0,26 cm. Ces points étaient perdus (mesure faite avec 34 couches, fond à 306 cm) : environ 36 % (Quercus) et 16 % (Aesculus) de la longueur de la couche du fond. Après correction : 0,0 échantillon hors grille par le fond pour les 3 espèces. `stamp_centreline`, `stamp_radius` et `accumulate_volume` passent par `locate_points`. Statut : **Choix**.

## 12. Architecture : sources

- **Quercus** : Drexhage, Chauvière, Colin & Nielsen 1999, *CJFR* 29:600-608, « Development of structural root architecture and allometry of *Quercus petraea* » : référence confirmée, mais l'étude porte sur *Q. petraea* (arbres jeunes de 20 et 28 ans), pas *Q. robur* : proxy congénère. Valeurs relayées du md chêne : §12.1.
- **Di Iorio, Lasserre, Scippa & Chiatante 2005**, *Ann. Bot.* 95:351-361, doi 10.1093/aob/mci033, *Q. pubescens* adulte (10 arbres de 25 à 50 ans, excavés à la main sur 1,5-2 m de rayon, 1 m de profondeur, jusqu'à 1 cm) : taproot plus racines horizontales superficielles, comportement « intermédiaire entre système pivotant et superficiel » ; la plupart des racines à moins de 0,6 m (excavation limitée à 1 m) ; la racine la plus profonde mesurée a une section de 6 à 10 % de celle de la base du tronc ; le DBH prédit le volume racinaire mais pas la longueur ni le nombre de racines. Sol argileux compact, sur pente : à ne pas extrapoler sans réserve à *Q. robur* en sol urbain.
- **Aesculus** : proxy *Fagus sylvatica*, aucune source examinée dans ce md : **À recontrôler** (statut maintenu). Plant Soil 2005 (s11104-005-3503-x) et Danjon (3D) : non identifiés (recherches sans résultat). **Information supplémentaire (le proxy n'est pas remplacé)** : le md marronnier a examiné des sources sur *Aesculus* lui-même (Fini et al. 2020, Dahlhausen et al. 2016, Plichta et al. 2022 : §12.1) et sur *Fagus*, *Acer* et *Tilia*. D'après la méthode décrite à leur ligne de ce md (articles non relus ici) : S14, S15, S17, S39, S51, S52 et S53 (numéros du md marronnier) portent sur les racines fines (carottes de sol, minirhizotrons, tri par ordre, racines ≤ 2 mm) et ne donnent ni collet, ni effilement, ni section de racines structurales ; S46 (Puhe 2003) est G10, avec des valeurs de *Fagus* de seconde main (retrait prévu en phase 6, inchangé) ; trois sources portent sur les racines grossières du hêtre : S26 (G41, un arbre, §12.1), S42 (G42) et S48 (G43), dont les valeurs sont dans les annexes X.1 et X.5 du md marronnier et ne sont pas reprises ici. D'après leur méthode, aucune ne semble donner de loi de collet selon l'âge ni d'effilement pour *Fagus* (à confirmer par lecture de ces annexes).
- **Picea** : profondeur maximale simulée 155 ± 19 cm (120 ans) ; Kalliokoski 2008, Tableau 4, Picea mature MT (55 ans) : profondeur maximale 1,61 m, profondeur moyenne 0,56 ± 0,37 m (définition de cette colonne non donnée dans le texte de l'article ; la moyenne des maxima par racine vaut 1,3 ± 0,25 m dans le Tableau 9 de Kalliokoski et al. 2010, §12.1) ; étendue radiale moyenne 8,7 m (maximale 10,1 m). Ordre de grandeur cohérent.
- **Betula mature MT** (proxy des feuillus) : profondeur maximale 2,65 m, moyenne 0,74 m ; étendue radiale 11,6 m (max. 20,5 m). Les feuillus simulés dépassent 4 m à 120 ans sur sol 1 (§13) : plus profond que Betula et que *Q. pubescens* (§14.7).

### 12.1 Données racinaires relayées des md d'espèce (Picea, Quercus et Aesculus)

Valeurs recopiées des md épicéa, chêne et marronnier, dont le texte intégral a été lu côté arbre et n'a pas été relu ici : niveau « relayé ». Les calculs faits dans ce md sont signalés « calcul ». Aucune valeur de paramètre n'est modifiée.

**Picea abies : profondeur et étalement par âge** (Kalliokoski et al. 2008, Tableau 4, G1 ; racines échantillonnées, 1 à 3 par arbre ; Hyytiälä, 5 peuplements mixtes) :

| Âge (peuplement) | Profondeur max. (m) | Profondeur moyenne (m, écart-type) | Étalement radial max. (m) | Étalement moyen des maxima par racine (m, écart-type) |
|---|---|---|---|---|
| 15 (MT) | 0,64 | 0,16 (0,18) | 5,4 | 3,8 (1,4) |
| 28 (MT) | 0,83 | 0,21 (0,14) | 4,4 | 3,2 (0,8) |
| 34 (OMT) | 0,80 | 0,37 (0,12) | 5,6 | 3,9 (1,1) |
| 41 (VT) | 1,62 | 0,36 (0,20) | 10,1 | 6,7 (2,3) |
| 55 (MT) | 1,61 | 0,56 (0,37) | 10,1 | 8,7 (1,4) |

Distances calculées sur des internœuds supposés droits, sans correction du relief du sol ni de la litière (profondeurs un peu surestimées, surtout dans les vieux peuplements, selon les auteurs). La définition de la colonne « profondeur moyenne » n'est pas donnée dans le texte. L'épicéa a la profondeur moyenne la plus faible des trois espèces ; profondeur et étalement augmentent avec le stade.

**Observé et simulé par le modèle des auteurs** (Kalliokoski et al. 2010, Tableau 9, jeu 4, G2 ; moyenne par racine échantillonnée, écart-type entre parenthèses ; étalement = moyenne des côtés de la boîte qui contient la racine, projetée sur le sol ; profondeur maximale = distance verticale entre le départ de la racine au collet et le fond de la boîte) :

| Stade (âge) | Étalement observé (m) | Étalement simulé (m) | Profondeur max. observée (m) | Profondeur max. simulée (m) |
|---|---|---|---|---|
| Sapling MT (15) | 3,8 (1,39) | 4,0 (0,5) | 0,4 (0,05) | 1,8 (0,09) |
| Pole MT (28) | 3,3 (0,79) | 3,3 (0,64) | 0,6 (0,08) | 1,4 (0,09) |
| Pole OMT (34) | 3,9 (1,1) | 3,1 (0,29) | 0,6 (0,05) | 1,8 (0,09) |
| Pole VT (41) | 6,7 (2,26) | 4,6 (0,15) | 0,9 (0,23) | 2,6 (0,14) |
| Mature MT (55) | 8,7 (1,36) | 8,7 (1,29) | 1,3 (0,25) | 5,2 (0,46) |

La profondeur maximale est surestimée pour les 3 espèces (pente de régression de 1,3 à 3,2). Bouleau (proxy des feuillus) : âges 13 / 29 / 36 / 32 / 48 ans, étalement observé de 3,2 à 11,6 m, profondeur observée de 0,5 à 1,7 m, profondeur simulée de 1,7 à 6,1 m. Ces valeurs servent de comparaison au §14.14.

**Picea : autres données** (relayées du md épicéa).
- Thèse de Kalliokoski 2011 (G3) : les conifères ont 80 % de la masse de racines grossières dans les 30 premiers cm (le bouleau dans les 50 premiers), peuplements confondus ; profondeur maximale observée de 1,62 m pour l'épicéa (2,91 m pour le pin, 2,65 m pour le bouleau) et étalement maximal de 10,1 m pour l'épicéa ; environ 70 % de la masse de racines fines (< 2 mm) dans l'humus et les 10 premiers cm de minéral.
- Kabonen et al. 2024 (G28) : un seul *P. abies* isolé de 34 ans (17 m, DBH 38 cm, diamètre au collet 47 cm), jardin botanique de Petrozavodsk (Carélie), sable limoneux et moraine sableuse, roche à 50-100 cm de profondeur, excavation dans un carré de 4 × 4 m autour du tronc : pas de pivot, 4 racines principales de 14 à 22 cm au tronc, 251 racines de 0,5 cm ou plus, l'essentiel entre 5 et 25 cm de profondeur, 80 % des racines à moins de 30° de l'horizontale. Roche peu profonde et excavation limitée : ne pas utiliser comme valeur d'étalement ni de profondeur.
- Smith et al. 2014 (G29) : 13 souches d'un peuplement de 70 ans arrachées à Hurum (Norvège), diamètres de souche de 19 à 47 cm, volume mesuré par pesée dans l'eau et modélisé par scan laser : volume de racines et de souche V (L) = −69,5563 + 5,7511 × D (D en cm, 86,8 % de la variance expliquée, 13 points, à ne pas extrapoler hors de 19 à 47 cm) ; 55 % du volume total dans la « souche », qui peut contenir les bases de racines ; 16 / 34 / 43 % du volume total dans les racines de diamètre ≤ 5 / 10 / 15 cm (données non montrées, moyennes). Racines tronquées par l'arrachage, ni profondeur ni étalement ; volumes et non masses. Aucune comparaison n'est faite ici avec la simulation.

**Quercus petraea (proxy congénère de *Q. robur*) : valeurs relayées du md chêne.**
- Drexhage et al. 1999 (G5, annexe H du md chêne). 28 chênes de 20 ans et 27 de 28 ans (régénération naturelle, 13 000 et 8 400 arbres/ha), forêt de Champenoux ; sols de brune podzolique à pseudogley de 0,7 à 1,0 m de profondeur sur marne et argile ; pseudogley compact. Arbres (moyenne ± écart-type, Tableau 1) :

| | Placette 32 | Placette 53 |
|---|---|---|
| Âge (ans) | 20,0 ± 1,0 | 28,0 ± 2,0 |
| DBH (cm) | 6,6 ± 1,1 | 10,1 ± 2,4 |
| Hauteur (m) | 8,8 ± 0,6 | 11,3 ± 0,8 |

  Relations (Tableaux 2 à 6) : biomasse de racines M_r (kg) = (0,099 ± 0,004) × DBH² (cm²) − (1,551 ± 0,363), R² = 0,92 ; M_r = (0,056 ± 0,002) × ΣAr (cm², cylindre 1) + (1,048 ± 0,268), R² = 0,93 (ΣAr jusqu'à environ 400 cm²). Section cumulée ΣAr = β0 · B^β1 (B = surface terrière à 1,30 m en cm², de 11,2 à 401,1 cm² soit des DBH de 3,8 à 22,6 cm, calcul) ; les cylindres 1 à 3 ne sont pas définis dans le md chêne (à lire dans le PDF avant toute comparaison) :

| Racines | Cylindre | n | β0 (ET) | β1 (ET) | R² |
|---|---|---|---|---|---|
| Toutes | 1 | 55 | 0,4153 (0,1060) | 1,3012 (0,0532) | 0,92 |
| Toutes | 2 | 55 | 0,0685 (0,0249) | 1,4611 (0,0746) | 0,89 |
| Toutes | 3 | 52 | 0,0056 (0,0052) | 1,6802 (0,1855) | 0,68 |

  Décroissance exponentielle avec la distance x (cm) à la base du tronc, ΣAr = β0 · exp(−β1 · x), sur 4 arbres (3 points chacun, distances non reprises dans le md chêne) :

| Arbre | B (cm²) | β0 | β1 | R² |
|---|---|---|---|---|
| 1 (minimum) | 11,2 | 63,79 | 0,0575 | 0,99 |
| 2 | 84,75 | 293,44 | 0,0414 | 0,97 |
| 3 | 171,7 | 474,96 | 0,0337 | 0,95 |
| 4 (maximum) | 401,13 | 1 013,65 | 0,0308 | 0,95 |

  Le md chêne écrit que les grands arbres perdent plus vite de la section avec la distance, alors que β1 baisse quand B augmente : formulation à vérifier dans le PDF avant tout usage. Les erreurs-types des deux premières lignes du tableau des β0 et β1 sont jugées suspectes par le md chêne. Les auteurs concluent que le DBH ou le diamètre proximal des racines suffit à prédire la biomasse de jeunes chênes sessiles quand le sol n'est pas restrictif ; seul un petit nombre de racines de petit diamètre atteignent la profondeur maximale mesurée de 1 m.
- Danjon et al. 1999 (G32, annexe R du md chêne). 3 chênes de 20 à 28 ans, un site (Tableau 2, p. 247) :

| Grandeur | O217 | O221 | O229 |
| --- | --- | --- | --- |
| DBH (cm) | 6,1 | 9,2 | 5,2 |
| Extension radiale maximale (cm) | 124 | 176 | 95 |
| Profondeur maximale (cm) | 87 | 150 | 110 |
| Volume de la zone de conicité rapide / volume racinaire | 0,32 | 0,24 | 0,25 |
| Section totale à l'origine des racines (cm²) | 196 | 533 | 56 |
| Ordre maximal de ramification | 6 | 6 | 5 |
| Nombre de racines | 182 | 362 | 131 |
| Nombre de racines de 2e ordre | 18 | 33 | 36 |

  Les chênes plus âgés que le pin ont beaucoup plus de racines obliques et développent progressivement un système en cœur ; le pivot et les racines verticales deviennent moins marqués quand l'arbre grandit (renvoi à Drexhage et al. 1999) ; la profondeur plus grande du chêne tient à l'âge, mais plus probablement au sol (les auteurs). La « section totale à l'origine des racines » n'est pas définie dans le md chêne (somme sur toutes les racines ou sur les seules racines proximales) : à lire dans le PDF avant toute comparaison avec la Σ D² des ST2 (§3).
- Drexhage, Huber & Colin 1999 (G6, annexe W du md chêne). 4 chênes de 32 à 34 ans (DBH de 11 à 12 cm, hauteur de 11,4 à 12,3 m), seules les racines de plus de 10 mm étant pesées : biomasse sèche de racines de 3,4 à 5,5 kg contre 28,2 à 44,4 kg pour la tige. Régression par racine, forcée par l'origine, biomasse (g) = b × section proximale (cm²), b = 13,69 / 11,79 / 14,15 / 11,09 (R² 0,92 / 0,80 / 0,97 / 0,73 ; n = 11 / 12 / 9 / 9 ; arbres 12, 13, 14 et « 15 » tel qu'imprimé, alors que le Tableau 1 porte 12, 13, 14 et 16) ; section proximale jusqu'à environ 110 cm², biomasse jusqu'à environ 1 800 g. La masse d'une racine est donc proportionnelle à sa section proximale ; les auteurs notent aussi des sections non circulaires et une croissance radiale des racines plus faible et plus variable que celle de la tige.

**Aesculus hippocastanum (espèce cible) et proxys : valeurs relayées du md marronnier.**

- **Fini et al. 2020** (G35 ; annexes B et W.1 du md marronnier). Arbres de pépinière plantés en 2004 et laissés 5 ans sans perturbation, sol limoneux ; arbres témoins (non tranchés) seulement. DBH initial (juin 2009) : 9,30 cm pour *Aesculus*. Croissance du DBH des témoins : environ 1,5 / 1,5 / 1,2 / 1,1 cm par an en 2009, 2010, 2011 et 2012 (lecture graphique de la fig. 2B), soit 14 à 15 cm environ 44 mois plus tard (somme, calcul du md marronnier). Surface du système racinaire (π × rayon nord-sud × rayon est-ouest ; racines de 2 mm et plus dégagées dans des tranchées de 70 cm de profondeur ; mesurée juste après l'excavation en 2009, puis en 2012 sur les figures ; lecture graphique de la fig. 3, ± 0,2 m² et ± 0,01 m² par cm²) :

| Témoins | 2009 | 2012 |
|---|---|---|
| *Aesculus*, surface du système (m²) | 12,35 | 15,20 |
| *Aesculus*, rayon équivalent √(A/π) (m, calcul du md marronnier) | 1,98 | 2,20 |
| *Aesculus*, rapport à la section du tronc (m² par cm², fig. 3C-D) | 0,86 | 0,69 |
| *Tilia × europaea*, surface du système (m²) | 26,1 | 34,4 |
| *Tilia × europaea*, rayon équivalent (m) | 2,88 | 3,31 |

  Réserves du md marronnier (annexes B et W.1). Le rapport à la section du tronc est **non reproductible** : environ 0,18 avec le DBH, soit 4,7 fois moins ; le texte donne 0,77 et 1,50, moyennes de deux dates : ne pas l'utiliser en valeur absolue. Les pourcentages de croissance des témoins sont inversés dans le texte de l'article (+ 23 % pour *Aesculus* et + 32 % pour *Tilia* d'après les surfaces lues) et les rayons nord-sud et est-ouest ne sont pas reconstituables (système ovale, plus long perpendiculairement à la rangée de plantation) ; ces incohérences viennent du texte, pas de la lecture des figures. La mesure est une surface de projection de racines de 2 mm et plus, pas une portée maximale. Profondeur : presque toutes les racines au-dessus de 70 cm d'après l'observation visuelle pendant les tranchées, qui descendaient elles-mêmes à 70 cm (profondeur non mesurée, pas de pourcentage) ; la légende de la fig. A.2 du supplément dit que la plupart sont dans les 35 premiers cm (photo non fournie, espèce non précisée).
- **Dahlhausen et al. 2016** (G36 ; annexe Q.2). *A. hippocastanum*, arbres urbains de Munich (2013), n = 231 (tableau 2) :

| Grandeur | Moyenne | Plage |
|---|---|---|
| DBH (cm) | 63,6 | 27,2 à 116,9 |
| Âge à hauteur de poitrine (ans) | 118 | 17 à 249 |
| Hauteur (m) | 16,1 | 7,4 à 27,2 |
| Rayon de couronne (m) | 5,5 | 2,9 à 9,0 |
| Surface non pavée (m²) | 15,08 | 1,0 à 100,0 |
| Confinement SCON (1 − surface non pavée / projection de la couronne) | 0,83 | 0,00 à 0,99 |

  Valeurs de couronne, pas de racine. Effet de la surface non pavée sur l'accroissement de surface terrière (tableau 6, modèle sur les années après 1980) : α1 = −0,4056 (écart-type 0,1306, p = 0,0022), mais les auteurs jugent l'influence faible chez *A. hippocastanum* à Munich ; le mécanisme avancé (manque d'eau sous revêtement) n'est pas un résultat de l'étude. Aucune mesure de racine.
- **Plichta, Úradníček & Gebauer 2022** (G37 ; annexe S.1). Forêt alluviale du Soutok (Moravie du Sud), chernozem, nappe à 3-4 m ; 5 arbres solitaires de ≈ 50 ans et 10 de ≈ 100 ans (5 solitaires, 5 en peuplement ouvert) ; âge déterminé sans méthode décrite. Circonférence moyenne (hauteur de mesure non précisée dans le md) : 58,8 ± 16,1 cm à ≈ 50 ans (hauteur 9 ± 3,3 m) ; 311,9 ± 87,8 cm pour les solitaires de ≈ 100 ans (15,4 ± 2,5 m) ; 146 ± 24,6 cm en peuplement (21 ± 1,2 m). Soit des DBH de ≈ 18,7 / 99,3 / 46,5 cm (calcul : circonférence / π). Le md marronnier juge la circonférence de 311,9 cm difficile à concilier avec 0,6 mm par an de croissance radiale (son raisonnement, non vérifié). Aucune valeur de racine : seulement des hypothèses des auteurs (profondeur d'enracinement contrainte par le sol et la nappe). Comparaison avec le DBH du projet : §14.19.
- **Lois de rayon selon le DBH** (Day et al. 2010a, G39, annexe E ; Gerhold & Johnson 2003, G40, annexe F ; relayé ; fiabilité C du md marronnier, **à ne pas utiliser comme cible**). Courbe générique de Day : rayon maximal ≈ 3,1 m à 9,3 cm de DBH, plafond ≈ 5,3 m ; 9 des points viennent de Gerhold & Johnson (46 arbres, 8 cultivars de 4 genres, aucune des 3 espèces), dont la portée est une somme des deux côtés de l'arbre. La mesure (racine la plus longue) diffère de celle de Fini et al. (rayon équivalent de surface) : le 3,1 m de la courbe et le 2,0 m de Fini au même DBH de 9,3 cm ne se comparent pas. Les régressions détaillées sont dans une autre rubrique de l'extraction du md marronnier, non reçue ici.
- **Hêtre, proxy d'*Aesculus*** (Kovačević & Sebera, poster, G41 ; lu en entier côté marronnier). Un *F. sylvatica* de DBH 13 cm et 15,5 m de hauteur (forêt de Křtiny), excavé à l'Airspade et scanné en 3D : volume 0,021 m³, 82 branches, 236,23 m au total, diamètre moyen 1,7 cm (0,7 à 5,4) ; âge non donné. Un arbre, sans portée statistique.

**Arbres de digues (Vennetier et al. 2015, G38 ; annexes I et W.2 du md marronnier ; fig. 6 relue sur recapture, ± 0,1 cm/m).** 106 arbres adultes de 10 espèces (25 à 70 cm de diamètre), extraits de digues françaises ; racines mesurées jusqu'à 2 mm. Définitions (annexe I du md marronnier, ligne 308, non reçue ici) : Dec = (diamètre proximal − diamètre distal) / longueur de la racine, en cm de **diamètre** par m (celle du rayon en vaut la moitié, calcul du md marronnier), hors zone de décroissance rapide du pied et avec les pertes aux branchements ; ramification = branches de plus de 2 mm par m ; décroissance par segment (Tap) en cm/m. Codes des groupes : R, S, T = racines courantes, courtes, pivots (d'après le md marronnier) ; B, I, L = grosses, intermédiaires, petites ; c, f = matériau grossier, fin. Valeurs globales du texte : Dec 0,96 cm/m pour R contre 4,0 pour S et 4,7 pour T ; Dec baisse quand le diamètre augmente (r² = 0,53) ; ramification 7,07 (petites), 5,95 (intermédiaires), 5,02 (grosses), 5,91 (fin) contre 5,62 (grossier) ; moins de 4 branches par m pour 85 % des R contre 22 % des S et 16 % des T. Groupes à effectif suffisant (tableau 7 ; * = effectif trop faible, hors tests) :

| Groupe | Dec c (cm/m) | Dec f (cm/m) | Ramification c (par m) | Ramification f (par m) |
|---|---|---|---|---|
| RB (courantes, grosses) | 2,55 | 3,13 | 3,27 | 2,78 |
| RI (courantes, intermédiaires) | 1,05 | 1,35 | 3,02 | 4,39 * |
| SB (courtes, grosses) | 7,62 | 8,03 | 7,62 | 6,42 |
| SI (courtes, intermédiaires) | 3,48 | 3,50 | 7,12 | 9,28 * |
| TB (pivots, grosses) | 10,14 | 13,58 | 7,12 | 9,58 |

  Érables et chênes (fig. 6, toutes racines confondues ; lecture graphique ± 0,1 cm/m pour Dec, ± 0,1 branche/m pour la ramification, ± 0,05 cm/m pour Tap) :

| Groupe | Dec : médiane ; moyenne (cm/m) | Ramification : médiane ; moyenne (par m) | Tap : médiane ; moyenne (cm/m) |
|---|---|---|---|
| Érables (*A. campestre* et *A. negundo*, 8 arbres) | 1,7 ; 2,5 | 2,95 ; 4,1 | 0,75 ; 1,51 |
| Chênes (*Q. pubescens*, 15 arbres, et *Q. ilex*, 2, non séparés) | 2,0 ; 3,2 | 2,3 ; 3,4 | 1,28 ; 2,33 |

  Les érables ne se distinguent pas nettement des autres groupes (les auteurs ne signalent aucune différence) ; le chêne a la décroissance par segment la plus élevée des 8 groupes. Aucune valeur propre à *Aesculus* ni à *Q. robur* ; les valeurs de l'érable sont celles que le md marronnier retient comme proxy. Quartiles et groupes non repris (peuplier, robinier, frêne, saule, mélèze, pin sylvestre) : annexe W.2 du md marronnier. Aucune conversion de Dec en T(D) ni comparaison avec les T du §4 (§4, dernier paragraphe).

**Quercus robur et Fraxinus excelsior de 90-95 ans (Tatarinov, Urban & Čermák 2008, G34 ; annexe X.6 du md marronnier, relayé du md chêne qui a lu le texte intégral).** Plaine inondable de la Dyje (argile en surface, graviers sous 100-120 cm, nappe liée à la rivière) ; technique des « clumps » : enveloppes de racines et volume de sol habité, donc les racines fines sont connues par des enveloppes. Les équations en surface terrière et le tableau 3 sont jugés inutilisables par le md chêne.
- Profondeur maximale d'enracinement : 1,5 à 1,8 m pour le chêne (7 arbres, DBH 28 à 69,7 cm) ; 1,2 à 2 m pour le frêne. Maximum du volume de sol habité à 40-110 cm, lié au DBH par y = −0,38 − 0,0076 · DBH (m, r² = 0,40 ; signes rétablis sur la fig. 4c par le md chêne), soit environ 0,6 m à DBH 28 cm et 0,9 m à 70 cm (calcul du md chêne).
- Diamètre moyen du système racinaire (« pot ») : y = 2,39 · e^(0,025 · DBH) (m, r² = 0,81, une seule équation pour chêne et frêne) : 4,8 / 9,5 / 13,7 m à DBH 28 / 55 / 69,7 cm, soit un rayon moyen de 2,4 / 4,7 / 6,8 m (calculs du md chêne) ; moyenne d'extension radiale, pas portée maximale ; l'aire de projection du pot de l'arbre moyen est de 52 m², soit 58 % de celle du houppier (90 m²).
- Répartition verticale du volume de sol habité (chêne et frêne confondus, couches de 20 cm) : 14 % en 0-40 cm, 33 % en 0-60 cm, 69 % en 0-100 cm, 31 % sous 100 cm, maximum à 60-80 cm, rien sous 2 m. C'est un volume d'enveloppe, pas une longueur de racine ; le maximum à 40-100 cm est contraire à la plupart des travaux cités par les auteurs, qui invoquent l'eau souterraine.

## 13. Résultats de validation

Conditions : sandbox sol 1, sans rue, graine 7, 50 arbres (mesures détaillées sur 3 arbres), option B (c = 1,0), proxy Betula pour les feuillus. La géométrie est celle d'avant l'option B (racines par sous-type, segments, profondeurs, tortuosités, hors grille : Picea 15, Quercus 4, Aesculus 0 sur 50 arbres).

Le tableau ci-dessous et les suivants (collet, Σ D², masses) ont été mesurés avec ST1 d'*Aesculus* à a = 1,40 cm, un pivot de *Quercus* à 1,0 cm/j et une grille de 34 couches (fond à 306 cm). Les XML et la grille actuels diffèrent. Les profondeurs maximales sont données plus bas avec les XML actuels.

**À 120 ans.**

| Indicateur | Picea | Quercus | Aesculus |
|---|---|---|---|
| Collet mesuré (cm) ; attendu DBH/2 = 35,11 + r0 | 35,31 | 35,54 (max) | 36,62 (max 36,67) |
| Échelle s au collet (médiane, min-max) | 12,59 (11,36-15,30) | 85,12 (68,39-88,40) | 58,96 (54,25-66,57) |
| Σ D² ST2 / D² collet | 0,99 | 0,97 | 0,98 |
| ST2 le plus épais / collet | 0,49 | ≤ 0,46 | 0,47 |
| Masse occupation | 0,01171 | 0,01387 | 0,01595 |
| Masse major (part) | 0,00577 (49 %) | 0,01020 (74 %) | 0,00743 (47 %) |
| Voxels ≥ 0,99 (sur 139 264) | 20 | ≈ 28 | 24 |
| ST2 effilement à 1 / 2 / 4 m | 0,36 / 0,21 / 0,11 | 0,47 / 0,31 / 0,18 | 0,48 / 0,31 / n.d. |
| ST4 / ST6 / ST7 à 1 m | 0,33 / 0,24 / 0,27 | 0,17 / 0,23 / 0,28 | 0,33 / 0,34 / 0,29 |
| ST1 à 1 m | n.d. | 0,08 | n.d. |
| Rayon max ST2 (cm) | 17,30 | 16,42 | 17,22 |
| Rayon max ST4 / ST6 / ST7 (cm) | 1,71 / 1,21 / 0,75 | 4,95 / 2,77 / 1,71 | 4,45 / 3,34 / 1,67 |
| Fond / suivante, longueur (occupation, major) | n.d. | 2,66 (1,75 ; 1,36) | 1,66 (1,12 ; 1,27) |

**Selon l'âge** (collet médian en cm ; s médian ; Σ D² ; masse d'occupation et part major).

| Âge | DBH/2 | Picea | Quercus | Aesculus |
|---|---|---|---|---|
| 5 ans | 2,36 | 2,55 ; s 0,73 ; 1,03 ; 0,00154 (6 %) | 2,74 ; s 0,95 ; 0,96 ; 0,00525 (4 %) | 3,86 ; s 19,2 ; 0,65 ; 0,00060 (38 %) |
| 20 ans | 7,66 | 7,86 ; s 1,12 ; 1,00 ; 0,00694 (11 %) | 8,05 ; s 4,63 ; 0,97 ; 0,00955 (16 %) | 9,17 ; s 16,8 ; 0,91 ; 0,00537 (29 %) |
| 50 ans | 16,68 | 16,88 ; s 3,16 ; 0,99 ; 0,00994 (26 %) | 17,07 ; s 20,0 ; 0,97 ; 0,01124 (43 %) | 18,19 ; s 19,6 ; 0,97 ; 0,01168 (28 %) |
| 120 ans | 35,11 | 35,31 ; s 12,6 ; 0,99 ; 0,01171 (49 %) | 35,54 ; s 85 ; 0,97 ; 0,01387 (74 %) | 36,62 ; s 59 ; 0,98 ; 0,01595 (47 %) |

**Profondeur maximale avec les XML actuels** (cm, moyenne sur 50 arbres, sandbox sol 1, sans rue, graine 7).

| Âge | 2 ans | 5 ans | 10 ans | 20 ans | 50 ans | 120 ans |
|---|---|---|---|---|---|---|
| Picea | 40 | 61 | 96 | 131 | 150 | 152 |
| Quercus | 87 | 202 | 317 | 406 | 413 | 413 |
| Aesculus | 43 | 89 | 154 | 241 | 365 | 408 |

À 50 ans, selon le type de sol (15 arbres, sols 2 à 10) :

| Sol | Picea | Quercus | Aesculus |
|---|---|---|---|
| 2 medium_uniform | 143 | 410 | 302 |
| 3 compacted_uniform | 63 | 73 | 72 |
| 4 very_compacted | 63 | 73 | 72 |
| 5 sandy_dry | 119 | 397 | 217 |
| 6 clayey_wet | 138 | 401 | 253 |
| 7 compacted_top | 132 | 418 | 346 |
| 8 hardpan_below | 59 | 73 | 72 |
| 9 hard_base_at_50 | 64 | 73 | 72 |
| 10 sand_over_clay | 124 | 374 | 222 |

Avec les réglages des tableaux précédents (grille de 34 couches), aucune saturation aux âges du tableau « Selon l'âge » (9 à 28 voxels ≥ 0,99 sur 139 264).

**Sensibilité à c = 1,2** (120 ans ; collet attendu 42,13 cm + r0). Picea : collet 42,33 cm, s 18,09 (× 1,44), Σ D² 0,99, masse 0,01226 (+ 4,7 %), major 54 %. Quercus et Aesculus : collet écrêté à 40,00 cm par le plafond (§10), donc Σ D² (1,10 ; 1,17) et parts major (79 % ; 59 %) faussés ; masses 0,01481 (+ 6,8 %) et 0,01682 (+ 5,5 %), à lire en qualitatif.

Avant l'option B (120 ans) : Picea s 1,70, masse 0,01000, major 0,00178 (18 %) ; Quercus s 11,73, masse 0,01091, major 0,00340 (31 %) ; Aesculus s 8,71, masse 0,01327, major 0,00277 (21 %). Avant le proxy Betula (feuillus) : Quercus s 5,36, masse 0,01055, major 0,00223 (21 %) ; Aesculus s 3,00, masse 0,01287, major 0,00218 (17 %). L'effilement de ST2 mesuré (0,47-0,48 / 0,31 / 0,18) colle à T (0,48 / 0,32 / 0,20).

**Contrôles indépendants** : s, masses, major/total, profil du pivot, nombre de racines proximales, rayons maximaux, T de Kalliokoski 2010 (Tableau 4). Σ D² ≈ 1, effilement ST2 = T et collet = DBH/2 + r0 sont vrais par construction : ce ne sont pas des tests de réalisme, mais des tests de la chaîne (loi d'âge, schéma B, fusion, continuité).

## 14. Limites connues et points à recontrôler

1. **Collet et DBH** : option B appliquée et validée (§2, §13) ; c = 1,0 reste non sourcé.
2. **α** : 0,6 n'est donné par aucune série de l'article ni soutenu par Thamm 2019 ; α = 0,85 (allométrie du projet) est proche de α ≈ 1,0 des séries (§2).
3. **Feuillus** : k, α et plafond communs aux 3 espèces (allométrie du projet, §2) ; effilement par proxy Betula ; Δ = 2 sourcé seulement pour Picea et Betula.
4. **s élevé à 120 ans** (12,6 / 85 / 59 avec l'option B) : l'excès de section au collet imposé par le DBH est s fois celui que donnent les rayons primaires de la simulation. L'architecture simulée ne s'étoffe plus guère après 50 ans (nombre de segments, §8) alors que le DBH continue de croître. Limite assumée, sans ajuster les proxys pour la réduire.
5. **Effilement de ST4/6/7 sous T** : l'argument « sous le seuil major » ne tient plus pour ST4/ST6 des feuillus (§8).
6. **Pivot de Quercus en crayon** (§5) et loi de pivot non sourcée.
7. **Fond de grille** (rapports mesurés avec 34 couches) : longueur du fond / suivante de 2,66 chez Quercus (fond issu de ST7 à 52 % et ST2 à 33 %), 1,66 chez Aesculus (ST6 72 %, ST7 28 %), rien chez Picea. En regard : profondeur moyenne de Betula mature 0,74 m (maximum 2,65 m) et *Q. pubescens* surtout à moins de 0,6 m ; les feuillus simulés sont plus profonds. *Q. petraea* de 20 à 28 ans : profondeur maximale de 87 / 150 / 110 cm sur 3 arbres (Danjon et al. 1999, Tableau 2, §12.1), arbres à comparer aux 406 cm simulés à 20 ans. À traiter avec l'affinage des XML (profondeur de ST7 et ST2 de Quercus, de ST6 et ST7 d'Aesculus), ou par un masque de la dernière couche à l'entraînement. Autres mesures de profondeur (relayées du md marronnier, §5 et §12.1) : *Q. robur* de 90-95 ans en plaine inondable à nappe proche, profondeur maximale de 1,5 à 1,8 m sur 7 arbres de DBH 28 à 69,7 cm (Tatarinov et al. 2008, G34 ; le md chêne juge que la profondeur dépend sans doute de l'eau), alors que le DBH du projet est de 56 à 58 cm à 92-95 ans (calcul) ; charpentières adultes de *Q. rubra* à 30 cm de profondeur en moyenne (5 à 50 cm) sur 17 m, pénétration rarement au-delà de 1 m dans des sols à horizon C ferme (Lyford 1980, G23) ; racines d'*Aesculus* de 5 ans presque toutes au-dessus de 70 cm, mais dans des tranchées de 70 cm (Fini et al. 2020, G35 : profondeur non mesurée ; *Aesculus* simulé : 89 cm à 5 ans). Les 413 cm simulés pour Quercus à 50 et 120 ans (sol 1) valent 2,3 à 2,8 fois la profondeur maximale de *Q. robur* de 90-95 ans (calcul). Sites, nappes et méthodes diffèrent. Le sol argileux humide simulé ne réduit pas la profondeur du chêne (401 cm à 50 ans, §13), alors que les sols compactés la limitent à environ 73 cm. Les profondeurs de Quercus et d'Aesculus dépassent le fond de la grille (360 cm) : la partie située dessous n'est pas voxelisée. XML inchangés, limite à reprendre avant un nouveau jeu de données.
8. **Loi d'effilement unique pour tous les âges** (peuplement mature) alors que l'effilement de l'axe principal est plus raide aux stades sapling et pole qu'au stade mature (§4), et nombre de ST2 constant alors qu'il croît avec l'âge (§9) : Picea 12,0, Quercus 9,3 et Aesculus 7,3-7,7 à 5 ans comme à 120 ans. Aux jeunes âges : avec ST1 d'Aesculus à a = 0,40 cm, le collet attendu à 5 ans est DBH/2 + r0 ≈ 2,76 cm (calcul), Σ D² non mesuré ; Quercus atteint déjà 202 cm de profondeur à 5 ans et 406 cm à 20 ans (§13).
9. **Nombre de ST2** de Quercus (9,3) et d'Aesculus (7,7) sous les plages de Betula et de *Q. pubescens* ; dans les 5 à 15 de Day et les 5 à 10 de Lyford, sous les 10 à plus de 50 de Vennetier (§9).
10. **Petit échantillon** (3 arbres par espèce pour les mesures détaillées).
11. **Tableau 7 de Kalliokoski 2008** : incohérences internes (§4 ; Tableau 7 et Fig. 4 relus sur captures, §18) ; **Trees 2010** : les p et q par ordre (Tableau 3) ne sont pas utilisés dans le code. Réserves de lecture de Trees 2010 (relayées du md épicéa) : (a) pente de 0,78 pour la longueur de l'épicéa au Tableau 8, contre 0,80 dans la légende de la Fig. 6 ; (b) sans conicité, facteurs de 1,6 à 1,8 (longueur) et de 2,4 à 5,4 (masse) dans les résultats, contre +10 % et +24 % de masse dans la discussion, sans que le texte précise si les deux tests sont les mêmes ; (c) les moyennes agrégées du texte ne se retrouvent pas par moyenne simple des lignes du Tableau 3 (épicéa 1,94 contre 1,80), probablement une pondération par observations non précisée (hypothèse du md épicéa) ; (d) trois définitions de la profondeur pour un même jeu de données (Tableau 4 de 2008 : maximale de 0,64 à 1,62 m et « moyenne » de 0,16 à 0,56 m ; Tableau 9 de 2010 : moyenne des maxima par racine de 0,4 à 1,3 m) ; (e) étalement à 28 ans de 3,3 m en 2010 et de 3,2 m en 2008 ; (f) la longueur de 2 m de la ZRT chez les arbres de 50 ans vient de la thèse et non de l'article de 2010. Limites relevées par les auteurs : un seul site boréal (podzol pierreux), 1 à 3 racines par arbre et non des systèmes complets, racines de plus de 2 mm seulement, effets du stade et de la fertilité confondus (un peuplement par combinaison), arbres dominants ou codominants.
12. **Âge de simulation** : l'âge d'un arbre est transmis à la simulation (`--age` du sandbox, `age_years` du dataset), qui avance par pas de temps jusqu'à cet âge (`tree/growth.py`). Le `simulationTime` du bloc `<seed>` des XML reste à 43 800 jours.
13. **Essai c = 1,2** : le plafond de 40 cm est resté actif pour Quercus et Aesculus ; seul le résultat de Picea est exploitable (§10, §13).
14. **Profondeur de Picea aux jeunes âges** : à 20 ans, la profondeur maximale simulée est de 131 cm (moyenne sur 50 arbres, §13), contre 64 cm (15 ans) et 83 cm (28 ans) mesurées sur racines échantillonnées (Kalliokoski 2008, Tableau 4, §12.1) ; à 50 et 120 ans, 150 et 152 cm simulés contre 162 et 161 cm à 41 et 55 ans. Les valeurs observées viennent de 1 à 3 racines par arbre (profondeur du système possiblement sous-estimée) et de distances sans correction du relief (possiblement surestimées) ; le modèle des auteurs surestime lui aussi la profondeur maximale de 1,3 à 3,2 fois (Tableau 9, §12.1). Aucun ajustement ; à regarder avec l'affinage par tranches d'âge (§14.8).
15. **DBH de *Q. petraea* et allométrie du projet** : Drexhage et al. 1999 mesurent un DBH de 6,6 et 10,1 cm à 20 et 28 ans en régénération naturelle dense (13 000 et 8 400 arbres/ha) ; l'allométrie du projet donne 15,3 et 20,4 cm aux mêmes âges (calcul), soit 2,3 et 2,0 fois plus. L'écart est du même type que pour *Picea* (§2), en plus marqué. Leurs relations entre DBH, surface terrière et section de racines couvrent des DBH de 3,8 à 22,6 cm (calcul) : aucune extrapolation aux 70 cm du projet à 120 ans n'a été faite (§12.1). Aucun changement.
16. **Effilement d'une charpentière de *Q. rubra*** : une charpentière de 17 m (Lyford 1980, Tableau I, G23, relayé) passe de 254 mm au pied à 90 / 42 / 35 / 18 / 12 mm à 1 / 2 / 3 / 4 / 5 m, 11 mm de 6 à 9 m et 2 mm de 15 à 17 m. Rapporté au diamètre du pied, cela donne 0,35 / 0,17 / 0,07 à 1 / 2 / 4 m (calcul), contre T = 0,48 / 0,32 / 0,20 pour les ST2 des feuillus (§4). Un seul exemple, d'un chêne du même genre, avec un diamètre de départ pris au pied de l'arbre : une conicité plus raide que celle du proxy Betula, signalée sans conclusion ni changement.
17. **Arrêt de l'épaississement des racines mineures** : chez *P. sitchensis* (proxy, 4 systèmes de 34 ans, plants repiqués, gley tourbeux d'Écosse ; Coutts & Lewis 1983, G27, relayé), les 3 à 11 racines « majeures » sont largement déterminées entre 3 et 8 ans, et la croissance en épaisseur des « mineures » (2,5 cm² ou moins à 20 cm du collet) ralentit 7 à 10 ans après la plantation puis s'arrête, alors qu'elles restent vivantes. Le post-traitement épaissit au contraire toutes les structurales (§1). Aucune conclusion, aucun changement.
18. **Section ronde** : CPlantBox décrit une racine par un rayon, donc une section ronde. Le md épicéa (§4.7) relève que les racines structurales proches du tronc sont aplaties (rapport de 4 à 1 entre le dessus et le dessous à 0,5 m ; proxy *P. sitchensis*), sans préciser si cette valeur vient de Nicoll et al. 2006 (G30) ou de Ray & Nicoll 1998 (G31) : l'épaisseur verticale des charpentières proches du collet serait sous-estimée, ce qui compte pour l'occupation des voxels sous voirie. À tester, aucun changement.
19. **DBH du projet et *A. hippocastanum* mesuré** (§12.1, relayé du md marronnier ; calculs de ma part avec 1,2 · âge^0,85). Munich, arbres urbains de 118 ans en moyenne (âge à hauteur de poitrine) : DBH moyen de 63,6 cm contre 69,2 cm pour le projet (1,09 fois). Forêt alluviale du Soutok : à ≈ 50 ans, DBH de ≈ 18,7 cm (circonférence moyenne de 58,8 cm divisée par π) contre 33,4 cm pour le projet (1,8 fois) ; à ≈ 100 ans, ≈ 99,3 cm pour les arbres solitaires (circonférence de 311,9 cm) contre 60,1 cm (0,6 fois) et ≈ 46,5 cm en peuplement (1,3 fois) ; l'âge de ces arbres a été déterminé sans méthode décrite. Les témoins de Fini et al. 2020, arbres de pépinière 5 ans après la plantation (âge réel inconnu), ont un DBH de 9,3 cm (le projet atteint 9,3 cm à 11 ans) et le gagnent de 1,1 à 1,5 cm par an, contre ≈ 0,7 cm par an pour l'allométrie du projet à 11-19 ans. Les écarts vont dans les deux sens selon la source et l'âge est incertain partout : aucune conclusion, aucun changement de c ni de l'allométrie. Aucun diamètre au collet d'*Aesculus* adulte n'a été trouvé (les valeurs de semis de pépinière d'un et trois ans du md marronnier, niveau résumé seul, ne sont pas reprises).

## 15. Reste à faire

- Partie B, autre commit : affinage des XML par tranches d'âge (2, 5, 10, 20, 50, 120 ans), fond de grille, profondeur de Quercus et d'Aesculus (§14.7), nombre de ST2 (option).
- Contrôle avec rue ; tester qu'une scène lancée seule et la même scène lancée après une autre donnent le même résultat.
- Documentation : partie littérature (§16) ; de légers ajustements du code ou des XML sont possibles si des sources pertinentes apparaissent.
- Perspective (ancien Stage 3) : intégrer la croissance secondaire dans `Root::simulate(dt)` de CPlantBox pour que le diamètre rétroagisse sur la conductance axiale (Kx ∝ r⁴) et l'élongation, comme OpenSimRoot (Postma et al. 2017, *New Phytol.* 215(3):1274-1286). La branche `perennial2026` de CPlantBox (Fichtl et al. 2026, preprint, vigne) implémente déjà une croissance radiale secondaire par segment, linéaire en fonction de l'âge du segment (D = D0 + g_D · âge ; g_D ajusté sur les racines principales de vignes de 48 ans), couplée à la conductance : piste pour cette perspective, avec une plante pérenne non arborée comme seul proxy.

## 16. Références (statut après vérification)

Le champ ID (G1, G2, ...) identifie la source dans ce document. Les DOI sont ceux trouvés chez l'éditeur, dans un registre de DOI ou dans des catalogues concordants (précisé quand ce n'est pas l'éditeur) : « non trouvé » ou « non confirmé » sinon.

| ID | Référence complète | DOI | Espèce et nature | Niveau de lecture | Accès | Utilisée en | Statut |
|---|---|---|---|---|---|---|---|
| G1 | Kalliokoski, Nygren & Sievänen 2008, « Coarse root architecture of three boreal tree species growing in mixed stands », *Silva Fennica* 42(2):189-210 (silvafennica.fi/pdf/252) | 10.14214/sf.252 | *Picea abies* (cible) ; *Betula pendula* (proxy des feuillus) ; *Pinus sylvestris* | Texte relu : Éq. 2, Tableaux 1, 3, 4, 7 confirmés ; Tableau 7 (lignes utilisées) et Fig. 4 relus sur captures le 8 déc. (§18) ; réserves §4 | Libre (CC BY-SA 4.0 d'après la page de la revue) | §2, §3, §4, §9, §12, §14 | Retenu (Picea) ; proxy (Betula) |
| G2 | Kalliokoski, Sievänen & Nygren 2010, « Tree roots as self-similar branching structures: axis differentiation and segment tapering in coarse roots of three boreal forest tree species », *Trees* 24:219-236 | 10.1007/s00468-009-0393-1 | *Picea abies* (cible) ; *Betula pendula* (proxy des feuillus) ; *Pinus sylvestris* | PDF relu : Éq. 5-6, Tableaux 2-4 ; légende de la Fig. 9 lue (§18) | PDF détenu par Marius | §3, §4, §9, §13, §18 | Retenu (Picea) ; proxy (Betula) |
| G3 | Kalliokoski, thèse 2011, *Dissertationes Forestales* 121 (67 p.) (dissertationesforestales.fi/pdf/1907) ; titre non relevé dans le md | 10.14214/df.121 | *Picea abies*, *Betula pendula*, *Pinus sylvestris* | Texte intégral lu côté épicéa (pages 1 à 67, S7) ; p, q, ZRT, répartition en profondeur relayés (§4, §12.1) ; année, numéro et DOI confirmés par la page de la thèse | Libre (PDF de la série) | §4, §12.1 | Conservé |
| G4 | Di Iorio, Lasserre, Scippa & Chiatante 2005, « Root system architecture of *Quercus pubescens* trees growing on different sloping conditions », *Ann. Bot.* 95:351-361 | 10.1093/aob/mci033 | Même genre (*Q. pubescens*, adulte, sol argileux compact, pente), pas *Q. robur* | PDF relu ; Fig. 3 lue (nombres écrits sur la figure, §18) | Libre (PMC4246836) | §5, §9, §12, §18 | Retenu (même genre) |
| G5 | Drexhage, Chauvière, Colin & Nielsen 1999, « Development of structural root architecture and allometry of *Quercus petraea* », *CJFR* 29(5):600-608 | 10.1139/cjfr-29-5-600 (fourni par Marius côté chêne, non recoupé : le PDF n'imprime pas de DOI ; revue, volume et pages confirmés par l'en-tête du PDF) | Même genre (*Q. petraea*, arbres de 20 et 28 ans), pas *Q. robur* | Texte intégral lu côté chêne (S14, annexe H) ; équations et tableaux relayés (§12.1) ; non relu ici | Libre (ResearchGate d'après le md chêne) | §12, §12.1, §14.15 | Retenu (proxy congénère) |
| G6 | Drexhage, Huber & Colin 1999, « Comparison of radial increment and volume growth in stems and roots of *Quercus petraea* », *Plant Soil* 217(1-2):101-110 | 10.1023/A:1004647418616 (recoupé côté chêne par le nom du fichier PDF téléchargé ; non imprimé sur le PDF) | Même genre (*Q. petraea*, 4 arbres de 32 à 34 ans), proxy du chêne | Texte intégral lu côté chêne (S27, annexe W) ; tableaux 1 et 2 relayés (§12.1) ; non relu ici | PDF téléchargé par Marius côté chêne | §12.1, §16 | Proxy ; valeurs relayées |
| G7 | Drexhage & Gruber 1998, « Architecture of the skeletal root system of 40-year-old *Picea abies* on strongly acidified soils in the Harz Mountains (Germany) », *CJFR* 28(1):13-22 | 10.1139/x97-181 | *Picea abies*, 15 arbres de 40 ans (Harz) | Référence confirmée ; texte non lu (non obtenu) ; aucune valeur utilisée ici | Non obtenu | §17 (la source reste dans le md épicéa) | Retrait prévu en phase 6 |
| G8 | Oppelt, Kurth & Godbold 2001, « Topology, scaling relations and Leonardo's rule in root systems from African tree species », *Tree Physiol.* 21(2-3):117-128 | 10.1093/treephys/21.2-3.117 | Arbres fruitiers et arbuste africains, sans lien avec les 3 espèces : appui générique (§3) | Référence confirmée ; résumé lu ; texte intégral non trouvé | Non vérifié | §3 | Retrait prévu en phase 6 (sans apport au code ni au projet) |
| G9 | Thamm, Sanegre-Sans, Paisley, Meader, Milhinhos, Contera & Agusti 2019, « A simple mathematical model of allometric exponential growth describes the early three-dimensional growth dynamics of secondary xylem in Arabidopsis roots », *R. Soc. Open Sci.* 6(3):190126 | 10.1098/rsos.190126 | *Arabidopsis thaliana* (racines jeunes) : ne soutient pas α | Niveau non noté dans le md | Libre (PMC6458390) | §2, §14.2 | Retrait prévu en phase 6 (reformuler §2 et §14.2 sans cette référence) |
| G10 | Puhe 2003, « Growth and development of the root system of Norway spruce (*Picea abies*) in forest stands: a review », *For. Ecol. Manag.* 175(1-3):253-273 | 10.1016/S0378-1127(02)00134-2 (deux catalogues tiers concordants, non confirmé chez l'éditeur) | *Picea abies* (synthèse) ; ne donne ni k ni α | Titre corrigé ; niveau de lecture non noté dans le md | Non vérifié | §17 | Retrait prévu en phase 6 |
| G11 | Postma, Kuppe, Owen, Mellor, Griffiths, Bennett, Lynch & Watt 2017, « OpenSimRoot: widening the scope and application of root architectural models », *New Phytol.* 215(3):1274-1286 | 10.1111/nph.14641 | Générique (outil de modélisation des racines) | Pages corrigées ; niveau de lecture non noté dans le md | Libre (PMC5575537) | §15, §17 | Retenu (perspective) |
| G12 | Grabosky, Pattanshetti, Zhang, Blake, Casario, Koeser & Miesbauer 2025, « Testing a Modified Pipe Model Approach to Predict Cross-Sectional Area of Tree Roots at Specific Distances from the Tree », *Arboric. Urban For.* 51(1):14-28 | 10.48044/jauf.2024.027 | *Platanus × hispanica*, *Tilia cordata*, *Liquidambar styraciflua* (étude 1, 9 arbres de plus de 50 ans après plantation, DBH 25-45 cm), *Fraxinus pennsylvanica* (étude 2, 29 arbres de 9 ans) ; aucune des 3 espèces du projet | Texte lu en entier ; section racinaire plutôt décroissante avec la distance, sans relation avec le DBH (réplication faible) ; aucune valeur à reprendre dans les paramètres | Lu sur le web ; libre sur ResearchGate d'après Marius ; licence non vérifiée | §16 seulement ; extraction transverse sols urbains (B-croissance) | Conservé pour la phase 4 |
| G13 | Danjon, Fourcaud & Bert 2005, « Root architecture and wind-firmness of mature *Pinus pinaster* », *New Phytol.* 168(2):387-400 | 10.1111/j.1469-8137.2005.01497.x | *Pinus pinaster* : sans lien avec les 3 espèces | Référence confirmée (plusieurs catalogues) ; résumé lu ; l'ancien « Ann. For. Sci. 62:69-82 » reste introuvable ; pagination 387-400 non recoupée (une liste de références tierce donne 709-712) | Non vérifié | §12 (mention « Danjon (3D) ») | Retrait prévu en phase 6, avec la mention « Danjon (3D) » du §12 |
| G14 | Schnepf, Leitner, Landl, Lobet, Mai, Morandage, Sheng, Zörner, Vanderborght & Vereecken 2018, « CRootBox: a structural–functional modelling framework for root systems », *Ann. Bot.* 121(5):1033-1053 | 10.1093/aob/mcx221 (preprint bioRxiv : 10.1101/139980) | Outil (CRootBox, pas CPlantBox) | Référence confirmée ; preprint bioRxiv de 2017 (§4.1, Tableau 1) lu, version publiée non lue ; pagination publiée confirmée par la liste de Fichtl et al. 2026 (§0) et par la page du numéro | Preprint libre ; version publiée non vérifiée | §0 | Retenu (outil) |
| G15 | Zhou, Schnepf, Vanderborght, Leitner, Lacointe, Vereecken & Lobet 2020, « CPlantBox, a whole-plant modelling framework for the simulation of water- and carbon-related processes », *in silico Plants* 2(1), diaa001 | 10.1093/insilicoplants/diaa001 (deux catalogues concordants) | Outil (CPlantBox) | Référence relevée dans la liste de Fichtl et al. 2026 ; texte non lu | Preprint bioRxiv vu ; version publiée non vérifiée | §0 | Retenu (référence de CPlantBox) |
| G16 | Fichtl, Giraud, Leitner, Schnepf, Steng & Friedel 2026, « Root Age Structure Governs Long-Term Architecture and Hydraulic Function in Perennial Plants: a Modelling Framework », bioRxiv | 10.64898/2026.10.03.756415 (tel qu'affiché par le texte, non vérifié) | Vigne (*Vitis vinifera*) : proxy seulement | Preprint lu en entier ; extension de CPlantBox avec croissance radiale secondaire linéaire en fonction de l'âge du segment (pente de 0,83 mm par an en diamètre sur 54 racines principales de vignes de 48 ans, R² = 0,97) ; aucune valeur reprise | Preprint | §0, §2, §15 | Proxy |
| G17 | Shinozaki 1964 ; référence complète non précisée dans le md | Non recherché | Générique (pipe model) | Non revérifiée | Non vérifié | §1 | Retrait prévu en phase 6 |
| G18 | McMahon & Kronauer 1976 ; référence complète non précisée dans le md | Non recherché | Générique (similarité élastique) | Non revérifiée | Non vérifié | §1 | Retrait prévu en phase 6 |
| G19 | Pagès 2014 ; référence complète non précisée dans le md | Non recherché | Générique | Non revérifiée | Non vérifié | §1 | Retrait prévu en phase 6 |
| G20 | Murray 1926 ; référence complète non précisée dans le md | Non recherché | Générique | Non revérifiée | Non vérifié | §3 | Retrait prévu en phase 6 |
| G21 | Eloy 2011 ; référence complète non précisée dans le md | Non recherché | Générique | Non revérifiée | Non vérifié | §16 seulement | Retrait prévu en phase 6 |
| G22 | Pagès 1995 (jeunes chênes), citée au §9 pour la valeur 0,023 de Quercus ; référence complète non précisée dans le md | Non recherché | *Quercus* (jeunes chênes) | Citée sans vérification ; valeur non revérifiée | Non vérifié | §9 | Citée sans vérification |
| G23 | Lyford 1980, « Development of the root system of northern red oak (*Quercus rubra* L.) », *Harvard Forest Paper* 21 (30 p.), Petersham (Mass.) ; pas de DOI ; PDF libre (scan sans couche de texte) : harvardforest1.fas.harvard.edu/publications/pdfs/HFpubs/paper21.pdf | Sans objet | Même genre (*Q. rubra*, peuplements de 40 à 70 ans) | Texte lu par le md marronnier, relayé par le md chêne (S52, annexe AT), puis ici (annexe R.3 du md marronnier : profondeur, ordre de ramification et nombre de charpentières ajoutés le 20 déc. 2026) ; non relu ici ; attribution à Di Iorio et al. 2005 (G4) conservée au §5 | Libre (scan) | §5, §9, §14.7, §14.16 | Proxy du genre ; valeurs relayées |
| G24 | « Plant Soil 2005 (s11104-005-3503-x) » : auteurs et titre non identifiés | Non trouvé | *Aesculus* (proxy *Fagus*) : non identifiée | Recherches sans résultat | Non applicable | §12 | Non identifiée |
| G25 | Jentschke, Drexhage, Fritz, Fritz, Schella, Lee, Gruber, Heimann, Kuhr, Schmidt, Schmidt, Zimmermann & Godbold 2001, « Does soil acidity reduce subsoil rooting in Norway spruce (*Picea abies*)? », *Plant Soil* 237:91-108 | 10.1023/A:1013305712465 (relevé côté épicéa) | *Picea abies* de 35 à 53 ans, 4 peuplements bien drainés | Texte intégral lu côté épicéa (S4, fiche B13) ; relayé ; non relu ici | Non vérifié | §3 | Retenu (ordre de grandeur) |
| G26 | Coutts, Nielsen & Nicoll 1999, « The development of symmetry, rigidity and anchorage in the structural root system of conifers », *Plant Soil* 217:1-15 | 10.1023/A:1004578032481 (fourni par Marius côté épicéa, non revérifié) | *Picea sitchensis* (proxy), 18 ans, 17 systèmes | Texte intégral lu côté épicéa (S26, fiche B14) ; relayé | PDF fourni par Marius côté épicéa | §3 | Proxy |
| G27 | Coutts & Lewis 1983, « When is the structural root system determined in Sitka spruce? », *Plant Soil* 71:155-160 | 10.1007/BF02182650 (fourni par Marius côté épicéa, non revérifié) | *Picea sitchensis* (proxy), 34 ans (4 systèmes) et 8 ans, gley tourbeux d'Écosse | Texte intégral lu côté épicéa (S33, fiche B15) ; relayé | PDF fourni par Marius côté épicéa | §14.17 | Proxy |
| G28 | Kabonen, Ryazantsev, Sukhanov, Kuvshinov & Dimitrov 2024, « Study of tree root system development using 3D modeling », *BIO Web Conf.* 126:01041 | 10.1051/bioconf/202412601041 | *Picea abies* de 34 ans, 1 arbre isolé (Carélie) | Texte intégral lu côté épicéa (S30, fiche B18) ; relayé | Libre (CC BY 4.0 d'après le md épicéa) | §2, §12.1 | Retenu (1 arbre, sans portée statistique) |
| G29 | Smith, Astrup, Raumonen, Liski, Krooks, Kaasalainen, Åkerblom & Kaasalainen 2014, « Tree root system characterization and volume estimation by terrestrial laser scanning and quantitative structure modeling », *Forests* 5(12):3274-3294 | 10.3390/f5123274 | *Picea abies*, 13 souches d'un peuplement de 70 ans (Hurum, Norvège) | Texte intégral lu côté épicéa (S31, fiche B22) ; relayé | Libre | §12.1 | Retenu (volume des racines grossières) |
| G30 | Nicoll, Gardiner, Rayner & Peace 2006, « Anchorage of coniferous trees in relation to species, soil type, and rooting depth », *Can. J. For. Res.* 36:1871-1883 | 10.1139/X06-072 (vu sur le PDF côté épicéa) | 12 espèces de conifères dont *P. abies* ; *P. sitchensis* en référence | Texte intégral lu côté épicéa (S27, fiche B10) ; relayé | Non vérifié | §14.18 | Proxy |
| G31 | Ray & Nicoll 1998, « The effect of soil water-table depth on root-plate development and stability of Sitka spruce », *Forestry* 71(2):169-182 | 10.1093/forestry/71.2.169 (DOI non résolu d'après le md épicéa) | *Picea sitchensis* (proxy), 46 ans | Texte intégral lu côté épicéa (S28, fiche B8) ; relayé | PDF fourni par Marius côté épicéa | §14.18 | Proxy |
| G32 | Danjon, Sinoquet, Godin, Colin & Drexhage 1999, « Characterisation of structural tree root architecture using 3D digitising and AMAPmod software », *Plant Soil* 211(2):241-258 | 10.1023/A:1004680824612 (recoupé côté chêne par le nom du fichier téléchargé ; non imprimé sur le PDF) | *Q. petraea*, 3 arbres de 20 à 28 ans, et pin | Texte intégral lu côté chêne (S17, annexe R) ; tableau 2 relayé (§12.1) | PDF téléchargé par Marius côté chêne | §12.1, §14 | Proxy congénère |
| G33 | Drexhage & Gruber 1999, « Above- and below-stump relationships for *Picea abies*: estimating root system biomass from breast-height diameters », *Scand. J. For. Res.* 14(4):328-333 | Non trouvé | *Picea abies*, 15 arbres de 40 ans d'un peuplement pur de Basse-Saxe | Résumé lu en ligne le 20 déc. 2026 (biomasse de racines de plus de 0,5 cm de 8,1 à 31,7 kg, DBH de 14,7 à 22,8 cm, régression de la biomasse de racines structurales sur le DBH) ; équation et texte non lus | Taylor & Francis ; aucun texte libre trouvé en 2 recherches le 20 déc. 2026 ; considéré comme non obtenable | §16 seulement | Conservé (référence) |
| G34 | Tatarinov, Urban & Čermák 2008, « Application of « clump technique » for root system studies of *Quercus robur* and *Fraxinus excelsior* », *For. Ecol. Manage.* 255:495-505 | 10.1016/j.foreco.2007.09.022 (relevé dans le md marronnier, non recoupé ici) | *Q. robur* (cible) et *F. excelsior*, 90-95 ans, plaine inondable (nappe liée à la rivière) | Texte intégral lu côté chêne (S24, fiche P) ; valeurs relayées du md marronnier (S49, annexe X.6) ; non relu ici | Non vérifié | §12.1, §14.7 | Retenu (espèce cible, ordre de grandeur) |
| G35 | Fini, Frangi, Mori, Sani, Vigevani & Ferrini 2020, « Evaluating the effects of trenching on growth, physiology and uprooting resistance of two urban tree species over 51-months », *Urban For. Urban Green.* 53:126734 (11 p.) | 10.1016/j.ufug.2020.126734 (recoupé le 20 déc. 2026 par le manuscrit accepté et des catalogues) | *Aesculus hippocastanum* (cible) et *Tilia × europaea*, arbres de pépinière plantés en 2004, sol limoneux ; témoins seulement | Texte intégral lu côté marronnier (S13, annexes B et W.1 ; fig. 3 lue sur capture, ± 0,2 m²) ; supplément sans image ; relayé ; non relu ici | Manuscrit accepté en libre accès depuis août 2022 (air.unimi.it, page vue le 20 déc. 2026) ; version éditeur non vérifiée | §12.1, §14.7, §14.19 | Retenu (espèce cible, 5 ans ; rapport à la section du tronc non utilisable) |
| G36 | Dahlhausen, Biber, Rötzer, Uhl & Pretzsch 2016, « Tree Species and Their Space Requirements in Six Urban Environments Worldwide », *Forests* 7(6):111 (19 p.) | 10.3390/f7060111 (recoupé le 20 déc. 2026 sur la page de l'éditeur) | *A. hippocastanum* à Munich (n = 231, arbres urbains) ; autres espèces et villes non reprises | Texte intégral lu côté marronnier (S33, annexe Q.2) ; relayé ; non relu ici | Libre (MDPI) | §12.1, §14.19 | Retenu (DBH et âge d'arbres urbains ; aucune valeur de racine) |
| G37 | Plichta, Úradníček & Gebauer 2022, « Stem Growth of Horse Chestnut (*Aesculus hippocastanum* L.) under a Warming Climate—Tree Age Matters », *Forests* 13(10):1677 (15 p.) | 10.3390/f13101677 (recoupé le 20 déc. 2026 sur la page de l'éditeur et le dépôt de l'université) | *A. hippocastanum*, 15 arbres de ≈ 50 et ≈ 100 ans, forêt alluviale du Soutok ; âge sans méthode décrite | Texte intégral lu côté marronnier (S35, annexe S.1) ; relayé ; non relu ici | Libre (CC BY 4.0) | §12.1, §14.19 | Retenu (contrôle de cohérence du DBH ; aucune valeur de racine) |
| G38 | Vennetier, Zanetti, Meriaux & Mary, « Tree root architecture: new insights from a comprehensive study on dikes », *Plant Soil* (2015 d'après le md marronnier, mis en ligne en octobre 2014) ; volume et pages non confirmés (le md marronnier cite les p. 83, 90 et 96) | 10.1007/s11104-014-2272-9 (recoupé le 20 déc. 2026 par la page Springer et Altmetric) | 106 arbres adultes de 10 espèces de digues françaises (dont *A. campestre*, *A. negundo*, *Q. pubescens*, *Q. ilex*) ; aucune valeur propre à *Aesculus* ni à *Q. robur* | Texte intégral lu côté marronnier (S21 ; annexes I et W.2, fig. 6 relue sur recapture) ; relayé ; non relu ici | Non vérifié | §4, §9, §12.1 | Proxy (érables pour *Aesculus* d'après le md marronnier) ; indicatif |
| G39 | Day, Wiseman, Dickinson & Harris 2010a, « Contemporary concepts of root system architecture of urban trees », *Arboric. Urban For.* 36(4):149-159 | 10.48044/jauf.2010.020 (relevé sur une liste de l'éditeur le 20 déc. 2026 ; à recouper) | Revue sur les arbres urbains en général ; *Aesculus* non traité | Texte intégral lu côté marronnier (S25, annexe E) ; phrase « 5-15 (ou plus) » vérifiée à la p. 150 par le md marronnier ; relayé ; non relu ici | Libre (page de l'éditeur, ISA) | §9, §12.1 | Ordre de grandeur ; phrase sans source primaire |
| G40 | Gerhold & Johnson 2003, « Root dimensions of landscape tree cultivars », *J. Arboric.* (Arboric. Urban For.) 29(6):322-326 | 10.48044/jauf.2003.039 (recoupé le 20 déc. 2026 sur la page de l'éditeur) | 46 arbres, 8 cultivars de 4 genres (*Amelanchier*, *Malus*, *Pyrus*, *Syringa*) excavés ; aucune des 3 espèces | Texte intégral lu côté marronnier (S28, annexe F) ; relayé ; non relu ici | Libre (page de l'éditeur, ISA) | §12.1 | Proxy très éloigné ; à ne pas utiliser comme cible |
| G41 | Kovačević & Sebera (Mendel University, Brno), poster « Role of root morphology in tree anchorage: numerical analysis coupled with 3D laser scanning and 3D printing » (ldf.mendelu.cz/wp-content/uploads/2024/11/Kovacevic-Ema.pdf) | Sans objet | 1 *Fagus sylvatica* (DBH 13 cm, forêt de Křtiny) : proxy éloigné d'*Aesculus* | Poster lu en entier côté marronnier (S26, 2 déc. 2026) ; relayé | Libre | §12, §12.1 | Proxy (un arbre, sans portée statistique) |
| G42 | Gulder 2017, « Das Wurzelwerk der Fichte », *LWF Wissen* 80:125-130, LWF Bayern (lwf.bayern.de/mam/cms04/boden-klima/dateien/w80_gulder_wurzelwerk_fichte.pdf) | Pas de DOI relevé | *F. sylvatica* (695 arbres de chablis sur 5 259) ; aussi *Q. petraea* et *P. abies* ; pas d'*Aesculus* | Texte intégral lu et figures 2 et 6 lues côté épicéa (S29 du md épicéa) ; valeurs non reprises ici (annexe X.1 du md marronnier) | Libre | §12 | Information supplémentaire ; proxy *Fagus* inchangé |
| G43 | Lebourgeois & Jabiol 2002, « Enracinements comparés du chêne sessile, du chêne pédonculé et du hêtre. Réflexions sur l'autécologie des essences », *Rev. For. Fr.* 54(1):17-42 | Pas de DOI ; HAL hal-02681711 | *F. sylvatica* (8 hêtres adultes de 30 à 80 cm de diamètre, mottes de chablis de 1999, Lorraine) ; aussi chênes sessile et pédonculé | Texte intégral lu côté chêne (S30, fiche X) ; fig. 4a-b lues sur captures par le md chêne (± 3 cm) ; valeurs non reprises ici (annexe X.5 du md marronnier) | HAL, non lisible par l'outil d'après le md marronnier | §12 | Information supplémentaire ; proxy *Fagus* inchangé |

## 17. Contenu retiré de `secondary_root_growth_math.md`

- Table de priors par espèce (k de 0,015 à 0,04 pour α = 0,5) : ces k ne figurent dans aucune des publications citées (Drexhage 1999, Puhe 2003, proxy *Fagus*) ; ce sont des priors maison, non comparables à k = 0,021 / α = 0,6.
- Justification de α par Thamm 2019 et exemple « 0,1 + 0,03·t^0,5 = 3,7 cm à 40 ans, cohérent avec *Q. petraea* à 20-28 ans » : non soutenus (§2).
- Forme de Gompertz « recommandée pour les vieux arbres » et critère « ratio pointe/base < 0,5 » : jamais sourcés ni utilisés.
- Fourchettes de SGC (0,7-0,95) et de Δ par type racinaire (2,0-2,3 ; 2,5 ; 3,0) : non vérifiées ; Δ = 2 est maintenant sourcé (§3).
- Références erronées corrigées : Drexhage & Gruber (1998, pas 1999 ; l'ancien texte donnait en plus deux paginations différentes), Puhe (titre), Postma (pages), Danjon (titre).
- Conservés : le contexte (§0), la chaîne de post-traitement (§1), la perspective CPlantBox (§15). Le pipe model et la règle de da Vinci × SGC, d'abord gardés comme témoins, sont supprimés du code (§1).

## 18. Lectures d'images

Figures lues pendant la phase 1-bis. La ligne Kalliokoski 2008 vient de la fiche de lecture de la 2e conversation A-bis épicéa (8 déc.) : A-croissance l'a comparée aux valeurs du §4 sans revoir les captures. Les nombres écrits sur une figure ou dans sa légende sont recopiés tels quels, sans calibration : aucune valeur n'est lue sur la position ou la taille des symboles, donc il n'y a pas de « lecture graphique » ici.

| Figure | Capture, résolution | Méthode | Valeurs | Remarques et incertitude |
|---|---|---|---|---|
| Di Iorio et al. 2005 (G4), Fig. 3 : surface de section basale des racines de premier ordre de chaque *Q. pubescens*, pente faible (symboles pleins) et forte (symboles ouverts) | 1 capture PNG, 918 × 972 px | Nombre total de racines de premier ordre écrit au-dessus de chaque arbre, recopié | Pente faible : OP01 32, OP02 36, OP03 29, OP05 31, OP07 25. Pente forte : OS05 19, OS07 28, OS23 18, OS31 21, OS32 17. Plage 17 à 36, comme au §9 | Le « 19 » est écrit à droite d'un cercle isolé situé au-dessus de l'axe, à gauche de la colonne OS05 : attribué à OS05 par sa position et par élimination (les 4 autres étiquettes de pente forte sont au-dessus de leurs colonnes). Les 5 valeurs de pente faible dépassent les 5 de pente forte, ce qui va dans le sens du texte (plus élevé sur pente faible, P < 0,01). Tailles de symboles (DBH) non lues |
| Kalliokoski et al. 2010 (G2), Fig. 9 : systèmes racinaires simulés de *Picea abies* (p. 234) | 3 captures PNG, 1 920 × 1 080 px (panneaux a-b, c-d, e-f avec la légende) | Légende lue et recopiée ; barres d'échelle recopiées telles qu'écrites | Nombre de racines 9 / 14 / 21 (sapling / pole / mature). Arbres simulés : sapling 14 ans, souche 7,4 cm, hauteur 3,7 m ; pole 33 ans, 13,1 cm, 12,7 m ; mature 54 ans, 30,8 cm, 22,6 m. Barres d'échelle « ca. » : largeur 6,5 / 7 / 17 m, hauteur 1,4 / 3 / 5,5 m | Les valeurs 9 / 14 / 21 sont écrites dans la légende. La légende dit que les dimensions et l'orientation du segment proximal de chaque racine étaient les entrées de la simulation : ce sont des nombres de racines donnés en entrée, pas un résultat prédit, et la légende ne dit pas d'où ils viennent. Paramètres : « parameter set 4 of Table 7 » (Tableau 7 de l'article de 2010, à ne pas confondre avec le Tableau 7 de 2008). Les échelles diffèrent d'un stade à l'autre (la légende le dit) : barres non utilisées par le modèle. La barre verticale de 5,5 m (mature) est bien supérieure à la profondeur maximale mesurée de 1,61 m (Tableau 4 de 2008, §12) ; la légende ne dit pas ce qu'elle représente, donc aucune conclusion |
| Kalliokoski et al. 2008 (G1), Tableau 7 (p. 201) et Fig. 4 (p. 200, panneaux A et B) | 3 captures PNG, 1 920 × 1 080 px (PDF affiché à 236 % pour le tableau, 241 % et 253 % pour la figure) | Image directe ; OCR (Tesseract) en contrôle : chiffres identiques, mais l'OCR perd des signes moins, vérifiés sur l'image et par la largeur des cellules en pixels. Point décimal imprimé | Lignes utilisées, identiques au §4. Picea mature MT : axes principaux 1,739 ; -0,043 ; 0,074, secondaires 1,409 ; -0,095 ; 0,154. Betula mature MT : principaux 1,112 ; -0,022 ; 0,067, secondaires 1,801 ; -0,462 ; 0,145. Les 15 lignes du tableau sont recopiées dans la fiche ; aucune autre colonne imprimée | Aucune cellule de lecture douteuse. Valeurs du modèle non modifiées. Fig. 4A : T = 1/(1 + aD + bD²), axes « Relative tapering » (0 à 1) et « Distance (m) » (0 à 7) ; sa légende donne a = 2,026 et b = 0,878 pour *P. sylvestris* OMT, sans stade (réserve (i) du §4). Forme de la courbe A (observation qualitative, aucun point lu) : elle semble remonter légèrement vers la droite, ce que l'expression imprimée n'autorise pas avec a et b positifs ; avec a = 3,865 et b = -0,410 (*Pinus* pole OMT), le dénominateur est maximal à D ≈ 4,71 m (calcul de la fiche), donc T y a un minimum ; les captures ne disent pas quelle paire est tracée. Fig. 4B : axes principaux d'arbres matures des 3 espèces sur station MT (le cas utilisé par le modèle), sans valeur de a ni de b écrite. Définition de T (d(0) non imprimé) et seuil de 1,5 m : non vus sur les captures |
