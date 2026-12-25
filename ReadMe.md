# DOE — Plans d'expériences

Application de bureau (Python / Tkinter, Raspberry Pi OS / Linux et Windows) pour **construire et analyser des plans d'expériences**. L'interface est en Python ; tous les calculs statistiques et les graphiques sont réalisés par **R** (R de base + `jsonlite`, aucun autre package).

## Fonctions

| Onglet         | Famille de plans                                                                               | Contenu                                                                                                                                                                                                |
|---             |---                                                                                             |---                                                                                                                                                                                                     |
| 1. Criblage    | Plackett-Burman (8 à 32 essais) ou fractions 2^(k−p)                                           | Repérer les facteurs influents avec un minimum d'essais                                                                                                                                                |
| 2. Factoriel   | Plans complets et fractionnaires à 2 niveaux, complets à 3 niveaux (3^k) et mixtes (2 × 3 × 3) | Générateurs, résolution, structure d'alias, effets et interactions, réduction du modèle, prévision, optimisation                                                                                       |
| 3. Taguchi     | Tableaux orthogonaux L4 à L32 (2, 3 ou 5 niveaux)                                              | Interactions, difficulté de changement des facteurs, niveau fictif, rapport signal/bruit (4 types), ANOVA, contributions, équation du modèle, niveaux optimaux, intervalle de confirmation, prévision  |
| 4. Surface     | Composite centré (circonscrit, à faces centrées, inscrit), Box-Behnken                         | Modèle du second degré, point stationnaire, lignes de niveau, surface 3D, optimisation                                                                                                                 |
| 5. Mélange     | Réseau simplexe, centroïde, sommets extrêmes                                                   | Modèles de Scheffé (linéaire à cubique), pseudo-composants, diagramme ternaire, optimisation                                                                                                           |
| 6. Monte-Carlo | Modèle ajusté d'un plan                                                                        | Propagation de la variabilité des facteurs, Cpk, contribution à la variance, optimisation robuste, tolérance inverse                                                                                   |

Chaque famille suit les mêmes sous-onglets :

1. **Plan** : définition des facteurs, options, génération de la matrice d'essais (ordre aléatoire reproductible), « Effacer le plan » (retire le plan et les réponses, et remet aussi les facteurs et les options à leurs valeurs initiales), saisie des réponses dans le tableau, collage depuis un tableur, export CSV (colonnes séparées par un point-virgule, nombres décimaux avec un point pour ne pas décaler les colonnes à l'ouverture dans un tableur ; l'import accepte aussi la virgule).
   - **Table des plans** (criblage et factoriel, bouton « Table des plans… ») : tableau nombre de facteurs × nombre d'essais, coloré selon la résolution — rouge (III : effets principaux confondus avec des interactions), orange (IV : interactions confondues entre elles), vert (V et plus, ou plan complet : pas de confusion gênante). Un clic sur une case affiche la relation de définition et les alias (jusqu'à l'ordre 3) des effets principaux et des interactions à 2 facteurs ; « Utiliser ce plan » (ou double-clic) reporte dans le formulaire le nombre de facteurs, le type et les générateurs. La table est la même en criblage et en factoriel ; en criblage, un plan complet renvoie vers l'onglet Factoriel.
   - **Importer un plan complété** : exporter le plan en CSV, ajouter une ou plusieurs colonnes de réponses dans un tableur (une colonne avec un nom par réponse), puis « Importer un plan complété… » (fichier csv, txt, tsv ou classeur `.xlsx` — lecture `.xlsx` avec `openpyxl`, la feuille à lire est demandée si le classeur en compte plusieurs ; ou coller le tableau entier dans « Saisir / coller des réponses… »). Les lignes sont rattachées aux essais par l'ordre standard (le fichier peut avoir été trié ou remis dans un autre ordre), les colonnes du plan (ordres, type de point, facteurs) sont reconnues et vérifiées (les lignes commençant par `#` sont des commentaires et sont ignorées ; pour un plan de Taguchi, les lignes `# Interactions : …` et `# Difficulté : …` ajoutées à l'export restituent les interactions et la difficulté des facteurs : les conserver dans le tableur), et si un plan est déjà affiché et que le fichier décrit un autre plan (autres facteurs, autres essais), le programme propose de remplacer le plan affiché par celui du fichier (facteurs, essais, options et tableau « Facteurs » mis à jour ; les réponses déjà saisies sont remplacées) au lieu de traiter les facteurs comme des réponses. Les en-têtes d'autres logiciels sont reconnus (OrdreStd, OrdEssai, Blocs, PtCentr avec 1 = point du plan et 0 = point central). Si le fichier correspond au plan affiché, il est contrôlé par rapport à lui. Sinon (programme relancé, plan non régénéré), le plan est reconstruit à partir du fichier : les facteurs sont reconnus dans le fichier (colonnes placées après les colonnes du plan et avant les réponses, à peu de valeurs différentes) ou pris dans le tableau « Facteurs » si ses noms figurent dans le fichier, et ce tableau est aligné sur le fichier (toutes les familles, Taguchi compris : chaque facteur de Taguchi est alors qualitatif, ses niveaux étant ceux du fichier, et le nombre de colonnes de réponses est ajusté ; le tableau orthogonal d'origine n'est pas retrouvé, ce qui n'empêche pas l'analyse ; les interactions le sont grâce à la ligne `# Interactions : A × B, C × D` qui termine le CSV exporté d'un plan avec interactions, à conserver telle quelle dans le tableur ; sans cette ligne, les déclarer dans « Interactions à étudier » avant d'analyser — pour un plan importé, la liste du formulaire est celle de l'analyse). Pour un plan de surface avec points axiaux (type de point −1), les niveaux −1 / +1 des facteurs sont ceux des autres points ; pour un mélange, les composants sont les colonnes consécutives dont la somme vaut 1 sur chaque ligne. Les options sont aussi retrouvées (répétitions, points centraux, plan complet ou fractionnaire, ordre aléatoire, blocs) ; les générateurs d'une fraction ne le sont pas. Un plan reconstruit n'a pas les informations de construction d'origine (alias, générateurs). Avant l'import, si le rapport en cours contient des informations (résultats, auteur, conclusions), le programme demande s'il faut les conserver ou les effacer ; les résultats d'analyse affichés sont dans tous les cas effacés. Séparateurs reconnus : point-virgule, tabulation, virgule ; virgule ou point décimal.
2. **Analyse** : ANOVA, effets, coefficients, équations (unités codées et réelles), R² / R² ajusté / R² prévu, observations inhabituelles, normalité des résidus, graphiques (Pareto, Daniel, effets principaux, interactions, cube, résidus).
3. **Graphiques du modèle** (factoriel, surface, mélange).
4. **Prévision et optimisation** : valeurs prévues avec intervalles de confiance et de prévision ; optimisation multi-réponses par fonction de désirabilité (Derringer et Suich).

**Copie vers Writer et Calc** : chaque fenêtre de résultats (analyse, graphiques du modèle, prévision, optimisation) a trois boutons : « Copier le texte » (texte à chasse fixe), « Copier pour Writer (tableaux) » (titre, lignes et vrais tableaux ; nécessite `xclip`, ou `wl-copy` sous Wayland, sinon le texte est copié) et « Copier pour Calc (tableaux) » (tableaux séparés par des tabulations, nombres à pleine précision avec virgule décimale, un titre avant chaque tableau). Chaque graphique se copie aussi comme image (bouton « Copier le graphique », Ctrl+V dans Writer ou Word ; `xclip` ou `wl-clipboard` sous Linux, PowerShell sous Windows). Le tableau du plan se copie de la même façon (« Copier pour Calc » / « Copier pour Writer »).

L'onglet **Rapport** rassemble les résultats calculés : on saisit le titre, l'auteur et les **conclusions et commentaires**, on choisit les résultats à inclure (clic dans la colonne « Inclure », « Tout inclure » / « Ne rien inclure »), on les réordonne (▲ Monter / ▼ Descendre, sélection multiple possible : l'ordre de la liste est celui du rapport), on retire ceux qui ne servent plus (« Retirer ») et on exporte un rapport PDF (conclusions, plans, tableaux, textes et graphiques). Titre, auteur et conclusions sont conservés dans le projet. Le **projet** complet (plans, réponses, résultats) s'enregistre dans un fichier `.proj` que l'on peut rouvrir (les anciens fichiers `.doeproj` restent lisibles).

## Installation

```bash
sudo apt install -y r-base r-cran-jsonlite python3-tk python3-pil.imagetk python3-reportlab xclip python3-openpyxl
```

Sous Linux, `python3-reportlab` est nécessaire à l'export du rapport PDF ; `python3-pil.imagetk` est facultatif (affichage optimisé des graphiques) ; `xclip` (`wl-clipboard` sous Wayland) l'est aussi : il permet de coller de vrais tableaux dans Writer. `python3-openpyxl` est facultatif : il permet d'importer des classeurs `.xlsx`.

### Windows

1. Installer Python 3.11 ou plus (avec Tcl/Tk : cocher « tcl/tk and IDLE ») et R 4.2 ou plus (cran.r-project.org), puis, dans R, le package `jsonlite` : `install.packages("jsonlite")`.
2. Dans une invite de commandes : `pip install pillow reportlab` (et `openpyxl`, facultatif, pour lire les classeurs `.xlsx`).
3. Copier `doe.py`, les cinq fichiers R et le dossier `icons` dans un même dossier, puis lancer `py doe.py`.

`Rscript.exe` est cherché dans cet ordre : un dossier `R-portable` (ou `R`) placé à côté du programme, le `PATH`, puis les installations usuelles (`C:\Program Files\R`, `%LOCALAPPDATA%\Programs\R` ; la version la plus récente est retenue). Le rapport PDF utilise Arial et Consolas ; « Copier pour Writer » (et Word) transmet de vrais tableaux sans outil supplémentaire. Le programme peut aussi être figé en exécutable (PyInstaller) : les fichiers R, `icons` et `R-portable` se placent alors à côté de l'exécutable.

### Clé USB autonome (PC Windows sans droits administrateur)

Contenu du dossier à copier sur la clé (ou sur n'importe quel dossier accessible en écriture) :

```
DOE\
  DOE.exe                  programme figé par PyInstaller (avec son dossier _internal si construit en « onedir »)
  cli_doe.R, plans_doe.R, moteur_doe.R, taguchi_doe.R, montecarlo_doe.R, graphiques_doe.R
  icons\DOE.png
  R-portable\             copie complète d'un dossier R (bin\Rscript.exe, library\base, library\jsonlite…)
  ReadMe.md
```

- **Aucune installation, aucune clé de registre** : le programme trouve `R-portable\bin\Rscript.exe` à côté de lui. Les fichiers temporaires vont dans `%TEMP%` et les projets, rapports et plans s'enregistrent là où l'on choisit (dossier personnel par défaut).
- **Construire le programme** (une fois, sur un PC où Python est installé) : `pip install pyinstaller pillow reportlab`, puis `py -m PyInstaller --noconsole --onedir --name DOE doe.py`. Copier ensuite `dist\DOE` sur la clé, puis y ajouter les cinq fichiers R, `icons` et `R-portable`.
- **Préparer `R-portable`** : installer R pour l'utilisateur courant (le dossier d'installation peut être choisi librement, sans droits administrateur), installer `jsonlite` (`install.packages("jsonlite")`), puis copier tout le dossier R sous le nom `R-portable` (environ 300 à 500 Mo). Seuls R de base et `jsonlite` sont nécessaires, pas Rtools.
- **Vérifier** : lancer `DOE.exe` depuis la clé sur un PC sans R installé ; l'écran de démarrage doit alors afficher « R prêt ».
- **Limites** : une stratégie de sécurité de l'entreprise (liste blanche d'applications) peut interdire l'exécution depuis une clé USB ; la copie d'image vers Word utilise PowerShell, présent par défaut sous Windows.

### Mettre à jour DOE.exe après une modification de `doe.py`

Seul `doe.py` est figé dans `DOE.exe` : les fichiers R, `icons` et `R-portable` ne changent pas. Reconstruire dans un dossier temporaire, puis remplacer uniquement `DOE.exe` et `_internal` (une reconstruction directe dans `dist\DOE` effacerait `R-portable`, les fichiers R et `icons`).

```
cd C:\BrunetJF\DOE
py -m PyInstaller --noconsole --onedir --name DOE --noconfirm --distpath nouveau doe.py
Copy-Item nouveau\DOE\DOE.exe dist\DOE\ -Force
Copy-Item nouveau\DOE\_internal dist\DOE\ -Recurse -Force
Remove-Item nouveau, build -Recurse -Force
```

Fermer `DOE.exe` avant de copier. Après tout changement d'un fichier R, le recopier aussi dans `dist\DOE`. Pour la clé USB : remplacer son dossier `DOE` par le contenu de `dist\DOE`.

## Lancement

```bash
cd ~/Projects/DOE
python3 doe.py
```

## Fichiers

| Fichier               | Rôle                                                                                      |
|---                    |---                                                                                        |
| `doe.py`              | Interface Tkinter, gestion des plans, du rapport et du projet                             |
| `cli_doe.R`           | Passerelle : lit `params.json` et `plan.csv`, écrit `resultat.json` et les graphiques PNG |
| `plans_doe.R`         | Construction des plans (criblage, factoriel, Taguchi, surface, mélange)                   |
| `moteur_doe.R`        | Moteur de modélisation, prévision, optimisation                                           |
| `taguchi_doe.R`       | Analyse des plans de Taguchi                                                              |
| `graphiques_doe.R`    | Tous les graphiques                                                                       |
| `montecarlo_doe.R`    | Simulation de Monte-Carlo, optimisation robuste, tolérance inverse                        |
| `telegram_bot_doe.py` | Bot Telegram (voir ci-dessous)                                                            |
| `icons/DOE.png`       | Icône                                                                                     |

Les cinq fichiers R doivent rester dans le même dossier que `doe.py`.

## Utilisation

- **Nombres** : la virgule et le point sont acceptés comme séparateur décimal.
- **Facteurs** : niveaux numériques (bas / haut) ou, pour les plans de criblage et factoriels, deux niveaux qualitatifs. Dans un plan de Taguchi, les niveaux d'un facteur sont séparés par des points-virgules et la colonne « Changement du niveau » (facile, moyen, difficile) classe les facteurs : les plus difficiles à changer d'un essai à l'autre sont placés dans les colonnes du tableau qui changent le moins de niveau (utile si les essais sont exécutés dans l'ordre standard, ordre aléatoire décoché). Dans un plan de mélange, on saisit les bornes de chaque composant (entre 0 et 1) ; si des bornes supérieures contraignent le domaine, choisir le plan à sommets extrêmes. Avec un facteur qualitatif, l'équation en unités réelles est donnée pour chaque niveau (une équation par combinaison de niveaux, en fonction des seuls facteurs quantitatifs).
- **Réponses** : double-clic sur une cellule marquée ✎ du tableau, ou « Saisir ou coller des réponses… » (une colonne par réponse, ordre d'exécution ou ordre standard). Plusieurs réponses peuvent être ajoutées, renommées ou supprimées.
- **Graine** (champ facultatif du plan) : nombre entier qui initialise le tirage au hasard de l'ordre d'exécution. Avec la même graine, les mêmes facteurs et les mêmes options, on retrouve exactement le même plan dans le même ordre ; c'est ce qui permet de régénérer un plan identique (par exemple avant d'importer un plan exporté puis complété). Sans graine, un ordre différent est tiré à chaque génération. La valeur n'a pas d'importance en elle-même : il suffit de la noter.
- **Coller des réponses** : en plus de la fenêtre « Saisir / coller des réponses… » (bouton « Coller » et clic droit), des valeurs copiées depuis un tableur se collent directement dans le tableau : clic droit sur une cellule de réponse puis « Coller à partir de cette cellule » (une colonne ou un bloc de cellules ; les colonnes suivantes vont aux réponses suivantes), ou Ctrl+V après avoir sélectionné une ligne et choisi la réponse dans la liste « Réponse ». Le collage est refusé, sans rien modifier, si une valeur n'est pas un nombre ou s'il y a plus de valeurs que d'essais.
- **Clic droit** : tout champ de saisie et toute zone de texte propose Couper, Copier, Coller et Tout sélectionner (les options inutilisables sont grisées). Fichiers texte : UTF-8 ou Windows (Excel) reconnus automatiquement.
- **Plans à 3 niveaux et mixtes** (onglet Factoriel, type « Plan complet à 2 et 3 niveaux ») : la colonne « 3 niv. » du tableau des facteurs choisit, pour chaque facteur quantitatif, 3 niveaux (bas, milieu calculé, haut) ou 2 niveaux. Cocher une case bascule automatiquement le type sur « Plan complet à 2 et 3 niveaux » (tout décocher revient au plan complet) ; les cases sont inactives pour un plan fractionnaire. Tous les facteurs cochés : plan 3^k ; une partie : plan mixte (par exemple 2 × 3 × 3, 18 essais). Un facteur qualitatif reste à 2 niveaux ; limite de 6 facteurs et 729 essais ; répétitions et points centraux possibles ; blocs seulement si leur nombre divise le nombre de répétitions. L'analyse propose les modèles Linéaire, Linéaire et interactions, Linéaire et carrés, Quadratique complet (un terme quadratique n'existe que pour les facteurs à 3 niveaux) ; l'onglet des graphiques du modèle fournit lignes de niveau et surfaces. Les fractions de plans à 3 niveaux ne sont pas générées : utiliser les tableaux de Taguchi L9, L18 ou L27. Un plan à 3 niveaux exporté puis complété est reconnu à l'import.
- **Points centraux** : essais réalisés au milieu du domaine de tous les facteurs quantitatifs. Ils agissent comme des répétitions du point central : ils donnent l'erreur expérimentale pure et le test du manque d'ajustement, permettent de détecter une courbure (terme « Courbure » de l'analyse) et de contrôler la dérive du procédé, sans modifier l'estimation des effets. Différence avec les répétitions du plan : une répétition refait tous les essais (précision accrue sur tous les effets, mais coût complet), alors que quelques points centraux sont les seuls à révéler une courbure. Ils exigent des facteurs tous quantitatifs et sont répartis entre les blocs. **Calcul du nombre de points centraux** : un plan fractionnaire saturé n'a pas de degrés de liberté pour l'erreur ; les points centraux, répétés dans les mêmes conditions, en fournissent. Le bouton « Calculer le nombre… » (criblage et factoriel à 2 niveaux, à côté du champ « Points centraux ») cherche le plus petit nombre de points centraux qui donne la puissance visée pour détecter un effet donné (différence de réponse entre niveau haut et niveau bas d'un facteur), connaissant l'écart-type σ de la mesure ; le plan défini dans le formulaire (facteurs, fraction, répétitions, blocs) est pris en compte et le risque α est celui du haut de la fenêtre. « Utiliser ce nombre » le reporte dans le formulaire. Exemple : 2^(4−1), effet 0,75, σ = 0,2, puissance 0,80 → 4 points centraux (puissance réelle 0,926), soit 12 essais comme dans Minitab. Les points centraux concernent tous les facteurs à la fois.
- **Blocs** (criblage fractionnaire et factoriel) : le champ « Blocs » (1 = sans blocs) répartit les essais en blocs. Un bloc n'est pas un facteur : c'est une source de variation isolée dans l'analyse. La colonne « Bloc » est ajoutée au plan, au CSV exporté et à l'import ; les essais d'un bloc sont exécutés ensemble, avec un ordre aléatoire à l'intérieur de chaque bloc ; les points centraux sont répartis entre les blocs. Si le nombre de blocs divise le nombre de répétitions, chaque bloc contient une ou plusieurs répétitions complètes (par exemple 2 répétitions en 2 blocs : une répétition par bloc, rien n'est confondu). Si le nombre de blocs est un multiple du nombre de répétitions (par exemple 1 répétition en 2 ou 4 blocs), chaque répétition est découpée en blocs (puissance de 2) en confondant les blocs avec des interactions d'ordre élevé, rappelées dans la description du plan. Dans l'analyse, le bloc figure dans le modèle et l'ANOVA, est toujours conservé lors de la réduction, mais n'apparaît ni dans le Pareto (comme la courbure des points centraux, qui n'est pas un facteur) ni dans les graphiques d'effets ; l'équation est donnée en moyenne sur les blocs puis bloc par bloc. Non disponible pour Plackett-Burman, Taguchi, surface et mélange ; un nombre de blocs incompatible avec les répétitions, ou trop élevé pour le plan, est refusé.
- **Simulation Monte-Carlo** (onglet 6) : reprend le modèle de l'onglet Analyse d'un plan (même réponse, même modèle, mêmes covariables) et l'évalue sur des tirages aléatoires des facteurs. Chaque facteur reçoit une loi (normale, uniforme, triangulaire, normale tronquée au domaine, fixe) avec sa moyenne et son écart-type en valeurs réelles ; un facteur qualitatif se règle par la proportion de son premier niveau ; les composants d'un mélange sont ramenés à une somme égale à 1. La case « Ajouter le bruit résiduel du modèle » ajoute l'écart-type résiduel S à chaque tirage (sans elle, la dispersion de la réponse est sous-estimée). La graine rend la simulation reproductible. Pour un plan de Taguchi, on saisit la proportion d'utilisation de chaque niveau (les proportions d'un facteur sont liées : leur total reste égal à 100 %) ; la simulation donne alors la distribution du rapport signal/bruit et de la moyenne prévus par le modèle additif de l'analyse (les limites de spécification s'appliquent à la moyenne ; pas d'optimisation robuste ni de tolérance inverse pour ce type de plan).
  - **Simuler** : moyenne, écart-type et percentiles de la réponse, histogramme et, avec des limites de spécification, pourcentage et ppm hors spécification, Cp et Cpk ; contribution de chaque facteur à la variance de la réponse ; part des tirages hors du domaine expérimenté (le modèle y extrapole).
  - **Optimisation robuste** : règle les moyennes des facteurs « ajustables » pour maximiser le Cpk, minimiser la perte quadratique E[(Y − cible)²] ou minimiser l'écart-type, les écarts-types saisis restant inchangés et les tirages restant dans le domaine expérimenté ; compare le réglage actuel et le réglage robuste sur les mêmes tirages. Le bouton « Reprendre le réglage robuste comme moyennes » le reporte dans le tableau.
  - **Tolérance inverse** : pour un Cpk visé, écarts-types maximaux admissibles (réduction uniforme de tous les écarts-types, puis facteur par facteur) ; indique si le Cpk visé est inatteignable même avec des facteurs parfaitement maîtrisés.
- **Plans de surface** : le composite centré (partie factorielle + points axiaux + points centraux) existe en trois variantes — circonscrit (points axiaux au-delà des niveaux saisis, 5 niveaux par facteur), à faces centrées (points axiaux sur les faces, 3 niveaux, limites respectées) et inscrit (niveaux saisis = limites extrêmes, 5 niveaux) ; le Box-Behnken (3 à 5 facteurs) utilise 3 niveaux par facteur (bas, milieu, haut) sans essai aux sommets du cube. Le tableau des facteurs affiche le niveau milieu calculé, et un tableau « Niveaux des facteurs » donne les valeurs réelles de tous les niveaux du plan généré.
- **Covariables** : une colonne numérique mesurée à chaque essai (importée ou collée avec les réponses) peut être sélectionnée dans la liste « Covariable(s) » de l'onglet « 2. Analyse » (un clic sélectionne une ligne, un second clic la désélectionne ; un ascenseur apparaît quand la liste est longue). Elle entre dans le modèle comme un terme à part (coefficient dans l'unité de la covariable), apparaît dans l'ANOVA (ligne « Covariables »), les coefficients et l'équation, mais pas dans le Pareto ni dans les graphiques d'effets, et peut être retirée à la réduction du modèle. Si le modèle initial est saturé, le terme qui contribue le moins est retiré d'abord (hiérarchie respectée) pour retrouver un degré de liberté. Les prévisions et l'optimisation fixent la covariable à sa moyenne. Non disponible pour Taguchi.
- **Nouveau projet / Effacer l'onglet** : « Nouveau projet » remet tout à zéro (plans, facteurs, interactions, options, réponses, résultats, simulation, rapport, risque α). « Effacer l'onglet » ne vide que l'onglet affiché (un plan et ses résultats, la simulation Monte-Carlo ou le rapport), après confirmation.
- **Risque α** : réglé une seule fois, en haut de la fenêtre ; il s'applique aux tests, aux intervalles et au seuil de la réduction du modèle.
- **Plans de mélange à sommets extrêmes** : les cases « Milieux des arêtes », « Centres des faces » et « Points axiaux » s'ajoutent aux sommets du domaine. Avec « Points axiaux », il y a un point par sommet, à mi-chemin entre le centre et ce sommet (comme dans Minitab) ; pour le réseau et le centroïde simplexes, un point par composant.
- **Réduction du modèle** : case à cocher de l'onglet « Analyse » (criblage, factoriel, surface, mélange) ; élimination descendante des termes dont la p-value dépasse le risque α global, en respectant la hiérarchie des termes. Les blocs sont toujours conservés.
- **Plans sans degré de liberté pour l'erreur** : les effets sont alors évalués par la méthode de Lenth, et les intervalles ne sont pas calculables ; le programme le signale.
- **Optimisation** : pour chaque réponse, choisir le but (maximiser, minimiser, atteindre une cible) et, si besoin, les limites et l'importance. Le bouton « Utiliser l'optimum » reporte les réglages trouvés dans l'onglet de prévision.

## Bot Telegram

`telegram_bot_doe.py` donne accès aux mêmes plans et analyses depuis Telegram. Il importe `doe.py` (même moteur R) et doit rester dans le même dossier.

**Configuration** : le jeton se lit dans la variable `TELEGRAM_TOKEN`, sinon dans `~/.telegram_config`, section `[telegram]`, clé `token_doe`. Les identifiants autorisés viennent de `ALLOWED_IDS` ou de la clé `allowed_ids` ; le `chat_id` du fichier est toujours autorisé et reçoit le message de démarrage. Un utilisateur refusé reçoit son identifiant Telegram.

**Dépendance** : `requests` (`sudo apt install -y python3-requests`).

**Lancement** : `python3 telegram_bot_doe.py`

**Démarche**
1. Créer un plan : `/criblage`, `/factoriel`, `/taguchi`, `/surface` ou `/melange`. La commande affiche la syntaxe : un facteur par ligne (`Nom : niveau_bas niveau_haut`), puis des options (`type=…`, `rep=…`, `graine=…`).
2. `/reponses` puis envoyer les mesures (une ligne par essai, une colonne par réponse ; un fichier csv ou txt est aussi accepté).
3. `/analyse`, `/graphiques`, `/prevoir`, `/optimiser`. Les options du modèle utilisées (modèle, réduction, seuil, covariables) sont reprises d'une commande à l'autre. Une option mal orthographiée est refusée avec un message.
4. `/famille` change de plan actif, `/plan` l'affiche, `/export` le renvoie en CSV (point décimal), `/alpha` règle le risque, `/aide` rappelle les commandes.

**Covariables** : saisir la colonne numérique comme une réponse (`/reponses`, avec son nom en première ligne), puis `/analyse covariables=Nom` (plusieurs noms séparés par des virgules ; `covariables=aucune` les retire). Elles sont reprises par `/graphiques`, `/prevoir` et `/optimiser` et ne s'appliquent pas aux plans de Taguchi.

**Points centraux** : `/centres effet=… sigma=… [puissance=0,8] [alpha=…]` donne le plus petit nombre de points centraux qui permet de détecter une courbure, comme le bouton « Calculer le nombre… » de l'application. Le calcul porte sur le plan actif (factoriel ou criblage) ; sans plan actif, ou pour un autre plan, ajouter `facteurs=k` et, au besoin, `famille=`, `type=`, `fraction=`, `gen=`, `methode=`, `essais=`, `rep=`.

Le bot ne fait pas l'import d'un plan complété ni le rapport PDF : ils se font dans l'application.

Les plans restent en mémoire du bot, le temps de la conversation.

## Principes de calcul

- Facteurs codés −1 / +1 ; pseudo-composants pour les mélanges.
- Sélection séquentielle des colonnes indépendantes, sommes des carrés ajustées, terme de courbure en présence de points centraux.
- Fractions définies par générateurs ; résolution et alias affichés.
- Taguchi : tableaux construits sur les corps de Galois, rapport signal/bruit, regroupement automatique des termes non significatifs dans l'erreur, intervalle de confirmation.
- Optimisation : échantillonnage aléatoire puis affinage local (L-BFGS-B) ; pour les mélanges, combinaisons convexes des sommets puis transferts entre composants.

## Dépannage

- Windows : si « R est introuvable » s'affiche alors que R est installé, ajouter son dossier `bin` au `PATH` ou placer un dossier `R-portable` à côté du programme.
- « R est introuvable » ou « jsonlite absent » : relancer la commande d'installation ci-dessus.
- Les graphiques n'apparaissent pas : vérifier que R dispose du périphérique `cairo` (inclus dans `r-base` standard).
