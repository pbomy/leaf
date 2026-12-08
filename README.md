# Leaf

Logiciel de calcul numerique (fréquences de Parker d'un réseau de lames)
structuré autour de solvers autonomes.

Chaque solver est un dossier dans `src/parker/solvers/` avec ses paramètres
(`params.py`) et son implémentation (`solvers.py`) :

| Solver | Nom (`solver_name`)         | Méthode                                    |
|--------|-----------------------------|--------------------------------------------|
| Koch   | `"Koch 2D"` / `"Koch 3D"`   | analytique (Wiener-Hopf)                   |
| MEF    | `"MEF 2D"`                  | éléments finis (scikit-fem), maillage gmsh |

## Installation

```bash
pip install -e ".[dev]"
```

Pour le solver MEF, l'exécutable gmsh est en plus nécessaire (paquet système,
ou `pip install gmsh` via l'extra `mef`) :

```bash
pip install -e ".[dev,mef]"
```

## Utilisation

Lancer un calcul à partir d'un fichier de paramètres et récupérer un fichier
résultat au format JSON :

```bash
# Avec le paquet installé
leaf --params examples/params_koch.py --output resultats.json

# Ou directement depuis la racine du dépôt
python -m src.cli --params examples/params_mef.py --output resultats.json
```

Options de la ligne de commande :

| Option                  | Rôle                                                                      |
|-------------------------|---------------------------------------------------------------------------|
| `--params`, `-p`        | chemin du fichier `params.py` (obligatoire)                               |
| `--output`, `-o`        | chemin du fichier résultat JSON (défaut `resultats.json`)                 |
| `--parker_freq` / `--no-parker_freq` | type de calcul (activé par défaut)                           |
| `--verbose`, `-v`       | affiche les messages d'exécution détaillés                                |

Les emplacements des sorties spécifiques des solvers sont définis dans le
fichier `params.py` lui-même (ex : `vtu_name` pour le .vtu de la MEF ; les
dossiers parents sont créés automatiquement, et un chemin relatif se réfère
au répertoire depuis lequel la commande est lancée).

Le fichier résultat JSON contient les valeurs calculées, le temps de
résolution, ainsi que toutes les dimensions du réseau et les paramètres
numériques utilisés (résultat autoporteur et reproductible). Les sorties
graphiques du solver MEF (modes propres au format .vtu) s'ouvrent dans
Paraview.

Lancer les tests :

```bash
pytest
```

## Fichier de paramètres

Un fichier `params.py` est un simple script Python définissant des variables :

```python
solver_name = "Koch 2D"  # solver à utiliser

# Géométrie du réseau de lames (ReseauLames)
d = 2e-3       # Epaisseur des lames en m
b = 6e-2       # Largeur des lames en m
L = 50e-2      # Envergure des lames en m
N = 5          # Nombre de lames
s = 6e-2       # Espacement entre les lames en m
chi = 0.0      # Angle de décalage des lames en degrés

# Paramètres numériques du solver (ParamsKoch ou ParamsMEF)
...
```

Des exemples complets sont fournis dans `examples/` (`params_koch.py`,
`params_mef.py`). Remarque : `chi` est exprimé en degrés pour tous les
solvers ; chaque solver effectue sa propre conversion en radians.

## Arborescence

```
src/
├── constants.py          # constantes physiques (vitesse du son...)
├── utils/                # fonctions utilitaires transverses (conversions d'unités...)
├── parker/
│   ├── core/             # socle commun : BaseSolver, modeles de donnees (ne depend de personne)
│   └── solvers/          # un dossier par solver (params.py + solvers.py + utilitaires)
│       ├── koch/         # methode analytique de Koch
│       └── mef/          # elements finis : maillage gmsh, resolution skfem, sortie .vtu
├── io/                   # chargement des params, sauvegarde generique des resultats (JSON)
├── cli.py                # point d'entree ligne de commande (mince : parse et delegue)
└── app.py                # orchestration : charge params -> build -> run -> sauvegarde
```

## Ajouter un nouveau solver

1. Créer un dossier `src/parker/solvers/<nom>/`
2. Y définir une dataclass de paramètres dans `params.py` (avec un
   `__post_init__` de validation si nécessaire)
3. Implémenter un `Solver(BaseSolver)` dans `solvers.py`, avec son
   `SOLVER_NAME`, son attribut `param_num` (classe des paramètres) et sa
   méthode `run()` ; redéfinir `build()` si un pré-traitement est nécessaire
   (ex : maillage)
4. Importer le module dans `src/parker/solvers/__init__.py` pour
   l'enregistrer : sans cet import, la classe n'est jamais chargée et
   `BaseSolver.__subclasses__()` ne la verra pas

Règle d'architecture : les dépendances ne vont que dans un sens
(`core` <- `solvers` <- `io`/`app`/`cli`). Les sorties spécifiques d'un
solver (ex : .vtu) restent dans le dossier du solver ; `io` est réservé aux
entrées/sorties génériques.
