"""
Exemple de fichier de paramètres pour le solver MEF 2D (éléments finis).

Chaque variable correspond :
- soit à un champ de ``ReseauLames`` (géométrie du réseau de lames) ;
- soit à un champ de ``ParamsMEF`` (paramètres numériques de la méthode) ;
- soit au mot clé ``solver_name`` qui désigne le solver à utiliser.

Remarque : ``chi`` est attendu en DEGRÉS (la conversion en radians est faite
par chaque solver : dans le fichier .geo gmsh pour la MEF, à l'appel du
solveur pour Koch).

Nécessite l'exécutable gmsh (paquet système, ou « pip install gmsh »).

Les modes propres sont écrits dans le fichier ``vtu_name`` ci-dessous (un
chemin relatif se réfère au répertoire depuis lequel la commande est lancée,
les dossiers parents étant créés automatiquement). Lancer le calcul avec :

    python -m src.cli --params examples/params_mef.py --output resultats.json
"""

# ------------ Choix du solver ------------

solver_name = "MEF 2D"

# ------------ Géométrie du réseau de lames (ReseauLames) ------------

d = 2e-3            # Epaisseur des lames en m
b = 6e-2            # Largeur (corde) des lames en m
L = 50e-2           # Envergure (longueur) des lames en m
N = 5               # Nombre de lames
s = 60e-3           # Espacement entre les lames en m
chi = 0            # Angle de décalage des lames en DEGRÉS

# ------------ Paramètres numériques (ParamsMEF) ------------

taille_maille_min = 0               # Taille minimale des mailles au centre du domaine (m). Si vaut zéro, la taille sera calculée automatiquement
taille_maille_max = 0               # Taille maximale des mailles à l'extérieur du domaine (m). Si vaut zéro, la taille sera calculée automatiquement
rayon_xy = 0                        # Rayon du domaine circulaire XY (m). Si vaut zéro, le rayon sera calculé automatiquement
rayon = 0                           # Rayon du domaine circulaire YZ (m). Si vaut zéro, le rayon sera calculé automatiquement
element = 'ElementTriP2'            # Nom de la classe scikit-fem de l'élément utilisé pour les éléments de la MEF
n_valeurs_propres = 500              # Nombre de modes propres à calculer
n_save_modes = 50                   # Nombre de modes à sauvegarder (<= n_valeurs_propres)
vtu_dir = 'resultats_mef/'               # Chemin vers lequel les fichiers .vtu des modes propres sont enregistrés (dossiers créés au besoin)