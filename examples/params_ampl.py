"""
Exemple de fichier params.py pour le calcul d'amplification des modes de Parker.

Ce fichier ne contient que les variables absentes du résultat .json du
calcul MEF précédent (cf. ``src/io/load_ampl_params.charger_ampl``) :

- ``numero_mode_xy`` / ``numero_mode_yz`` : numéros des modes à étudier,
  tels qu'ils apparaissent dans les fichiers .vtu ("Mode XY 1", "Mode YZ 2"...).
- ``vtu_MEF_XY`` / ``vtu_MEF_YZ`` (optionnel) : chemins des fichiers .vtu
  du calcul MEF. S'ils ne sont pas renseignés ici, les chemins enregistrés
  dans les métadonnées du .json sont réutilisés automatiquement.

Les dimensions du réseau de lames ne doivent PAS être redéclarées ici :
elles sont relues directement depuis le fichier .json du calcul MEF.
"""

numero_mode_xy = 1    # Numéro du mode beta dans le .vtu du plan XY
numero_mode_yz = 1    # Numéro du mode beta dans le .vtu du plan YZ

# Décommenter pour surcharger les chemins enregistrés dans le .json :
# vtu_MEF_XY = 'resultats_mef/resultat_MEF3D_xy.vtu'     # VTU du plan XY
# vtu_MEF_YZ = 'resultats_mef/resultat_MEF3D_yz.vtu'     # VTU du plan YZ
