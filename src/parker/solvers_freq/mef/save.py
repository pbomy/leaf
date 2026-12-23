"""
Sauvegarde des modes propres d'une MEF au format .vtu, visualisable
dans Paraview.

Ce module est spécifique au solver MEF : il vit dans son paquet
(``solvers/mef``) et non dans ``io``, qui reste réservé aux sorties
génériques (JSON).
"""

import warnings
from pathlib import Path

import numpy as np
import skfem


def save_vtu(fields: dict, mesh: skfem.Mesh, filename: str | object) -> None:
    """
    Enregistre les champs ``fields`` (dictionnaire {nom : array}) sur le
    maillage ``mesh`` dans le fichier ``filename`` (.vtu).

    Les champs doivent être définis aux sommets du maillage : chaque tableau
    doit avoir une valeur par sommet (longueur = ``mesh.nvertices``).
    """
    filename = Path(filename) # type: ignore
    filename.parent.mkdir(parents=True, exist_ok=True)

    # Avertissement : ParaView/VTK sous Windows ouvre les fichiers avec
    # l'encodage de la locale système (souvent CP1252, limité à l'ASCII de
    # base) et peut refuser un chemin contenant des accents, alors que
    # l'écriture en Python (meshio) fonctionne sans problème.
    if any(ord(c) > 127 for c in str(filename)):
        warnings.warn(
            f"Le chemin de sortie '{filename}' contient des caractères non ASCII "
            "(accents, cédilles...). Le fichier est écrit correctement, mais "
            "ParaView/VTK peut ne pas savoir l'ouvrir sous Windows. Utilisez de "
            "préférence un chemin sans accents (ex : 'resultats_mef'), ou créez "
            "un alias de dossier sans accent : "
            "« mklink /J C:\\OutilsAero \"C:\\...\\Outils aéroacoustiques\" »."
        )

    n_sommets = mesh.nvertices

    # Vérification préalable de la compatibilité champs / maillage : un
    # champ de longueur incorrecte produirait sinon un fichier .vtu corrompu.
    for nom, champ in fields.items():
        champ = np.asarray(champ)
        if champ.ndim != 1 or champ.shape[0] != n_sommets:
            raise ValueError(
                f"Le champ '{nom}' ({champ.shape[0]} valeurs) n'est pas compatible avec le "
                f"maillage ({n_sommets} sommets). Les champs doivent être définis aux "
                "sommets du maillage (cf. solve_eigen_helmholtz qui retourne les modes "
                "restreints aux sommets)."
            )

    mesh.save(filename, point_data=fields)
