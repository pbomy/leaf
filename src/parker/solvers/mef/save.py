"""
Sauvegarde des modes propres d'une MEF au format .vtu, visualisable
dans Paraview.

Ce module est spécifique au solver MEF : il vit dans son paquet
(``solvers/mef``) et non dans ``io``, qui reste réservé aux sorties
génériques (JSON).
"""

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
    filename = Path(filename)
    filename.parent.mkdir(parents=True, exist_ok=True)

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
