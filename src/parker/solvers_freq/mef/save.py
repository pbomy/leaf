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
import meshio


def save_vtu(fields: dict, basis: skfem.Basis, filename: str | Path) -> None:
    """
    Enregistre les champs ``fields`` (dictionnaire {nom : array}) sur le
    maillage ``mesh`` dans le fichier ``filename`` (.vtu).

    Les champs doivent être définis aux sommets du maillage : chaque tableau
    doit avoir une valeur par sommet (longueur = ``mesh.nvertices``).
    """
    filename = Path(filename)
    filename.parent.mkdir(parents=True, exist_ok=True)

    # Vérification du type de maillage et de l'élément
    if not isinstance(basis.mesh, skfem.MeshTri):
        raise TypeError("Cette fonction attend un maillage triangulaire.")

    # Coordonnées des degrés de liberté P2 :
    # sommets + milieux des arêtes
    points = basis.doflocs.T

    # Connectivité des triangles P2 :
    # 6 degrés de liberté par triangle
    cells = basis.element_dofs.T

    # Vérification de la compatibilité des champs
    point_data = {}

    for name, field in fields.items():
        values = np.asarray(field)

        if values.ndim != 1 or len(values) != basis.N:
            raise ValueError(
                f"Le champ '{name}' doit contenir {basis.N} valeurs "
                f"(une par degré de liberté P2). "
                f"Forme reçue : {values.shape}."
            )

        point_data[name] = values

    # Construction du maillage meshio
    vtu_mesh = meshio.Mesh(
        points=points,
        cells=[
            ("triangle6", cells)
        ],
        point_data=point_data,
    )

    # Avertissement concernant les chemins non ASCII sous Windows
    if any(ord(c) > 127 for c in str(filename)):
        warnings.warn(
            f"Le chemin '{filename}' contient des caractères non ASCII. "
            "ParaView peut rencontrer des difficultés pour l'ouvrir sous Windows."
        )

    vtu_mesh.write(filename)
