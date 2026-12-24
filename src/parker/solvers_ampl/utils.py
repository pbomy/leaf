import numpy as np

from src.parker.core.base import ReseauLames
from src.parker.core.models import FEMField
from src.parker.solvers_ampl.params import ParamsParkerAmpl

BF_RTOL = 3     # Tolérance relative du voisinage proche du bord de fuite (ratio de l'épaisseur des lames)
LIGNE_RTOL = 1e-2

def _near_BF(field:FEMField, reseau:ReseauLames) -> list:
    """
    Retourne la liste des indices des points du maillage se situant proche du bord de fuite d'une lame

    Args
    -------
    - field : correspond à un champ lisibile par skfem du plan XY
    - reseau : est le réseau de lames correspondant
    """
    x_BF = reseau.b / 2
    y_BF = 0

    l_voisinage_BF = []
    for i,X in enumerate(field.points):
        if (X[0]-x_BF)**2 + (X[1]-y_BF)**2 < (BF_RTOL*reseau.d)**2:
            l_voisinage_BF.append(i)

    return l_voisinage_BF

def get_gradPhiXY_max(field:FEMField, reseau:ReseauLames, params:ParamsParkerAmpl) -> float:
    """
    Calcule le gradient maximal aux abord du bord de fuite de la lame
    """
    idx_near_BF = _near_BF(field, reseau)

    field_name = f"Mode XY {str(params.numero_mode_xy).zfill(4)}"

    # --- Calcul du gradient ----

    dPhi_dy = field.grad(field_name)[idx_near_BF, 1]  

    return np.max(np.abs(dPhi_dy))

def get_lignePhiYZ_z(field:FEMField, reseau:ReseauLames, params:ParamsParkerAmpl) -> tuple[list, list]:
    """
    Renvoie les vecteurs de coordonnées en envergure (z) et de déformée modale des points situées sur la ligne dans la direction z le long de la lame du côté droit (y positif).
    Les indices sont triés par z croissants
    """
    l_z_ligne   = []
    l_PhiYZ_z   = []

    field_name = f"Mode YZ {str(params.numero_mode_xy).zfill(4)}"

    y_lame = reseau.d / 2

    for i, X in enumerate(field.points):
        y = X[1]
        z = X[0]

        if np.isclose(y, y_lame, rtol=LIGNE_RTOL) and np.abs(z)<=reseau.L/2:
            l_z_ligne.append(z)
            l_PhiYZ_z.append(field.point_data[field_name][i])

    l_sort = sorted(zip(l_z_ligne, l_PhiYZ_z))
    l_z_ligne, l_PhiYZ_z = (zip(*l_sort))

    l_z_ligne, l_PhiYZ_z = list(l_z_ligne), list(l_PhiYZ_z)

    return np.array(l_z_ligne), np.array(l_PhiYZ_z) # type: ignore

