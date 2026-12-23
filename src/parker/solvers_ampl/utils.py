import numpy as np

from src.parker.core.base import ReseauLames
from src.parker.core.models import FEMField
from src.parker.solvers_ampl.params import ParamsParkerAmpl

BF_RTOL = 3     # Tolérance relative du voisinage proche du bord de fuite (ratio de l'épaisseur des lames)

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

# def get_gradPhiXY_max(field:FEMField, reseau:ReseauLames, params:ParamsParkerAmpl) -> float:
#     """
#     Calcule le gradient maximal aux abord du bord de fuite de la lame
#     """
#     idx_near_BF = _near_BF(field, reseau)

#     # --- Calcul du gradient ----

#     disc_field = field.get_field(f"Mode XY {str(params.numero_mode_xy)}", params.element)

#     dPhi_dy = disc_field.grad # type: ignore

#     return np.max(dPhi_dy)



# reseau = ReseauLames(d=2e-3,b=6e-2)
# params = ParamsParkerAmpl(numero_mode_xy=1)
# idx_near = _near_BF(field, reseau)

field = FEMField.from_vtu('C:/Users/pbomy/Documents/Outils aeroacoustiques/Leaf/resultats_mef/resultat_MEF3D_xy.vtu')

print(field.gradient('Mode XY 1', 'ElementTriP1'))