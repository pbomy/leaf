from src.parker.core.base import BaseSolver
from src.parker.core.models import ReseauLames
from src.parker.solvers_ampl.params import ParamsParkerAmpl

class SolverParkerAmpl(BaseSolver):
    """
    Solver permettant d'estimer la mise en cohérence du ton éolien en résonance de Parker à l'aide d'une loi empirique et de son amplification

    Le calcul se déroule de la manière suivante :
    1. Détermination du maximum de gradient de déformée modale aux abords du bord de fuite de la lame
    2. Esimation du profil de déformée modale le long d'une lame dans la direction z
    3. Calcul du profil de gradient de déformée modale avec dPhi_dy(z) = dPhiXY_dy_max * PhiYZ(z)
    4. Estimation du paramètre Lambda_va
    5. Utilisation de la loi ell_c = mu * (Lambda_va - Lambda_seuil) pour déterminer ell_c
    6. Estimation de la contribution à l'amplification acoustique : Delta L_w ~ 10 log(ell_c/ell_c0)
    """
    SOLVER_NAME = "PARKER AMPL"
    reseau: type = ReseauLames
    params: type = ParamsParkerAmpl

    def __init__(self, reseau:ReseauLames, params:ParamsParkerAmpl, logger=None) -> None:
        super().__init__(reseau, params, logger)

