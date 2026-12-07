"""
Solveurs pour les méthodes aux éléments finis 2D et 3D.

Chaque classe hérite de ``BaseSolver`` : son ``SOLVER_NAME`` permet de la
retrouver depuis un fichier ``params.py``, et ``param_num`` déclare la classe
des paramètres numériques qu'elle attend.
"""

import time

from src.parker.core.base import BaseSolver
from src.parker.core.models import ReseauLames, Resultats
from src.parker.solvers.mef.params import ParamsMEF
from src.parker.solvers.mef.mesh import (
    make_xy_geo, make_yz_geo,
    create_mesh_xy, create_mesh_yz,
    mesh_xy_filename, mesh_yz_filename
)
from parker.solvers.mef.mef_utils import solve_eigen_helmholtz
from skfem import Mesh
from src.io.save_MEF import save_vtu

class SolverMEF2D(BaseSolver):
    """
    Solveur réalisant une MEF du plan XY
    """
    SOLVER_NAME = "MEF 2D"
    reseau: ReseauLames
    param_MEF: ParamsMEF

    def build_mesh(self) -> None:
        make_xy_geo(self.reseau, self.param_MEF)
        create_mesh_xy()

    def run(self) -> Resultats:
        """
        Lance un calcul MEF pour la résolution de la fréquence de Parker en 2D et retourne le résultats dans un dossier renseigné dans param_MEF et sous la forme d'un objet ``Resultats``
        """
        t0 = time.perf_counter()

        mesh = Mesh.load(mesh_xy_filename)
        f, P = solve_eigen_helmholtz(mesh, self.param_MEF)

        resultats = Resultats(solver_name=self.SOLVER_NAME)
        d_vtu = {}
        for i in range(self.param_MEF.n_save_modes):
            resultats.add_field(f"Mode_{i}", f[i])
            d_vtu[f"Mode_{i}"] = P[:,i]
        save_vtu(d_vtu, mesh, self.param_MEF.vtu_name)

        resultats.metadata["Temps de résolution"] = f"{time.perf_counter() - t0:.6f} s"
        return resultats