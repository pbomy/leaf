"""
Solveurs pour les méthodes aux éléments finis 2D et 3D.

Chaque classe hérite de ``BaseSolver`` : son ``SOLVER_NAME`` permet de la
retrouver depuis un fichier ``params.py``, et ``param_num`` déclare la classe
des paramètres numériques qu'elle attend.
"""

import time
from pathlib import Path

from skfem import Mesh

from src.parker.core.base import BaseSolver
from src.parker.core.models import ReseauLames, Resultats
from src.parker.solvers.mef.mesh import (
    create_mesh_xy,
    make_xy_geo,
    mesh_xy_filename,
)
from src.parker.solvers.mef.params import ParamsMEF
from src.parker.solvers.mef.save import save_vtu
from src.parker.solvers.mef.mef_utils import solve_eigen_helmholtz


class SolverMEF2D(BaseSolver):
    """
    Solver réalisant une MEF du plan XY.

    Le calcul se déroule en deux étapes :
    1. ``build()``  : génération du fichier .geo paramétré puis maillage
       du domaine avec Gmsh (fichier .msh temporaire) ;
    2. ``run()``    : résolution du problème aux valeurs propres de
       Helmholtz sur ce maillage avec scikit-fem, puis sauvegarde des
       modes dans un fichier .vtu (visualisable dans Paraview).
    """

    SOLVER_NAME = "MEF 2D"
    reseau: type = ReseauLames
    param_num: type = ParamsMEF

    def __init__(self, reseau: ReseauLames, params, logger=None, dossier_sortie=None) -> None:
        super().__init__(reseau, params, logger, dossier_sortie)
        # Alias de lisibilité vers les paramètres numériques de la MEF
        self.param_MEF = self.params

    def build_mesh(self) -> None:
        """Génère le fichier .geo paramétré puis lance le maillage Gmsh du plan XY."""
        make_xy_geo(self.reseau, self.param_MEF)
        create_mesh_xy()

    def build(self) -> None:
        """Préparation du calcul : création du maillage."""
        self.build_mesh()

    def run(self) -> Resultats:
        """
        Lance le calcul MEF pour la résolution de la fréquence de Parker en 2D
        et retourne les résultats sous forme d'objet ``Resultats``. Les modes
        propres sont sauvegardés dans un fichier .vtu (dans ``dossier_sortie``
        s'il a été renseigné, sinon au chemin ``vtu_name`` des paramètres).
        """
        t0 = time.perf_counter()

        # Maillage : construit par build() ; reconstruction automatique s'il manque
        if not Path(mesh_xy_filename).is_file():
            self.build_mesh()

        mesh = Mesh.load(mesh_xy_filename)
        f, P = solve_eigen_helmholtz(mesh, self.param_MEF)

        # Fichier .vtu de sortie : dans dossier_sortie si renseigné, sinon vtu_name
        vtu_path = self.param_MEF.vtu_name
        if self.dossier_sortie is not None:
            vtu_path = self.dossier_sortie / Path(vtu_path).name

        resultats = Resultats(solver_name=self.SOLVER_NAME)
        d_vtu: dict[str, object] = {}
        n_modes = min(self.param_MEF.n_save_modes, f.size)
        for i in range(n_modes):
            resultats.add_field(f"Mode_{i}", f[i])
            d_vtu[f"Mode_{i}"] = P[:, i]
        save_vtu(d_vtu, mesh, vtu_path)

        resultats.metadata["Temps de résolution"] = f"{time.perf_counter() - t0:.6f} s"
        resultats.metadata["Fichier vtu"] = str(vtu_path)

        return resultats
