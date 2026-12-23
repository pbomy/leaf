"""
Solveurs pour les méthodes aux éléments finis 2D et 3D.

Chaque classe hérite de ``BaseSolver`` : son ``SOLVER_NAME`` permet de la
retrouver depuis un fichier ``params.py``, et ``param_num`` déclare la classe
des paramètres numériques qu'elle attend.
"""

import time
from pathlib import Path

from skfem import Mesh
from concurrent.futures import ProcessPoolExecutor

from src.parker.core.base import BaseSolver
from src.parker.core.models import ReseauLames, Resultats
from src.parker.solvers_freq.mef.mesh import (
    create_mesh_xy, create_mesh_yz,
    make_xy_geo, make_yz_geo,
    mesh_xy_filename, mesh_yz_filename
)
from src.parker.solvers_freq.mef.params import ParamsMEF
from src.parker.solvers_freq.mef.save import save_vtu
from src.parker.solvers_freq.mef.mef_utils import (
    solve_eigen_helmholtz,
    sort_power_xy, sort_power_yz
)
from src.parker.core.strouhal_lame import _determ_St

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

    def __init__(self, reseau: ReseauLames, params, logger=None) -> None:
        super().__init__(reseau, params, logger)
        # Alias de lisibilité vers les paramètres numériques de la MEF
        self.param_MEF = self.params

    def build_mesh(self) -> None:
        """Génère le fichier .geo paramétré puis lance le maillage Gmsh du plan XY."""
        make_xy_geo(self.reseau, self.param_MEF) # type: ignore
        create_mesh_xy()

    def build(self) -> None:
        """Préparation du calcul : création du maillage."""
        self.build_mesh()

    def run(self) -> Resultats:
        """
        Lance le calcul MEF pour la résolution de la fréquence de Parker en 2D
        et retourne les résultats sous forme d'objet ``Resultats``. Les modes
        propres sont sauvegardés dans le fichier .vtu dont le chemin est
        ``vtu_dir`` dans les paramètres (les dossiers parents sont créés
        automatiquement ; un chemin relatif se réfère au répertoire de lancement).
        """
        t0 = time.perf_counter()

        # Maillage : construit par build() ; reconstruction automatique s'il manque
        if not Path(mesh_xy_filename).is_file():
            self.build_mesh()

        mesh = Mesh.load(mesh_xy_filename)
        f, P, base = solve_eigen_helmholtz(mesh, self.param_MEF)

        l_ratio, P, f = sort_power_xy(mesh, self.param_MEF, self.reseau, P, f) # type: ignore
        # Fichier .vtu de sortie : dossier défini par vtu_dir dans params.py
        vtu_path = Path(self.param_MEF.vtu_dir) / 'resultat_MEF2D.vtu'

        resultats = Resultats(solver_name=self.SOLVER_NAME)
        d_vtu: dict[str, object] = {}
        n_modes = min(self.param_MEF.n_save_modes, len(f))
        for i in range(n_modes):
            resultats.add_field(f"Mode {str(i+1).zfill(4)}", f[i])
            d_vtu[f"Mode {str(i+1).zfill(4)}"] = P[base.nodal_dofs[0], i] # type: ignore
        save_vtu(d_vtu, mesh, vtu_path)

        for i in range(n_modes):
            resultats.add_field(f"Ratio energie mode {str(i+1).zfill(4)}", l_ratio[i])

        resultats.add_field("Nombre de Strouhal", _determ_St(self.reseau.b, self.reseau.d))

        resultats.metadata["Temps de résolution"] = f"{time.perf_counter() - t0:.6f} s"
        resultats.metadata["Fichier vtu"] = str(vtu_path)

        return resultats

class SolverMEF3D(BaseSolver):
    """
    Solver réalisant une MEF du plan XY et YZ pour l'obtention des modes de Parker 3D.

    Le calcul se déroule en deux étapes :
    1. ``build()``  : génération du fichier .geo paramétré puis maillage
       du domaine avec Gmsh (fichier .msh temporaire) ;
    2. ``run()``    : résolution du problème aux valeurs propres de
       Helmholtz sur ce maillage avec scikit-fem, puis sauvegarde des
       modes dans un fichier .vtu (visualisable dans Paraview).
    """

    SOLVER_NAME = "MEF 3D"
    reseau: type = ReseauLames
    param_num: type = ParamsMEF

    def __init__(self, reseau: ReseauLames, params, logger=None) -> None:
        super().__init__(reseau, params, logger)
        # Alias de lisibilité vers les paramètres numériques de la MEF
        self.param_MEF = self.params

    def build_mesh_xy(self) -> None:
        """Génère le fichier .geo paramétré puis lance le maillage Gmsh du plan XY."""
        make_xy_geo(self.reseau, self.param_MEF) # type: ignore
        create_mesh_xy()

    def build_mesh_yz(self) -> None:
        """Génère le fichier .geo paramétré puis lance le maillage Gmsh du plan YZ."""
        make_yz_geo(self.reseau, self.param_MEF) # type: ignore
        create_mesh_yz()

    def build_mesh(self) -> None:
        """Maillage complet : plan XY puis plan YZ."""
        self.build_mesh_xy()
        self. build_mesh_yz()

    def build(self) -> None:
        """Préparation du calcul : création du maillage."""
        self.build_mesh()

    def run(self) -> Resultats:
        """
        Lance le calcul MEF pour la résolution de la fréquence de Parker en 3D
        et retourne les résultats sous forme d'objet ``Resultats``. Les modes
        propres sont sauvegardés dans le fichier .vtu dont le chemin est
        ``vtu_dir`` dans les paramètres (les dossiers parents sont créés
        automatiquement ; un chemin relatif se réfère au répertoire de lancement).
        """
        t0 = time.perf_counter()

        # Maillage : construit par build() ; reconstruction plan par plan si un fichier manque
        if not Path(mesh_xy_filename).is_file():
            self.build_mesh_xy()

        mesh_xy = Mesh.load(mesh_xy_filename)

        if not Path(mesh_yz_filename).is_file():
            self.build_mesh_yz()

        mesh_yz = Mesh.load(mesh_yz_filename)

        with ProcessPoolExecutor(max_workers=2) as executor:
            future1 = executor.submit(solve_eigen_helmholtz, mesh_xy, self.param_MEF)
            future2 = executor.submit(solve_eigen_helmholtz, mesh_yz, self.param_MEF)

        f_xy, P_xy, base_xy = future1.result()
        f_yz, P_yz, base_yz = future2.result()
        
        l_ratio_xy, P_xy, f_xy = sort_power_xy(mesh_xy, self.param_MEF, self.reseau, P_xy, f_xy) # type: ignore
        l_ratio_yz, P_yz, f_yz = sort_power_yz(mesh_yz, self.param_MEF, self.reseau, P_yz, f_yz) # type: ignore

        # Fichiers .vtu de sortie : dossier défini par vtu_dir dans params.py
        vtu_path_xy = Path(self.param_MEF.vtu_dir) / 'resultat_MEF3D_xy.vtu'
        vtu_path_yz = Path(self.param_MEF.vtu_dir) / 'resultat_MEF3D_yz.vtu'

        resultats = Resultats(solver_name=self.SOLVER_NAME)

        # XY
        d_vtu_xy: dict[str, object] = {}
        n_modes_xy = min(self.param_MEF.n_save_modes, f_xy.size)
        for i in range(n_modes_xy):
            resultats.add_field(f"Mode XY {str(i+1).zfill(4)}", f_xy[i])
            d_vtu_xy[f"Mode XY {str(i+1).zfill(4)}"] = P_xy[base_xy.nodal_dofs[0], i] # type: ignore
        save_vtu(d_vtu_xy, mesh_xy, vtu_path_xy)

        for i in range(n_modes_xy):
            resultats.add_field(f"Ratio energie mode XY {str(i+1).zfill(4)}", l_ratio_xy[i])

        # YZ
        d_vtu_yz: dict[str, object] = {}
        n_modes_yz = min(self.param_MEF.n_save_modes, f_yz.size)
        for i in range(n_modes_yz):
            resultats.add_field(f"Mode YZ {str(i+1).zfill(4)}", f_yz[i])
            d_vtu_yz[f"Mode YZ {str(i+1).zfill(4)}"] = P_yz[base_yz.nodal_dofs[0], i] # type: ignore
        save_vtu(d_vtu_yz, mesh_yz, vtu_path_yz)

        for i in range(n_modes_yz):
            resultats.add_field(f"Ratio energie mode YZ {str(i+1).zfill(4)}", l_ratio_yz[i])

        resultats.add_field("Nombre de Strouhal", _determ_St(self.reseau.b, self.reseau.d))

        resultats.metadata["Temps de résolution"] = f"{time.perf_counter() - t0:.6f} s"
        resultats.metadata["Fichier vtu XY"] = str(vtu_path_xy)
        resultats.metadata["Fichier vtu YZ"] = str(vtu_path_yz)

        return resultats