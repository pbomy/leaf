"""
Contient les fonctions permettant de construire les matrices de la méthode aux éléments finis
"""

from skfem import (
    Mesh,
    Basis,
    Element,
    asm,
    solve,
    condense,
    solver_eigen_scipy_sym
)
from skfem.models.poisson import laplace, mass
from src.parker.solvers.mef.mesh import _get_cur_path
from src.parker.solvers.mef.params import ParamsMEF
import numpy as np
from src.constants import c_0

def _get_domain_radius(mesh: Mesh) -> float:
    """
    À partir d'un maillage, instance de la classe Mesh, d'un réseau de lames et de domaine circulaire, renvoie le rayon du domaine
    """
    X = mesh.p

    return np.max(np.sqrt(X[0]**2 + X[1]**2))

def _limite_ext(mesh: Mesh) -> None:
    """
    Crée un groupe d'éléments situés sur la limite extérieur du domaine et le nomme 'limite_ext' en modifiant le maillage, instance de Mesh
    """
    R = _get_domain_radius(mesh)

    def out_func(x):
        sol = np.zeros(len(x[0]))
        for i in range(len(x[0])):
            xi  = x[0,i]
            yi  = x[1,i]
            sol[i] = np.isclose(xi**2+yi**2,R**2,1e-3)
        return sol

    mesh = (mesh.with_boundaries({'limite_ext':out_func}))

def _make_basis(mesh:Mesh, params:ParamsMEF) -> Basis:
    """
    Retourne une instance de basis qui est la base produit à partir du maillage mesh et de l'élement params.element
    """
    element = getattr(Element, params.element)
    return Basis(mesh, element)

def _build_matrices(base:Basis) -> tuple[np.ndarray,np.ndarray]:
    """
    Construit la matrice du Laplacien et la matrice de masse pour traduire l'équation d'Helmholtz en un système matriciel
    """
    return asm(laplace, base), asm(mass,base)

def solve_eigen_helmholtz(mesh: Mesh, params:ParamsMEF) -> tuple[np.ndarray, np.ndarray]:
    """
    Résout le problème aux valeurs propres de l'équation de Helmholtz.

    Args:
    mesh : instance de Mesh
    params : Paramètres de la MEF

    Retourne:
    f : vecteur contenant les fréquences propres
    P : vecteur contenant les modes propres
    """
    _limite_ext(mesh)
    base = _make_basis(mesh, params)
    A, M = _build_matrices(base)
    k, P = solve(*condense(A, M, D=base.get_dofs('limite_ext')), solver=solver_eigen_scipy_sym(k=params.n_valeurs_propres))

    f = np.sqrt(k) / 2 / np.pi * c_0
    return f, P

def sort_power(P):
    """
    Trie les modes de Parker selon le rapport entre l'énergie acoustique comprise dans le réseau de lames et celle hors du domaine
    """
    pass