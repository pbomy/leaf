"""
Contient les fonctions permettant de construire et résoudre le problème
aux valeurs propres de la méthode aux éléments finis (équation de Helmholtz).
"""

import inspect

import numpy as np
import skfem
from skfem import (
    Basis,
    Mesh,
    asm,
    condense,
    solve,
    solver_eigen_scipy_sym,
)
from skfem.models.poisson import laplace, mass

from src.constants import c_0
from src.parker.solvers.mef.params import ParamsMEF

# Tolérance relative utilisée pour repérer les facettes situées sur le cercle
# de rayon R (bord extérieur du domaine) : les milieux des facettes du bord
# sont légèrement à l'intérieur du cercle (flèche du segment de corde), la
# tolérance doit donc rester large devant cette approximation polygonale.
_RTOL_LIMITE = 1e-2


def _get_domain_radius(mesh: Mesh) -> float:
    """
    À partir d'un maillage, instance de la classe Mesh, d'un réseau de lames
    et de domaine circulaire, renvoie le rayon du domaine.
    """
    X = mesh.p

    return np.max(np.sqrt(X[0]**2 + X[1]**2))


def _limite_ext(mesh: Mesh) -> Mesh:
    """
    Crée un groupe d'éléments situés sur la limite extérieure du domaine et
    le nomme 'limite_ext'.

    Retourne une NOUVELLE instance de Mesh portant ce groupe (un maillage
    skfem étant immuable, ``with_boundaries`` ne modifie pas l'original :
    il faut récupérer la valeur de retour).
    """
    R = _get_domain_radius(mesh)

    def out_func(x):
        # Vrai pour les milieux de facettes situés sur le cercle de rayon R
        return np.isclose(np.sqrt(x[0]**2 + x[1]**2), R, rtol=_RTOL_LIMITE)

    return mesh.with_boundaries({'limite_ext': out_func})


def _make_basis(mesh: Mesh, params: ParamsMEF) -> Basis:
    """
    Retourne une instance de Basis qui est la base produit à partir du
    maillage mesh et de l'élément params.element.

    ``params.element`` est le nom complet de la classe scikit-fem
    (ex : ``'ElementTriP2'``), défini au niveau du module ``skfem``.
    """
    element = getattr(skfem, params.element)
    # skfem attend une instance de l'élément fini, pas sa classe
    return Basis(mesh, element() if inspect.isclass(element) else element)


def _build_matrices(base: Basis) -> tuple[np.ndarray, np.ndarray]:
    """
    Construit la matrice du Laplacien et la matrice de masse pour traduire
    l'équation d'Helmholtz en un système matriciel.
    """
    return asm(laplace, base), asm(mass, base)


def solve_eigen_helmholtz(mesh: Mesh, params: ParamsMEF) -> tuple[np.ndarray, np.ndarray]:
    """
    Résout le problème aux valeurs propres de l'équation de Helmholtz.

    Les composantes normales de pression sont imposées nulles sur la limite
    extérieure du domaine (condition de Dirichlet sur 'limite_ext').

    Paramètres
    ----------
    mesh : instance de Mesh
    params : paramètres de la MEF

    Retour
    ------
    f : vecteur contenant les fréquences propres (Hz)
    P : matrice dont la colonne i contient le mode propre i, restreint aux
        sommets du maillage (longueur = mesh.nvertices), prêt pour la
        sauvegarde .vtu (cf. ``save_vtu``)
    """
    mesh = _limite_ext(mesh)
    base = _make_basis(mesh, params)
    A, M = _build_matrices(base)
    k, P = solve(
        *condense(A, M, D=base.get_dofs('limite_ext')),
        solver=solver_eigen_scipy_sym(k=params.n_valeurs_propres),
    )

    # Garde numérique : la plus petite valeur propre peut ressortir très
    # légèrement négative (arrondi) quand la condition de Dirichlet est
    # faible ; on l'écrase à zéro avant la racine carrée.
    f = np.sqrt(np.clip(k, 0.0, None)) / 2 / np.pi * c_0

    # Restreint les modes aux sommets du maillage : les degrés de liberté
    # nodaux correspondent un-à-un aux sommets, ce qui rend les champs
    # directement sauvegardables en données ponctuelles (.vtu).
    P_sommets = np.real(P[base.nodal_dofs[0], :])

    return f, P_sommets


def sort_power(P):
    """
    Trie les modes de Parker selon le rapport entre l'énergie acoustique
    comprise dans le réseau de lames et celle hors du domaine.

    (À implémenter.)
    """
    pass
