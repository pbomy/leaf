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
    Element,
    asm,
    condense,
    solve,
    solver_eigen_scipy_sym,
    Functional
)
from skfem.models.poisson import laplace, mass

from src.constants import c_0
from src.parker.solvers.mef.params import ParamsMEF
from src.parker.core.models import ReseauLames
from src.utils.units import _deg_to_rad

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

    Retourne une NOUVELLE instance de Mesh portant ce groupe.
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
    return Basis(mesh, element() if inspect.isclass(element) else element)


def _build_matrices(base: Basis) -> tuple[np.ndarray, np.ndarray]:
    """
    Construit la matrice du Laplacien et la matrice de masse pour traduire
    l'équation d'Helmholtz en un système matriciel.
    """
    return asm(laplace, base), asm(mass, base)


def solve_eigen_helmholtz(mesh: Mesh, params: ParamsMEF) -> tuple[np.ndarray, np.ndarray, Basis]:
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

    # Modes propres unitaires
    for i in range(len(P[0,:])):
        P[:,i] = P[:,i]/np.max(np.abs(P[:,i]))

    return f, P, base

def _is_in_reseau(x:np.ndarray, reseau:ReseauLames, plane:str) -> np.ndarray:
    """
    Renvoie un booléen True si la coordonnée de la maille est comprise dans le réseau de lames, False sinon.
    plane est soit 'xy' ou 'yz'
    """
    r = reseau
    if plane == 'xy':
        chi_rad = _deg_to_rad(r.chi)
        Lx = r.b + (r.N - 1) * r.s * np.sin(chi_rad)
        Ly =  r.d * r.N + r.s * (r.N - 1)

        return (
            (x[1] >= -Ly / 2)
            & (x[1] <= Ly / 2)
            & (x[0] >= -r.b / 2 + Lx / Ly * np.sin(chi_rad) * x[1])
            & (x[0] <= r.b / 2 + Lx / Ly * np.sin(chi_rad) * x[1])
        )

    elif plane == 'yz':
        Ly =  r.d * r.N + r.s * (r.N - 1)
        Lz = r.L

        return (
            (x[0] >= -Ly / 2)
            & (x[0] <= Ly / 2)
            & (x[1] >= -Lz / 2)
            & (x[1] <= Lz / 2)
        )

def is_in_reseau_xy(x:np.ndarray, reseau:ReseauLames) -> np.ndarray:
    return _is_in_reseau(x, reseau, plane='xy')

def is_in_reseau_yz(x:np.ndarray, reseau:ReseauLames) -> np.ndarray:
    return _is_in_reseau(x, reseau, plane='yz')

@Functional
def _integrate_P(w):
    return w.P

def _integrate_field(base:Basis, P:np.ndarray) -> float:
    P_interp = base.interpolate(P)
    return _integrate_P.assemble(base, P=P_interp)

def get_energy(mesh:Mesh, element:Element, reseau:ReseauLames, P:np.ndarray, plane:str) -> tuple[float, float]:
    """
    Renvoie l'énergie moyenne comprise au sein du réseau et en dehors
    """
    if plane == 'xy':
        new_mesh = mesh.with_subdomains({
            'in_reseau': lambda x: is_in_reseau_xy(x, reseau),
            'out_reseau': lambda x : ~is_in_reseau_xy(x, reseau)
        })
        base = Basis(new_mesh, element)
        base_in_reseau = base.with_elements('in_reseau')
        base_out_reseau = base.with_elements('out_reseau')

        ones = np.ones(base.N)
        area_in_reseau  = _integrate_field(base_in_reseau, ones)
        area_out_reseau = _integrate_field(base_out_reseau, ones)

        E_in  = _integrate_field(base_in_reseau, P**2) / area_in_reseau
        E_out = _integrate_field(base_out_reseau, P**2) / area_out_reseau

        return E_in, E_out

    elif plane == 'yz':
        new_mesh = mesh.with_subdomains({
            'in_reseau': lambda x: is_in_reseau_yz(x, reseau),
            'out_reseau': lambda x : ~is_in_reseau_yz(x, reseau)
        })
        base_in_reseau = Basis(
            new_mesh,
            element,
            elements='in_reseau'
        )
        base_out_reseau = Basis(
            new_mesh,
            element,
            elements='out_reseau'
        )

        area_in_reseau  = _integrate_field(base_in_reseau, np.ones(np.shape(P)))
        area_out_reseau = _integrate_field(base_out_reseau, np.ones(np.shape(P)))

        E_in  = _integrate_field(base_in_reseau, P**2) / area_in_reseau
        E_out = _integrate_field(base_out_reseau, P**2) / area_out_reseau

        return E_in, E_out       


def _sort_power(mesh:Mesh, params:ParamsMEF, reseau:ReseauLames, P:np.ndarray, f:np.ndarray, plane=str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Trie les modes et fréquences de Parker du plan selon le rapport entre l'énergie acoustique
    comprise dans le réseau de lames et celle hors du domaine.
    Retourne la liste des ratios d'énergie dans triées dans l'ordre décroissants et les vecteurs propres triés en accord
    """
    l_ratio = []
    element = getattr(skfem, params.element)
    P = P.T
    for i in range(len(P)):
        P_i = P[i]
        E_in, E_out = get_energy(mesh, element() if inspect.isclass(element) else element, reseau, P_i, plane)
        l_ratio.append(E_in/E_out)
        
    l_sorted = zip(l_ratio, P[:,], f)
    l_sorted = sorted(l_sorted, reverse=True)
    l_ratio, P, f = zip(*l_sorted)

    return np.array(l_ratio), np.array(P).T, np.array(f)

def sort_power_xy(mesh:Mesh, params:ParamsMEF, reseau:ReseauLames, P:np.ndarray, f:np.ndarray,) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    return _sort_power(mesh, params, reseau, P, f, 'xy')

def sort_power_yz(mesh:Mesh, params:ParamsMEF, reseau:ReseauLames, P:np.ndarray, f:np.ndarray,) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    return _sort_power(mesh, params, reseau, P, f, 'yz')