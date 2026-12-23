"""
Contient les fonctions permettant de construire et résoudre le problème
aux valeurs propres de la méthode aux éléments finis (équation de Helmholtz),
ainsi que le tri des modes propres selon leur énergie.

Principe du tri énergétique
---------------------------
Un mode de Parker est un mode acoustique concentré au sein du réseau de
lames. Après résolution du problème aux valeurs propres, chaque mode est
donc caractérisé par le rapport

    ratio = énergie moyenne DANS le réseau / énergie moyenne HORS du réseau

Plus ce rapport est élevé, plus le mode a de chances d'être un mode de
Parker. Les modes sont donc triés par ratio décroissant avant sauvegarde,
de sorte que les premiers modes du fichier .vtu soient les meilleurs
candidats.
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
from src.parker.solvers_freq.mef.params import ParamsMEF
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
    return Basis(mesh, element() if inspect.isclass(element) else element) # type: ignore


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
    P : matrice dont la colonne i contient le mode propre i, exprimé sur
        l'ensemble des degrés de liberté de la base (longueur = base.N)
    base : la base scikit-fem utilisée pour la résolution ; permet
        notamment de retrouver les degrés de liberté aux sommets du
        maillage (``base.nodal_dofs``) pour la sauvegarde .vtu
        (cf. ``save_vtu``)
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

    # Modes propres unitaires : chaque colonne est divisée par son maximum
    # absolu, de sorte que max(|P_i|) = 1 (opération vectorisée, équivalente
    # à une boucle sur les colonnes).
    P = P / np.max(np.abs(P), axis=0)

    return f, P, base


def _is_in_reseau(x: np.ndarray, reseau: ReseauLames, plane: str) -> np.ndarray:
    """
    Renvoie un masque booléen : True si la coordonnée x (colonne = point du
    maillage) est comprise dans le réseau de lames, False sinon.

    Paramètres
    ----------
    x : tableau (2, n_points) des coordonnées dans le plan considéré
    reseau : géométrie du réseau de lames
    plane : plan de calcul, 'xy' (section horizontale, lames inclinées
        d'un angle chi) ou 'yz' (section verticale, rectangle englobant)

    Lève ValueError si plane n'est ni 'xy' ni 'yz' (au lieu de renvoyer
    implicitement None, ce qui aurait fait échouer le calcul plus loin
    avec un message obscur).
    """
    r = reseau
    if plane == 'xy':
        # Bande inclinée épousant les lames : la hauteur Ly englobe les N
        # lames d'épaisseur d et les (N-1) espacements s ; la largeur Lx
        # suit l'inclinaison d'angle chi des lames.
        chi_rad = _deg_to_rad(r.chi)
        Lx = r.b + (r.N - 1) * r.s * np.sin(chi_rad)
        Ly = r.d * r.N + r.s * (r.N - 1)

        return (
            (x[1] >= -Ly / 2)
            & (x[1] <= Ly / 2)
            & (x[0] >= -r.b / 2 + Lx / Ly * np.sin(chi_rad) * x[1])
            & (x[0] <= r.b / 2 + Lx / Ly * np.sin(chi_rad) * x[1])
        )

    elif plane == 'yz':
        # Rectangle englobant : hauteur Ly identique au plan xy,
        # largeur Lz = envergure des lames.
        Ly = r.d * r.N + r.s * (r.N - 1)
        Lz = r.L

        return (
            (x[0] >= -Ly / 2)
            & (x[0] <= Ly / 2)
            & (x[1] >= -Lz / 2)
            & (x[1] <= Lz / 2)
        )

    raise ValueError(f"plan inconnu : {plane!r} (attendu 'xy' ou 'yz')")


def is_in_reseau_xy(x: np.ndarray, reseau: ReseauLames) -> np.ndarray:
    """Masque du réseau de lames dans le plan xy (cf. ``_is_in_reseau``)."""
    return _is_in_reseau(x, reseau, plane='xy')


def is_in_reseau_yz(x: np.ndarray, reseau: ReseauLames) -> np.ndarray:
    """Masque du réseau de lames dans le plan yz (cf. ``_is_in_reseau``)."""
    return _is_in_reseau(x, reseau, plane='yz')


@Functional
def _integrate_P(w):
    """Forme fonctionnelle : intégrale du champ interpolé P sur la base."""
    return w.P


def _integrate_field(base: Basis, P: np.ndarray) -> float:
    """
    Intègre le champ P (exprimé sur les degrés de liberté de base) sur
    les éléments portés par base.
    """
    P_interp = base.interpolate(P)
    return _integrate_P.assemble(base, P=P_interp)


def _construire_bases_reseau(
    mesh: Mesh,
    element: Element,
    reseau: ReseauLames,
    plane: str,
) -> tuple[Basis, Basis]:
    """
    Découpe le maillage en deux sous-domaines ('in_reseau' / 'out_reseau')
    puis construit les bases restreintes à chacun d'eux.

    Les bases restreintes conservent la numérotation GLOBALE des degrés de
    liberté : un champ calculé sur la base complète (ex. un mode propre
    issu de ``solve_eigen_helmholtz``) peut donc être intégré directement
    sur chacune d'elles.

    Paramètres
    ----------
    mesh : maillage du plan de calcul
    element : instance de l'élément fini scikit-fem (ex. ``ElementTriP2()``)
    reseau : géométrie du réseau de lames
    plane : 'xy' ou 'yz'

    Retour
    ------
    (base_in_reseau, base_out_reseau)
    """
    if plane == 'xy':
        predicate = lambda x: is_in_reseau_xy(x, reseau)  # noqa: E731
    elif plane == 'yz':
        predicate = lambda x: is_in_reseau_yz(x, reseau)  # noqa: E731
    else:
        raise ValueError(f"plan inconnu : {plane!r} (attendu 'xy' ou 'yz')")

    new_mesh = mesh.with_subdomains({
        'in_reseau': predicate,
        'out_reseau': lambda x: ~predicate(x),
    })

    # Base complète sur le maillage découpé, puis restriction aux éléments
    # de chaque sous-domaine (même résultat que Basis(new_mesh, element,
    # elements=...), la numérotation globale des ddls étant conservée).
    base = Basis(new_mesh, element)
    base_in_reseau = base.with_elements('in_reseau')
    base_out_reseau = base.with_elements('out_reseau')

    return base_in_reseau, base_out_reseau


def get_energy(mesh: Mesh, element: Element, reseau: ReseauLames, P: np.ndarray, plane: str) -> tuple[float, float]:
    """
    Renvoie l'énergie moyenne comprise au sein du réseau et en dehors.

    Paramètres
    ----------
    mesh : maillage du plan de calcul
    element : instance de l'élément fini scikit-fem (ex. ``ElementTriP2()``)
    reseau : géométrie du réseau de lames
    P : mode propre exprimé sur les degrés de liberté de la base complète
    plane : 'xy' ou 'yz'

    Retour
    ------
    (E_in, E_out) : énergie moyenne du mode dans le réseau et hors du réseau
        (intégrale de P² normalisée par l'aire du sous-domaine considéré)
    """
    base_in_reseau, base_out_reseau = _construire_bases_reseau(mesh, element, reseau, plane)

    # Aires des deux sous-domaines (intégrale de 1)
    ones = np.ones(base_in_reseau.N)
    area_in_reseau = _integrate_field(base_in_reseau, ones)
    area_out_reseau = _integrate_field(base_out_reseau, ones)

    E_in = _integrate_field(base_in_reseau, P**2) / area_in_reseau
    E_out = _integrate_field(base_out_reseau, P**2) / area_out_reseau

    return E_in, E_out


def _sort_power(mesh: Mesh, params: ParamsMEF, reseau: ReseauLames, P: np.ndarray, f: np.ndarray, plane: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Trie les modes et fréquences du plan selon le rapport entre l'énergie
    acoustique comprise dans le réseau de lames et celle hors du réseau.

    Paramètres
    ----------
    mesh : maillage du plan de calcul
    params : paramètres numériques de la MEF (fournit l'élément fini)
    reseau : géométrie du réseau de lames
    P : matrice des modes (une colonne par mode), exprimée sur tous les
        degrés de liberté de la base
    f : vecteur des fréquences propres associées (Hz)
    plane : 'xy' ou 'yz'

    Retour
    ------
    (l_ratio, P_triees, f_triees) : ratios E_in/E_out triés par ordre
        décroissant, modes et fréquences réordonnés en conséquence.
    """
    # Résolution de l'élément fini une seule fois (et non par mode)
    element = getattr(skfem, params.element)
    element = element() if inspect.isclass(element) else element

    # --- Calculs invariants construits UNE SEULE FOIS (hors de la boucle) ---
    # Le découpage du maillage, les bases restreintes et les aires des
    # sous-domaines ne dépendent pas du mode : les recréer à chaque
    # itération était le point coûtant de la version initiale.
    base_in_reseau, base_out_reseau = _construire_bases_reseau(mesh, element, reseau, plane) # type: ignore
    ones = np.ones(base_in_reseau.N)
    area_in_reseau = _integrate_field(base_in_reseau, ones)
    area_out_reseau = _integrate_field(base_out_reseau, ones)

    # Une ligne de P par mode
    P = P.T
    l_ratio = []
    for P_i in P:
        # Énergie moyenne = intégrale de P² normalisée par l'aire
        E_in = _integrate_field(base_in_reseau, P_i**2) / area_in_reseau
        E_out = _integrate_field(base_out_reseau, P_i**2) / area_out_reseau
        l_ratio.append(E_in / E_out)

    # Tri décroissant sur le seul ratio : la clé explicite évite de comparer
    # les tableaux numpy entre eux (erreur) si deux ratios sont égaux.
    l_sorted = sorted(zip(l_ratio, P, f), key=lambda t: t[0], reverse=True)
    l_ratio, P_triees, f_triees = zip(*l_sorted)

    # Remise des modes en colonnes (une colonne par mode)
    return np.array(l_ratio), np.array(P_triees).T, np.array(f_triees)


def sort_power_xy(mesh: Mesh, params: ParamsMEF, reseau: ReseauLames, P: np.ndarray, f: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Tri énergétique des modes du plan XY (cf. ``_sort_power``)."""
    return _sort_power(mesh, params, reseau, P, f, 'xy')


def sort_power_yz(mesh: Mesh, params: ParamsMEF, reseau: ReseauLames, P: np.ndarray, f: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Tri énergétique des modes du plan YZ (cf. ``_sort_power``)."""
    return _sort_power(mesh, params, reseau, P, f, 'yz')
