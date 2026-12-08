"""
Paramètres numériques du solver aux éléments finis.

Ces paramètres complètent les dimensions du réseau (``ReseauLames``) : ils ne
dépendent que de la méthode numérique, pas de la géométrie.
"""

import inspect
from dataclasses import dataclass

import skfem


@dataclass
class ParamsMEF:
    """
    Paramètres numériques pour la résolution des fréquences de Parker
    avec la méthode aux éléments finis
    """
    taille_maille_min: float = 0        # Taille minimale des mailles au centre du domaine (m). Si vaut zéro, la taille sera calculée automatiquement
    taille_maille_max: float = 0        # Taille maximale des mailles à l'extérieur du domaine (m). Si vaut zéro, la taille sera calculée automatiquement
    rayon_xy: float = 0                 # Rayon du domaine circulaire XY (m). Si vaut zéro, le rayon sera calculé automatiquement
    rayon: float = 0                    # Rayon du domaine circulaire YZ (m). Si vaut zéro, le rayon sera calculé automatiquement
    element: str = 'ElementTriP2'       # Nom de la classe scikit-fem de l'élément utilisé pour les éléments de la MEF
    n_valeurs_propres: int = 500        # Nombre de modes propres à calculer
    n_save_modes: int = 10              # Nombre de modes à sauvegarder (doit être <= n_valeurs_propres)
    vtu_dir: str = 'resultats_mef/' # Dossier d'enregistrement des fichiers .vtu des modes propres (dossiers parents créés au besoin ; chemin relatif au répertoire de lancement)

    def __post_init__(self) -> None:
        # --- Cohérence des dimensions du maillage ---
        if self.taille_maille_min < 0 or self.taille_maille_max < 0:
            raise ValueError("Les tailles de mailles ne peuvent être négatives")
        if self.taille_maille_max != 0 and self.taille_maille_min != 0 \
                and self.taille_maille_max < self.taille_maille_min:
            raise ValueError("La taille de maille maximale doit être supérieure à la minimale")
        if self.rayon < 0 or self.rayon_xy < 0:
            raise ValueError("Le rayon du domaine ne peut être négatif")

        # --- Cohérence du nombre de modes ---
        if self.n_valeurs_propres < 0:
            raise ValueError("Le nombre de valeurs propres ne peut être négatif")
        if self.n_save_modes < 0:
            raise ValueError("Le nombre de modes à sauvegarder ne peut être négatif")
        if self.n_save_modes > self.n_valeurs_propres:
            raise ValueError("Le nombre de modes à sauvegarder doit être inférieur ou égal "
                             "au nombre de valeurs propres calculées")

        # --- Validité de l'élément fini scikit-fem ---
        obj = getattr(skfem, self.element, None)
        if not (inspect.isclass(obj) and issubclass(obj, skfem.Element)):
            l_elements = [
                name for name, obj in inspect.getmembers(skfem, inspect.isclass)
                if issubclass(obj, skfem.Element) and obj is not skfem.Element
            ]
            raise KeyError(
                f"``{self.element}`` n'est pas un élément valide. Choisir entre les éléments "
                "suivants : " + ", ".join(l_elements)
            )
