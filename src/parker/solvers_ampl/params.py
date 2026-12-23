"""
Paramètres numériques pour le calcul de l'amplitude des modes de Parker
"""

from dataclasses import dataclass
from pathlib import Path
import skfem
import inspect

@dataclass
class ParamsParkerAmpl:
    """
    Paramètres numériques pour le calcul de l'amplitude du mode de Parker
    """
    vtu_MEF_XY: str = 'resultats_mef/resultat_MEF3D_xy.vtu'     # VTU contenant le résultat MEF dans le plan XY
    vtu_MEF_YZ: str = 'resultats_mef/resultat_MEF3D_yz.vtu'     # VTU contenant le résultat MEF dans le plan YZ
    numero_mode_xy: int = 1                                     # Numéro du mode beta dans le .vtu du plan XY
    numero_mode_yz: int = 1                                     # Numéro du mode beta dans le .vtu du plan YZ
    element: str = 'ElementTriP2'                               # Nom de la classe scikit-fem de l'élément utilisé pour les éléments de la MEF

    def __post_init__(self) -> None:
        # --- Existence des fichiers .vtu ---
        if not(Path(self.vtu_MEF_XY).is_file()):
            raise KeyError("L'adresse renseignée pour le fichier vtu XY n'existe pas")
        if not(Path(self.vtu_MEF_YZ).is_file()):
            raise KeyError("L'adresse renseignée pour le fichier vtu YZ n'existe pas")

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
