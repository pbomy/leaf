"""
Socle commun à tous les solvers : définition du contrat ``BaseSolver``.

Règle d'architecture : ce module ne dépend que de ``core.models``.
"""

import logging
from abc import ABC, abstractmethod
from pathlib import Path

from src.parker.core.models import ReseauLames, Resultats

logger = logging.getLogger(__name__)


class BaseSolver(ABC):
    """
    Contrat commun pour tous les solvers.

    Tout solver doit :
    - définir ``SOLVER_NAME`` (nom déclaré dans le fichier ``params.py``) ;
    - définir ``param_num`` (classe des paramètres numériques attendus, dont
      les champs sont remplis depuis le fichier ``params.py``) ;
    - implémenter ``run()`` qui retourne un objet ``Resultats``.

    Le cycle de vie d'un calcul est le suivant :

    1. ``__init__``      : stockage du réseau et des paramètres ;
    2. ``build()``       : préparation optionnelle (maillage, pré-calculs...) ;
    3. ``run()``         : calcul proprement dit, retourne un ``Resultats``.
    """

    # Nom du solver tel qu'il doit être renseigné dans ``solver_name``
    SOLVER_NAME = "base"

    # Sert uniquement de documentation : les sous-classes redéclarent ces
    # attributs avec leurs propres types de paramètres.
    reseau: type = ReseauLames
    param_num: type = object

    def __init__(
        self,
        reseau: ReseauLames,
        params,
        logger: logging.Logger | None = None,
        dossier_sortie: str | Path | None = None,
    ) -> None:
        """
        Paramètres
        ----------
        reseau : dimensions du réseau de lames
        params : paramètres numériques propres au solver
        logger : logger optionnel (un logger par défaut est créé sinon)
        dossier_sortie : dossier optionnel où le solver écrit ses fichiers
            de sortie spécifiques (ex : .vtu pour la MEF). Ignoré si None.
        """
        self.reseau = reseau  # type: ignore
        self.params = params
        self.logger = logger or logging.getLogger(__name__)
        self.dossier_sortie = Path(dossier_sortie) if dossier_sortie is not None else None

    def build(self) -> None:
        """
        Étape de préparation optionnelle, appelée avant ``run()``.

        Par défaut ne fait rien : les solvers qui ont besoin d'un
        pré-traitement (ex : création du maillage gmsh pour la MEF)
        redéfinissent cette méthode.
        """

    @abstractmethod
    def run(self) -> Resultats:
        """Lance le calcul et retourne les résultats."""
        raise NotImplementedError
