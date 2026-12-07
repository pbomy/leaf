"""
Orchestration d'un calcul : chargement des paramètres, exécution du solver,
sauvegarde du fichier résultat.

Ce module est le point de passage entre la ligne de commande (``cli.py``)
et les briques ``io`` / ``solvers``. Il est générique : aucun solver
particulier n'est cité ici, tout passe par le contrat ``BaseSolver``
(construction, ``build()`` optionnel, ``run()``).

Le fichier ``params.py`` définit l'intégralité du calcul, y compris les
emplacements des sorties spécifiques des solvers (ex : ``vtu_name`` pour la MEF).
"""

import logging
from pathlib import Path

from src.io.load_params import load_params_class, solver_par_nom
from src.io.save_results import enregistrer_resultats
from src.parker.core.models import Resultats

logger = logging.getLogger(__name__)


def lancer_parker_freq(fichier_params: str | Path, fichier_sortie: str | Path) -> Path:
    """
    Lance un calcul de fréquences de Parker complet à partir d'un fichier ``params.py``.

    Étapes :
    1. chargement et validation des paramètres ;
    2. instanciation du solver correspondant à ``solver_name`` ;
    3. préparation optionnelle (``build()``, ex : maillage gmsh pour la MEF) ;
    4. exécution du calcul (``run()``) ;
    5. sauvegarde des résultats dans ``fichier_sortie`` (format JSON). Les
       sorties spécifiques du solver (ex : fichiers .vtu de la MEF) sont
       écrites aux chemins définis dans le fichier ``params.py`` (``vtu_name``).

    Retourne le chemin du fichier résultat écrit.
    """
    # 1. Chargement des paramètres (géométrie + paramètres numériques)
    solver_name, reseau, parametres = load_params_class(fichier_params)
    reseau.valider()

    # 2. Instanciation du solver demandé
    solver_class = solver_par_nom(solver_name)
    solver = solver_class(reseau, parametres)

    # 3. Préparation optionnelle du calcul (ex : maillage gmsh)
    logger.info("Solver '%s' : préparation du calcul", solver_name)
    solver.build()

    # 4. Exécution du calcul
    logger.info("Solver '%s' : lancement du calcul", solver_name)
    resultats: Resultats = solver.run()

    # 5. Sauvegarde du fichier résultat
    chemin_sortie = enregistrer_resultats(resultats, reseau, parametres, fichier_sortie)

    logger.info("Résultats écrits dans %s", chemin_sortie)

    return chemin_sortie
