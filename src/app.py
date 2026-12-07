"""
Orchestration d'un calcul : chargement des paramètres, exécution du solver,
sauvegarde du fichier résultat.

Ce module est le point de passage entre la ligne de commande (``cli.py``)
et les briques ``io`` / ``solvers``.
"""

import logging
from pathlib import Path

from src.io.load_params import load_params_class, solver_par_nom
from src.io.save_results import enregistrer_resultats
from src.parker.core.models import Resultats
from src.parker.core.base import BaseSolver

logger = logging.getLogger(__name__)


def lancer_parker_freq(fichier_params: str | Path, fichier_sortie: str | Path, dossier_sortie_mef: Path) -> Path:
    """
    Lance un calcul de fréquences de Parker complet à partir d'un fichier ``params.py``.

    Étapes :
    1. chargement et validation des paramètres ;
    2. instanciation du solver correspondant à ``solver_name`` ;
    3. exécution du calcul ;
    4. sauvegarde des résultats dans ``fichier_sortie`` (format JSON). Si le calcul implique une résolution MEF, enregistre les résultats du calcul dans un dossier ``dossier_sortie_mef``

    Retourne le chemin du fichier résultat écrit.
    """
    # 1. Chargement des paramètres (géométrie + paramètres numériques)
    print(BaseSolver.__subclasses__())
    solver_name, reseau, parametres = load_params_class(fichier_params)
    reseau.valider()

    # 2. Instanciation du solver demandé
    solver_class = solver_par_nom(solver_name)
    if 'MEF' in solver_name:
        if not dossier_sortie_mef.is_dir():
            raise KeyError("Le chemin indiqué pour les résultats de la MEF n'est pas un dossier")
        solver = solver_class(reseau, parametres, dossier_sortie_mef)
    else:
        solver = solver_class(reseau, parametres)

    # 3. Exécution du calcul
    if 'MEF' in solver_name:
        logger.info("Solver '%s' : création du maillage", solver_name)
        solver.build_mesh()

        from src.parker.solvers.mef.mesh import mesh_xy_filename
        dossier_mesh = mesh_xy_filename.replace('mesh_xy_temp.msh','')      
        logger.info(f"Maillage enregistré dans le dossier {dossier_mesh}")

        logger.info(f"Solver {solver_name} : résolution du problème aux valeurs propres")
        resultats: Resultats = solver.run()
    else:
        logger.info("Solver '%s' : lancement du calcul", solver_name)
        resultats: Resultats = solver.run()

    # 4. Sauvegarde du fichier résultat
    chemin_sortie = enregistrer_resultats(resultats, reseau, parametres, fichier_sortie)

    logger.info("Résultats écrits dans %s", chemin_sortie)

    return chemin_sortie
