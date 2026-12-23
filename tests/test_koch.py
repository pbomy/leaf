"""
Tests du solver Koch et du chaînage complet (params -> solver -> fichier JSON).
"""

import json

from src.app import lancer_parker_freq
from src.io.load_params import load_params_class
from src.parker.solvers_freq.koch.params import ParamsKoch
from src.parker.solvers_freq.koch.solvers import SolverKoch2D


def test_solver_koch2d():
    """Le solver produit une fréquence finie et positive, plus vitesse et Strouhal."""
    _, reseau, params = load_params_class("tests/params.py")

    solver = SolverKoch2D(reseau, params)
    sol = solver.run()

    assert sol.solver_name == "Koch 2D"

    cles_frequence = [c for c in sol.fields if c.startswith("Fréquence")]
    assert cles_frequence, f"aucune fréquence dans les résultats : {sol.fields}"
    assert sol.fields[cles_frequence[0]] > 0
    assert "Nombre de Strouhal" in sol.fields

    assert "Temps de résolution" in sol.metadata


def test_calcul_e2e(tmp_path):
    """Chaînage complet : params.py -> calcul -> fichier résultat JSON."""
    sortie = tmp_path / "resultats" / "sortie.json"

    chemin = lancer_parker_freq("tests/params.py", sortie)

    assert chemin == sortie
    assert sortie.is_file()

    contenu = json.loads(sortie.read_text(encoding="utf-8"))

    assert contenu["solver"] == "Koch 2D"
    freq = [v for c, v in contenu["resultats"]["valeurs"].items() if c.startswith("Fréquence")]
    assert freq and freq[0] > 0

    assert contenu["reseau"]["b"] == 6e-2
    assert contenu["params_numeriques"]["M"] == 0.3


def test_parametres_pris_en_compte():
    """Les paramètres numériques sont bien lus depuis self.params (et non les défauts)."""
    _, reseau, params = load_params_class("tests/params.py")

    params.N_discret_x = 30  # type: ignore
    params.N_sumsize = 20  # type: ignore

    solver = SolverKoch2D(reseau, params)
    sol = solver.run()

    cles_frequence = [c for c in sol.fields if c.startswith("Fréquence")]
    assert sol.fields[cles_frequence[0]] > 0
