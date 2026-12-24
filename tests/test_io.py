"""
Tests du chargement des paramètres (``src/io/load_params.py``).
"""

import json

import meshio
import numpy as np
import pytest
from pathlib import Path

from src.io.load_ampl_params import charger_ampl
from src.io.load_params import ParamsError, load_params_class, solver_par_nom
from src.io.save_results import enregistrer_resultats
from src.parker.core.models import ReseauLames, Resultats
from src.parker.solvers_ampl.params import ParamsParkerAmpl
from src.parker.solvers_freq.koch.params import ParamsKoch
from src.parker.solvers_freq.koch.solvers import SolverKoch2D
from src.parker.solvers_freq.mef.params import ParamsMEF

FICHIER_PARAMS = Path(__file__).parent / "params.py"


def test_charge_params_complet():
    """Le fichier de paramètres remplit correctement les trois objets."""
    solver_name, reseau, params = load_params_class(FICHIER_PARAMS)

    assert solver_name == "Koch 2D"
    assert isinstance(reseau, ReseauLames)
    assert isinstance(params, ParamsKoch)

    assert reseau.b == 6e-2
    assert reseau.d == 2e-3
    assert reseau.s == 6e-2
    assert reseau.chi == 0.0

    assert params.M == 0.3
    assert params.N_discret_x == 60


def test_solver_inconnu():
    """Un nom de solver inexistant est rejeté avec la liste des noms valides."""
    with pytest.raises(ValueError, match="Koch 2D"):
        solver_par_nom("solver fantome")


def test_fichier_introuvable():
    """Un chemin invalide lève une ParamsError."""
    with pytest.raises(ParamsError):
        load_params_class(Path("n/existe/pas/params.py"))


def test_solver_retrouve_par_nom():
    """La classe SolverKoch2D est bien enregistrée et retrouvable par son nom."""
    assert solver_par_nom("Koch 2D") is SolverKoch2D


# --- Chargement du contexte d'un calcul d'amplification (charger_ampl) ---

def _ecrire_vtu(chemin: Path) -> None:
    """Écrit un .vtu minimal (1 triangle) pour les tests."""
    points = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    cells = [("triangle", np.array([[0, 1, 2]]))]
    meshio.write(chemin, meshio.Mesh(points, cells))


@pytest.fixture
def resultat_mef_json(tmp_path):
    """Produit un .json de résultat MEF (via enregistrer_resultats) + les .vtu."""
    vtu_xy = tmp_path / "resultat_MEF3D_xy.vtu"
    vtu_yz = tmp_path / "resultat_MEF3D_yz.vtu"
    _ecrire_vtu(vtu_xy)
    _ecrire_vtu(vtu_yz)

    reseau = ReseauLames(d=2e-3, b=6e-2, L=0.5, N=5, s=3e-2, chi=0.0)
    resultats = Resultats(solver_name="MEF 3D")
    resultats.metadata["Fichier vtu XY"] = str(vtu_xy)
    resultats.metadata["Fichier vtu YZ"] = str(vtu_yz)

    chemin_json = enregistrer_resultats(resultats, reseau, ParamsMEF(), tmp_path / "resultats.json")
    return chemin_json, reseau, vtu_xy, vtu_yz


def test_charger_ampl(resultat_mef_json, tmp_path):
    """Le .json fournit le réseau, le params.py fournit les numéros de modes."""
    chemin_json, reseau_attendu, vtu_xy, vtu_yz = resultat_mef_json

    fichier_params = tmp_path / "params_ampl.py"
    fichier_params.write_text(
        "numero_mode_xy = 2\nnumero_mode_yz = 3\n", encoding="utf-8"
    )

    reseau, params = charger_ampl(chemin_json, fichier_params)

    # Réseau reconstruit depuis le .json (pas depuis params.py)
    assert isinstance(reseau, ReseauLames)
    assert reseau == reseau_attendu

    # ParamsParkerAmpl : numéros de modes depuis params.py,
    # chemins .vtu repris des métadonnées du .json
    assert isinstance(params, ParamsParkerAmpl)
    assert params.numero_mode_xy == 2
    assert params.numero_mode_yz == 3
    assert Path(params.vtu_MEF_XY) == vtu_xy
    assert Path(params.vtu_MEF_YZ) == vtu_yz


def test_charger_ampl_surcharge_vtu(resultat_mef_json, tmp_path):
    """Les chemins .vtu renseignés dans params.py ont priorité sur le .json."""
    chemin_json, *_ = resultat_mef_json

    vtu_bis = tmp_path / "autre_xy.vtu"
    _ecrire_vtu(vtu_bis)
    vtu_yz = tmp_path / "resultat_MEF3D_yz.vtu"  # (créé par la fixture)

    fichier_params = tmp_path / "params_ampl.py"
    fichier_params.write_text(
        f"numero_mode_xy = 1\nnumero_mode_yz = 1\n"
        f"vtu_MEF_XY = r'{vtu_bis}'\n",
        encoding="utf-8",
    )

    _, params = charger_ampl(chemin_json, fichier_params)

    assert Path(params.vtu_MEF_XY) == vtu_bis          # surchargé par params.py
    assert Path(params.vtu_MEF_YZ) == vtu_yz           # sinon repris du .json


def test_charger_ampl_json_sans_reseau(tmp_path):
    """Un .json sans clé ``reseau`` est rejeté avec une ParamsError."""
    json_path = tmp_path / "faux_resultat.json"
    json_path.write_text(json.dumps({"solver": "inconnu"}), encoding="utf-8")

    fichier_params = tmp_path / "params_ampl.py"
    fichier_params.write_text("numero_mode_xy = 1\n", encoding="utf-8")

    with pytest.raises(ParamsError, match="reseau"):
        charger_ampl(json_path, fichier_params)


def test_charger_ampl_vtu_absent(resultat_mef_json, tmp_path):
    """Si les .vtu référencés n'existent pas, ParamsParkerAmpl lève KeyError."""
    chemin_json, *_ = resultat_mef_json

    # On réécrit le .json avec des chemins de .vtu inexistants
    contenu = json.loads(chemin_json.read_text(encoding="utf-8"))
    contenu["resultats"]["metadonnees"]["Fichier vtu XY"] = "n/existe/pas.vtu"
    contenu["resultats"]["metadonnees"]["Fichier vtu YZ"] = "n/existe/pas.vtu"
    chemin_json.write_text(json.dumps(contenu), encoding="utf-8")

    fichier_params = tmp_path / "params_ampl.py"
    fichier_params.write_text("numero_mode_xy = 1\n", encoding="utf-8")

    with pytest.raises(KeyError, match="vtu"):
        charger_ampl(chemin_json, fichier_params)
