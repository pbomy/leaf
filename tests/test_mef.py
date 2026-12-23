"""
Tests du solver MEF 2D : paramètres, résolution de Helmholtz, sauvegarde .vtu.

Le chaînage complet (maillage gmsh -> calcul) nécessite l'exécutable gmsh :
le test correspondant est ignoré si gmsh n'est pas installé.
"""

import shutil
import subprocess

import numpy as np
import pytest
import skfem

from src.parker.solvers_freq.mef.mef_utils import solve_eigen_helmholtz
from src.parker.solvers_freq.mef.params import ParamsMEF
from src.parker.solvers_freq.mef.save import save_vtu
from src.parker.solvers_freq.mef.solvers import SolverMEF2D  # noqa: F401  (enregistre le solver)


@pytest.fixture
def petit_maillage():
    """Petit maillage triangulaire régulier du carré unité (sans besoin de gmsh)."""
    return skfem.MeshTri().refined(4)


def test_params_element_invalide():
    """Un nom d'élément scikit-fem inexistant est rejeté."""
    with pytest.raises(KeyError):
        ParamsMEF(element="ElementTriP9")


def test_params_modes_incoherents():
    """Le nombre de modes sauvegardés ne peut dépasser le nombre calculé."""
    with pytest.raises(ValueError):
        ParamsMEF(n_valeurs_propres=5, n_save_modes=10)


def test_params_tailles_incoherentes():
    """La taille de maille maximale doit dépasser la minimale."""
    with pytest.raises(ValueError):
        ParamsMEF(taille_maille_min=0.1, taille_maille_max=0.05)


def test_solve_eigen_helmholtz(petit_maillage):
    """La résolution retourne des fréquences, des modes et la base utilisée."""
    params = ParamsMEF(n_valeurs_propres=4, n_save_modes=2)

    f, P, base = solve_eigen_helmholtz(petit_maillage, params)

    assert f.size == 4
    assert np.all(np.isfinite(f))
    assert np.all(f >= 0)

    # Les modes sont exprimés sur tous les degrés de liberté de la base
    assert P.shape[0] == base.N
    assert P.shape[1] == 4

    # Modes unitaires : max(|P_i|) = 1 colonne par colonne
    assert np.allclose(np.max(np.abs(P), axis=0), 1.0)


def test_save_vtu_refuse_champ_incompatible(petit_maillage, tmp_path):
    """Un champ dont la longueur ne correspond pas aux sommets est rejeté."""
    champ_invalide = {"u": np.zeros(3)}
    with pytest.raises(ValueError, match="compatible avec le maillage"):
        save_vtu(champ_invalide, petit_maillage, tmp_path / "out.vtu")


def test_save_vtu_ecrit_le_fichier(petit_maillage, tmp_path):
    """Un champ compatible est sauvegardé dans un fichier .vtu existant."""
    champ = {"u": np.zeros(petit_maillage.nvertices)}
    sortie = tmp_path / "out.vtu"

    save_vtu(champ, petit_maillage, sortie)

    assert sortie.is_file()


def _gmsh_fonctionne() -> bool:
    """Vrai si l'exécutable gmsh est présent ET exécutable."""
    chemin = shutil.which("gmsh")
    if chemin is None:
        return False
    try:
        subprocess.run([chemin, "--version"], check=True, capture_output=True)
    except (OSError, subprocess.CalledProcessError):
        return False
    return True


def test_solver_mef2d_complet(tmp_path):
    """Chaînage complet : params -> maillage gmsh -> calcul -> .vtu + JSON.

    Le .vtu est écrit dans le dossier ``vtu_dir`` du fichier params.py.
    Nécessite un gmsh fonctionnel ; test ignoré sinon.
    """
    if not _gmsh_fonctionne():
        pytest.skip("gmsh n'est pas disponible ou non exécutable")

    from src.app import lancer_parker_freq

    vtu_dir = tmp_path / "resultats_mef"
    vtu = vtu_dir / "resultat_MEF2D.vtu"  # nom fixé par SolverMEF2D
    params = {
        "solver_name": "MEF 2D",
        "d": 2e-3, "b": 6e-2, "L": 50e-2, "N": 3, "s": 6e-2, "chi": 0.0,
        "rayon": 0.15,
        "taille_maille_min": 0.02, "taille_maille_max": 0.05,
        "n_valeurs_propres": 4, "n_save_modes": 2,
        "vtu_dir": str(vtu_dir),
    }

    fichier_params = tmp_path / "params.py"
    lignes = "\n".join(f"{k} = {v!r}" for k, v in params.items())
    fichier_params.write_text(lignes, encoding="utf-8")

    sortie = tmp_path / "resultats.json"

    chemin = lancer_parker_freq(fichier_params, sortie)

    assert chemin == sortie
    assert sortie.is_file()
    assert vtu.is_file()

    import json

    contenu = json.loads(sortie.read_text(encoding="utf-8"))
    assert contenu["solver"] == "MEF 2D"
    assert contenu["resultats"]["valeurs"]["Mode_0"] >= 0
