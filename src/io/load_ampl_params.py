"""
Chargement du contexte d'un calcul d'amplification des modes de Parker
à partir des résultats d'un calcul MEF précédent.

Un calcul d'amplification (``solvers_ampl``) a besoin de :
- la géométrie du réseau de lames : elle est relue depuis le fichier .json
  produit par un calcul MEF précédent (clé ``"reseau"``, écrite par
  ``enregistrer_resultats``) — inutile de la ressaisir ;
- les numéros des modes à étudier (``numero_mode_xy`` / ``numero_mode_yz``) :
  ils n'existent pas dans le .json, ils sont donc lus depuis un fichier
  ``params.py`` utilisateur. Ce fichier peut aussi surcharger les chemins
  des fichiers .vtu (``vtu_MEF_XY`` / ``vtu_MEF_YZ``) ; à défaut, les chemins
  enregistrés dans les métadonnées du .json sont utilisés.
"""

import json
from dataclasses import fields
from pathlib import Path

from src.io.load_params import ParamsError, _charger_module, _variables_utilisateur
from src.parker.core.models import ReseauLames
from src.parker.solvers_ampl.params import ParamsParkerAmpl


def charger_ampl(
    fichier_json: str | Path,
    fichier_params: str | Path,
) -> tuple[ReseauLames, ParamsParkerAmpl]:
    """
    Construit les instances nécessaires à un calcul d'amplification à partir
    d'un résultat MEF (.json) et d'un fichier ``params.py``.

    Paramètres
    ----------
    fichier_json : fichier .json produit par un calcul MEF précédent
        (sortie de ``enregistrer_resultats``). Il fournit les dimensions
        du réseau de lames et, s'ils y figurent, les chemins des .vtu.
    fichier_params : fichier ``params.py`` utilisateur. Il fournit les
        variables reconnues par ``ParamsParkerAmpl``, en particulier
        ``numero_mode_xy`` et ``numero_mode_yz`` (absentes du .json), et
        optionnellement ``vtu_MEF_XY`` / ``vtu_MEF_YZ``.

    Retour
    ------
    (reseau, params) : instance de ``ReseauLames`` (dimensions relues du
        .json) et instance de ``ParamsParkerAmpl``.

    Erreurs
    -------
    ParamsError si le .json est illisible ou ne contient pas de réseau ;
    KeyError (par ``ParamsParkerAmpl``) si l'un des fichiers .vtu
    référencés n'existe pas.
    """
    # --- 1. Lecture du fichier .json ---
    fichier_json = Path(fichier_json)
    if not fichier_json.is_file():
        raise ParamsError(f"Fichier de résultats introuvable : {fichier_json}")
    try:
        contenu = json.loads(fichier_json.read_text(encoding="utf-8"))
    except json.JSONDecodeError as e:
        raise ParamsError(f"Fichier .json illisible : {fichier_json}") from e

    if "reseau" not in contenu:
        raise ParamsError(
            f"Le fichier {fichier_json} ne contient pas de réseau de lames "
            "(clé ``reseau`` absente) : ce n'est pas un résultat de calcul ?"
        )

    # Dimensions du réseau : seuls les champs déclarés par ReseauLames
    # sont repris (le .json peut contenir des clés supplémentaires).
    noms_champs_reseau = {f.name for f in fields(ReseauLames)}
    reseau = ReseauLames(**{k: v for k, v in contenu["reseau"].items() if k in noms_champs_reseau})
    reseau.valider()

    # --- 2. Lecture du fichier params.py ---
    module = _charger_module(Path(fichier_params).resolve())
    variables = _variables_utilisateur(module)

    # --- 3. Construction de ParamsParkerAmpl ---
    # Les variables du fichier params.py correspondant aux champs de la
    # dataclass sont passées au constructeur (et non assignées après coup),
    # afin que la validation de ``__post_init__`` (existence des .vtu)
    # porte sur les valeurs finales.
    noms_champs_ampl = {f.name for f in fields(ParamsParkerAmpl)}
    kwargs = {k: v for k, v in variables.items() if k in noms_champs_ampl}

    # Chemins des .vtu : si le fichier params.py ne les renseigne pas, on
    # réutilise ceux enregistrés dans les métadonnées du calcul MEF.
    metadonnees = contenu.get("resultats", {}).get("metadonnees", {})
    if "vtu_MEF_XY" not in kwargs and "Fichier vtu XY" in metadonnees:
        kwargs["vtu_MEF_XY"] = metadonnees["Fichier vtu XY"]
    if "vtu_MEF_YZ" not in kwargs and "Fichier vtu YZ" in metadonnees:
        kwargs["vtu_MEF_YZ"] = metadonnees["Fichier vtu YZ"]

    params = ParamsParkerAmpl(**kwargs)

    return reseau, params
