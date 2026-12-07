"""
Contient les fonctions pour sauvegarder les résultats des vecteurs propres d'une MEF en fichier .vtu téléchargeable par Paraview
"""

import skfem

def save_vtu(fields:dict, mesh:skfem.Mesh, filename:str) -> None:
    """
    Permet d'enregistrer les champs fields (dictionnaire sous la forme de {nom : array_field}) sur un maillage mesh sous le nome filename
    """
    # Note pour l'IA : ajouter une première étape de test qui vérifie que les valeurs du dictionnaire fields sont bien compatible avec le maillage mesh
    mesh.save(filename, fields)