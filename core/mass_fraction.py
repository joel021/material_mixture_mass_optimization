import numpy as np
import json


def build_mass_fraction_matrix(materials: list[dict]):
    """
    Builds a mass fraction matrix (F) from a list of material compositions.

    Args:
        materials (list[dict]): A list of dictionaries, where each dictionary
                                represents a material and its composition.

    Returns:
        tuple: A tuple containing:
            - np.ndarray: The mass fraction matrix F (compounds x materials).
            - dict: A mapping of compound names to row indices.
            - dict: A mapping of material names to column indices.
    """
    all_compounds_set = set()
    material_names_list = []
    for material in materials:
        material_names_list.append(material['name'])
        for compound_dict in material['composition']:
            all_compounds_set.add(list(compound_dict.keys())[0])

    compound_names = sorted(list(all_compounds_set))
    material_names = sorted(material_names_list)

    material_idx = {name: i for i, name in enumerate(material_names)}
    compound_idx = {name: i for i, name in enumerate(compound_names)}

    F = np.zeros((len(compound_names), len(material_names)))

    for material in materials:
        # Get the correct column index from the sorted material map
        material_name = material['name']
        col_idx = material_idx[material_name]

        loi = material.get("LOI", 0.0)
        multiplier = 1.0 - loi
        composition_map = {k: v for d in material['composition'] for k, v in d.items()}

        for compound, row_idx in compound_idx.items():
            mass_fraction = composition_map.get(compound, 0.0)
            F[row_idx, col_idx] = mass_fraction * multiplier

    return F, compound_idx, material_idx

if __name__ == '__main__':

    json_data_string = """
    {
      "materials": [
        {
          "name": "CAT",
          "LOI": 0.12,
          "composition": [
            {"SiO2": 0.4409}, {"CaO": 0.1786}, {"Al2O3": 0.1444},
            {"MgO": 0.0237}, {"Na2O": 0.029}, {"SO3": 0.0261},
            {"P2O5": 0.012}, {"K2O": 0.041}, {"TiO2": 0.0089},
            {"MnO": 0.0008}, {"Fe2O3": 0.0695}, {"SrO": 0.0008},
            {"Cl": 0.0312}
          ]
        },
        {
          "name": "DOG",
          "LOI": 0.08,
          "composition": [
            {"SiO2": 0.65}, {"CaO": 0.05}, {"Al2O3": 0.15},
            {"MgO": 0.01}, {"Na2O": 0.01}, {"Fe2O3": 0.08}
          ]
        },
        {
          "name": "RAT",
          "LOI": 0.10,
          "composition": [
            {"CaO": 0.55}, {"P2O5": 0.30}, {"SO3": 0.05},
            {"Cl": 0.01}
          ]
        }
      ]
    }
    """

    # Load the string into a Python dictionary
    material_data = json.loads(json_data_string)

    # Build the matrix using the function
    F_matrix, rows, cols = build_mass_fraction_matrix(material_data)

    # --- Print the Results ---
    print("Successfully built the mass fraction matrix F.\n")

    print("Columns (Materials):")
    print(cols)
    print("\nRows (Compounds):")
    print(rows)

    print("\nResulting Matrix F:")
    # Using np.round to make the output cleaner
    print(np.round(F_matrix, 4))
