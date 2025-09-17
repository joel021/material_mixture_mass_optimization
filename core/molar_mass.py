import numpy as np

def get_molar_mass_vector(compound_idx: dict, molar_masses_dict: dict) -> np.ndarray:
    """
    Creates a vector of molar masses ordered according to the compound_keys list.

    Args:
        compound_keys (list): A list of compound names (e.g., ["SiO2", "Al2O3"]).
        molar_masses_dict (dict): A dictionary mapping compound names to their molar masses.

    Returns:
        np.ndarray: A NumPy array containing the molar masses in the specified order.
    """
    if not compound_idx:
        print("Worning! No compound names provided.")
        return np.array([])

    size = max(compound_idx.values()) + 1
    molar_mass_vector = np.zeros(size)

    for name, idx in compound_idx.items():
        mass = molar_masses_dict.get(name)
        if mass is None:
            print(f"Warning: Molar mass for '{name}' not found. Using 0.0.")
            mass = 0.0
        molar_mass_vector[idx] = mass

    return molar_mass_vector
