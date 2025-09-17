import json
import numpy as np

from core.constrains_mapping import convert_constraints_to_indexed
from core.convex_surrogate import solve_material_mix_convex_surrogate
from core.mass_fraction import build_mass_fraction_matrix
from core.molar_mass import get_molar_mass_vector


def get_reverse_mapping(value_idx: dict) -> dict:
    return {idx: name for name, idx in value_idx.items()}

def get_ordered_values(idx_value: dict) -> list:

    return [value for key, value in sorted(idx_value.items())]


if __name__ == '__main__':

    input_data = json.loads(open("static/input.json", "r").read())

    F, element_idx, material_idx = build_mass_fraction_matrix(input_data['materials'])
    M_m = get_molar_mass_vector(element_idx, input_data['molarMasses'])
    t_m = input_data['totalMass']

    ratio_constraints = convert_constraints_to_indexed(input_data['constraints'], element_idx)

    solution = solve_material_mix_convex_surrogate(F, M_m, t_m, ratio_constraints)

    print(f"Solver status: {solution.message}")
    print(f"Feasible solution found: {solution.success}\n")

    idx_elements = get_reverse_mapping(element_idx)
    idx_materials = get_reverse_mapping(material_idx)

    element_names = get_ordered_values(idx_elements)
    material_names = get_ordered_values(idx_materials)

    if solution.success:
        M = solution.x
        print("Optimal material masses (M):")
        for i, mass in enumerate(M):
            print(f"  Material {idx_materials[i]}: {mass:.4f}")

        print(f"\nTotal Mass: {np.sum(M):.4f}")

        # Verification
        print("\nVerifying constraints:")
        Mix_mass = F * M #mass mixture

        n = np.sum(Mix_mass, axis=1) / M_m #moles number

        print("Mole counts (n):")
        for i, moles in enumerate(n):
            print(f"{idx_elements[i]}: {moles:.4f}")

        print("\nChecking molar ratios:")
        for constr in ratio_constraints:
            num_idx = constr['num_idx']
            den_idx = constr['den_idx']

            # Avoid division by zero if a denominator mole count is near zero
            if abs(n[den_idx]) < 1e-9:
                ratio = float('inf') if n[num_idx] > 0 else 0.0
            else:
                ratio = n[num_idx] / n[den_idx]

            num_name = idx_elements[num_idx]
            den_name = idx_elements[den_idx]

            min_bound = constr['min']
            max_bound = constr['max']

            print(f"  {num_name} / {den_name} = {ratio:.4f} (Bounds: [{min_bound:.2f}, {max_bound:.2f}])")
