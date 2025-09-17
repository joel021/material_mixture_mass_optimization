

def convert_constraints_to_indexed(constraints_by_name: dict, element_idx: dict) -> list[dict]:
    """
    Converts a list of ratio constraints from using names to using indices.

    Args:
        constraints_by_name (list): A list of dictionaries, where each dict
                                    defines a constraint using compound names.
        compound_names (list): A sorted list of all unique compound names.

    Returns:
        list: A list of dictionaries in the format required by the solver,
              using indices instead of names.
    """

    indexed_constraints = []
    for constr in constraints_by_name:
        num_name = constr.get("a")
        den_name = constr.get("b")

        num_idx = element_idx.get(num_name)
        den_idx = element_idx.get(den_name)

        if num_idx is None:
            print(f"Warning: {num_name} is not in {list(element_idx.values())}")

        if den_idx is None:
            print(f"Warning: {den_name} is not in {list(element_idx.values())}")

        indexed_constraints.append({
            'num_idx': num_idx,
            'den_idx': den_idx,
            'min': constr.get("min_ratio", 0.0),
            'max': constr.get("max_ratio", float('inf'))
        })

    return indexed_constraints
