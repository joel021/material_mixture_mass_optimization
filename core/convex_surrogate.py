import cvxpy as cp
import numpy as np


class Result:

    def __init__(self, message: str, success: bool, x, objective):
        self.message = message
        self.success = success
        self.x = x
        self.objective = objective


def solve_material_mix_convex_surrogate(F, MM, T_M, ratio_constraints, weights=None, rel_epsilon: float = 0.01):
    """
    Solve material mix problem with objective:
    keep mole ratios as close as possible to the midpoints of their ranges.
    """

    e, m = F.shape

    # Make sure MM is column vector
    MM_col = MM[:, np.newaxis] if MM.ndim == 1 else MM

    # B maps material masses -> moles of each element
    B = F / MM_col

    # Decision variables: material masses
    M = cp.Variable(m, nonneg=True)

    constraints = [cp.sum(M) == T_M]

    # Inequality constraints for ratio bounds
    for constr in ratio_constraints:
        i = constr['num_idx']
        j = constr['den_idx']
        d_min = constr['min']
        d_max = constr['max']

        #tolerance to exclude border solutions
        epsilon_i = rel_epsilon * max(abs(B[i, :] @ np.ones(m)), 1.0)
        epsilon_j = rel_epsilon * max(abs(B[i, :] @ np.ones(m)), 1.0)

        # d_min * n_j <= n_i + tolerance
        constraints.append((d_min * B[j, :] - B[i, :]) @ M <= -epsilon_i)

        # n_i <= d_max * n_j + tolerance
        constraints.append((B[i, :] - d_max * B[j, :]) @ M <= -epsilon_j)

    # Objective: keep n_i close to d_mid * n_j
    obj_terms = []
    if weights is None:
        weights = [1.0] * len(ratio_constraints)

    for w, constr in zip(weights, ratio_constraints):
        i = constr['num_idx']
        j = constr['den_idx']
        d_mid = 0.5 * (constr['min'] + constr['max'])
        deviation = (B[i, :] @ M) - d_mid * (B[j, :] @ M)
        obj_terms.append(w * cp.square(deviation))

    objective = cp.Minimize(cp.sum(obj_terms))

    # Solve the QP
    prob = cp.Problem(objective, constraints)
    prob.solve(solver=cp.OSQP)  # OSQP handles QPs well

    return Result(**{
        "success": prob.status in ["optimal", "optimal_inaccurate"],
        "message": prob.status,
        "x": None if M.value is None else np.array(M.value).flatten(),
        "objective": prob.value
    })
