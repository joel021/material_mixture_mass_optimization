
import numpy as np
from scipy.optimize import linprog

def solve_material_mix_linear_program(F, MM, T_M, ratio_constraints):

    e, m = F.shape

    if MM.ndim == 1:
        MM_col = MM[:, np.newaxis]
    else:
        MM_col = MM

    B = F / MM_col

    k = len(ratio_constraints)
    A_ratio = np.zeros((2 * k, m))

    for q, constr in enumerate(ratio_constraints):
        i = constr['num_idx']
        j = constr['den_idx']
        d_min = constr['min']
        d_max = constr['max']

        # Lower inequality: d_min * n_j <= n_i  =>  (d_min * B_j - B_i) * M <= 0
        A_ratio[2 * q, :] = d_min * B[j, :] - B[i, :]

        # Upper inequality: n_i <= d_max * n_j  =>  (B_i - d_max * B_j) * M <= 0
        A_ratio[2 * q + 1, :] = B[i, :] - d_max * B[j, :]

    c = np.zeros(m)

    A_ub = A_ratio
    b_ub = np.zeros(2 * k)

    A_eq = np.ones((1, m))
    b_eq = np.array([T_M])

    bounds = [(0, None) for _ in range(m)]

    result = linprog(c,
                     A_ub=A_ub,
                     b_ub=b_ub,
                     A_eq=A_eq,
                     b_eq=b_eq,
                     bounds=bounds,
                     method='highs')

    return result
