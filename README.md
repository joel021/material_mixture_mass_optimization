# Introduction

In materials engineering, the design of mixtures composed of multiple base materials requires precise control of their resulting chemical composition. Each material is characterized by a specific elemental distribution, and when combined, their relative proportions determine the overall mole balance of the mixture. Ensuring that the resulting composition satisfies prescribed stoichiometric relations is a critical step for achieving target structural and functional properties.

The formulation of the mixture problem involves determining the masses of candidate materials such that the global mole ratios between selected chemical elements fall strictly within predefined bounds. The solution must exclude boundary configurations, guaranteeing that only strictly interior compositions are admissible. This leads to a constrained optimization problem where feasible solutions are nontrivial due to the simultaneous interaction of multiple materials, elements, and ratio constraints.

The problem is expressed as a system of linear inequalities linking material masses to elemental mole counts, supplemented by a mass conservation constraint. Strict inequality requirements are enforced through the introduction of a tolerance margin, ensuring feasibility strictly within the admissible domain. A convex quadratic objective is then employed to favor solutions whose mole ratios lie close to the midpoints of their admissible intervals, thus yielding a unique and well-conditioned solution.

# 1. Problem formulation with linear program solution

# Notation

* $m$ = number of materials (indexed $t=1,\dots,m$). Material names A,B,C,... correspond to $t=1,2,3,\dots$.
  Unknowns: $M_t \ge 0$ for $t=1,\dots,m$.
* $e$ = number of chemical elements (indexed $r=1,\dots,e$). Elements Cl, Si, … correspond to $r=1,2,\dots$.
* $f_{r,t}$ = fraction (mass fraction, e.g. 0.9 for 90%) of element $r$ *in material* $t$. (Matrix $F\in\mathbb{R}^{e\times m}$.)
* $MM_r$ = molar mass of element $r$.
* Define the coefficient matrix

  $$
  B_{r,t} := \frac{f_{r,t}}{MM_r}\qquad\text{for } r=1\ldots e,\; t=1\ldots m.
  $$

  (So $B$ is $e\times m$.)
* Mole counts vector $n\in\mathbb{R}^e$ is

  $$
  n_r = \sum_{t=1}^m B_{r,t}\,M_t,\qquad\text{or compactly } n = B\,M.
  $$
* Total mass constraint:

  $$
  \sum_{t=1}^m M_t = T_M.
  $$
* You are given $k$ ratio constraints. For the $q$-th constraint let it relate elements $i(q),j(q)$ with bounds $d_{q}^{\min}, d_{q}^{\max}$. The intended constraint is

  $$
  d_{q}^{\min} < \frac{n_{i(q)}}{n_{j(q)}} < d_{q}^{\max}.
  $$

# Linear inequalities

Assume $n_{j(q)}>0$ (if not, treat separately or impose a small lower bound). Multiply both sides by $n_{j(q)}$ to remove division and obtain two linear inequalities:

$$
d_{q}^{\min}\, n_{j(q)} < n_{i(q)} < d_{q}^{\max}\, n_{j(q)}.
$$

Substitute $n=B M$. For each ratio constraint $q$ this yields the two linear constraints on $M$:

**Lower inequality (per $q$)**

$$
\bigl(d_{q}^{\min}\, B_{j(q),:} - B_{i(q),:}\bigr)\,M \;<\; 0.
$$

**Upper inequality (per $q$)**

$$
\bigl(B_{i(q),:} - d_{q}^{\max}\, B_{j(q),:}\bigr)\,M \;<\; 0.
$$

Here $B_{r,:}$ denotes the $r$-th row of $B$ (a $1\times m$ row vector), and each expression is a row-vector times $M$.

# Full matrix linear system

Collecting everything, the feasibility problem is:

Find $M\in\mathbb{R}^m$ such that

$$
\begin{cases}
\mathbf{1}^\top M = T_M &\text{(total mass equality)}\\[4pt]
A_{\text{ratio}}\,M < 0 &\text{(all ratio inequalities stacked as rows)}\\[4pt]
M \ge 0 &\text{(componentwise).}
\end{cases}
$$

Where $A_{\text{ratio}}$ is a matrix with $2k$ rows (two rows per ratio) and $m$ columns, each row given by one of the row-vectors above:

$$
A_{\text{ratio}} = 
\begin{bmatrix}
d_{1}^{\min}\,B_{j(1),:} - B_{i(1),:}\\[2pt]
B_{i(1),:} - d_{1}^{\max}\,B_{j(1),:}\\[4pt]
\vdots\\[4pt]
d_{k}^{\min}\,B_{j(k),:} - B_{i(k),:}\\[2pt]
B_{i(k),:} - d_{k}^{\max}\,B_{j(k),:}
\end{bmatrix}.
$$

So the explicit linear program / feasibility check is:

* Variables: $M\in\mathbb{R}^m$.

# Edge cases & practical notes

* If any denominator element $n_{j(q)}$ could be zero physically, you must handle that separately (e.g. forbid zero by $n_{j(q)}\ge\varepsilon>0$ or treat that ratio constraint as inapplicable when the denominator is zero).
* Strict inequalities $<$ should be treated numerically as $ \le d_{\min}+\delta$ or $\ge d_{\max}-\delta$.
* If you need a single solution among many feasible ones, add an objective (linear objective keeps it an LP). If masses must be integer/quantized → MILP.
* If the collection of linear constraints is infeasible, introduce nonnegative slack variables $s$ and minimize $\sum s$ (still an LP) to find a least-violating solution.

# Resume

Let $M=(M_1,\dots,M_m)^\top$, let $A_{\text{ratio}}$ be defined above. The system to solve is

$$
\boxed{\; 
\begin{aligned}
& A_{\text{ratio}}\,M < 0,\\[4pt]
& \mathbf{1}^\top M = T_M,\\[4pt]
& M \succeq 0.
\end{aligned}
\;}
$$

# 2. Convex surrogate solution

A simple convex surrogate that keeps everything quadratic/convex is to minimize the squared *absolute* deviation of numerator from midpoint times denominator:

$$
\min_{M\ge0}\; \sum_{q=1}^k w_q\; \big(n_{i(q)} - \bar d_q\, n_{j(q)}\big)^2
\quad\text{s.t.}\quad A_{\text{ratio}} M \le 0,\ \mathbf{1}^\top M = T_M.
$$

Because $n = B M$ and each $n_{r}$ is linear in $M$, each term $(n_{i} - \bar d n_{j})$ is linear in $M$; squaring gives a **quadratic function** of $M$. The sum is a convex quadratic (sum of squares of linear forms), so the whole program is a **convex QP**. If the quadratic form is strictly convex on the feasible subspace (e.g. weights > 0 and those row-vectors are not all collinear on the feasible subspace), the QP has a **unique** minimizer.

**Matrix form** (explicit):
Let row vectors $r_q := B_{i(q),:} - \bar d_q\, B_{j(q),:}$ (each a 1×m vector). The objective is

$$
\sum_{q} w_q (r_q M)^2 = M^\top \Big(\sum_q w_q\, r_q^\top r_q\Big) M.
$$

So QP:

$$
\min_{M} \; \tfrac12 M^\top H M \quad\text{s.t.}\quad A_{\text{ratio}} M \le 0,\ \mathbf{1}^\top M = T_M,\ M\ge0,
$$

with

$$
H = 2\sum_{q=1}^k w_q\, r_q^\top r_q.
$$

(If you want a linear term as well, add $+ g^\top M$.)

**Properties & caveats**

* Convex → global optimum and deterministic (given solver tolerances).
* It minimizes absolute mole deviations $n_i - \bar d n_j$, **not** the relative ratio error $(n_i/n_j - \bar d)$. If denominators $n_j$ differ strongly across constraints, a large-absolute deviation on a large- $n_j$ may correspond to a small relative ratio error, and vice versa. You can compensate using weights $w_q$ (see below).
* Choose weights $w_q$ to reflect importance or scale. Reasonable choices:

  * $w_q = 1$ — equal absolute importance across constraints.
  * $w_q = 1/\widehat{n_{j(q)}}^2$ if you have a prior estimate $\widehat{n_{j(q)}}$ for the typical denominator, to approximate minimizing the true ratio-squared $(n_i/n_j - \bar d)^2 \approx (n_i - \bar d n_j)^2/\widehat{n_j}^2$.
  * or normalize rows: use $r_q$ normalized by $\|B_{j(q),:}\|$ or another scale factor.



# Python things:

## First time (setup)
Create env:

```
uv venv
```

## Whenever run
Activate environment, linux:
```
$ source .venv/bin/activate
```

Windows:
```
$ .venv\Scripts\activate
```

Install dependencies (Just in case of adding new dependencies):

```
$ uv sync
```

Run the project:

```
$ python main.py 
```

It will look at **static/input.json** file for input information.

