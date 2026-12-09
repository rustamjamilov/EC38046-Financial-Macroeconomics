# Lecture 3 - Ex-Ante Bank Heterogeneity

The code solves Coimbra and Rey (2024) and the two-period model of Begenau and Landvoigt (2022), and produces every figure shown in the slides. Comments in the code refer to equation numbers in the papers.

Run `run_cr.m` (about two minutes) and `run_bl.m` (about 40 seconds) from the `Lecture 3` folder. `run_cr.m` needs the Statistics and Machine Learning Toolbox; `run_bl.m` needs only MATLAB (tested with R2024b). Figures are written to `Lecture 3/figures/`. No Dynare is needed.

## CR: Coimbra and Rey (2024)

"Financial Cycles with Heterogeneous Intermediaries", Review of Economic Studies 91, 817-857.

| File | What it does |
|---|---|
| `cr_params.m` | Parameters, Table 1 |
| `cr_bank.m` | Financial market equilibrium for a given deposit rate, Section 3.3: leverage at the VaR constraint, Eq. (21), the cutoff alpha^L, Eq. (27), the marginal safe bank alpha^N, Eq. (29), and market clearing, Eq. (30) |
| `run_cr.m` | Main script: makes all figures for the paper |
| `make_cr_figures.m` | Partial equilibrium, Section 4: leverage across banks (Figure 5), cutoff, capital and skewness against the deposit rate (Figure 6), and a 100 basis point fall in the deposit rate (Figure 7) |
| `cr_ge_irfs.m` | General equilibrium, Section 5: impulse responses to a monetary policy shock and a productivity shock, from the authors' global solution |
| `make_cr_ge_figures.m` | Monetary policy shock (Figures 8 and 9) and productivity shock (Figure 10) |
| `data/` | The authors' global solution, from their replication package (Zenodo 7762752, files `GE/loss0.mat` and `GE/K.mat`): household funding price and bank block on their grids |

Solving the general equilibrium from scratch takes many hours, so the impulse responses start from the authors' solution. With it, `cr_ge_irfs.m` reproduces their impulse responses exactly.

We follow the authors' code. It computes the expected return on capital as in Eq. (6), 1 - delta + (1 - zeta)*theta*Ze*K^(theta-1), but draws the productivity shock exp(e) with mean 1/(1 - zeta). Setting the switch `published` in `cr_params.m` to false adds that mean to the expected return. The results are the same in kind. The general equilibrium solution uses the authors' version.

## BL: Begenau and Landvoigt (2022)

"Financial Regulation in a Quantitative Model of the Modern Banking System", Review of Economic Studies 89, 1748-1784.

| File | What it does |
|---|---|
| `bl_equilibrium.m` | Competitive equilibrium of the two-period model, Section 3, with uniform payoff shocks (Assumption 2): S-bank leverage, the capital market condition, Eq. (3.26), and the liquidity wedge m, Eq. (3.27) |
| `run_bl.m` | Main script |
| `make_bl_figures.m` | S-bank share, S-bank leverage and welfare against the C-bank capital requirement (our figures for Proposition 3 and Corollary 1; the dashed line in the welfare panel marks the welfare-maximizing requirement), and the planner allocation, Proposition 1 |

The paper solves the two-period model by hand and does not calibrate it. We take alpha, epsilon and gamma_H from Table 1, and set psi so that C-banks produce liquidity efficiently (m = 0) at the capital requirement of 10%. The quantitative model of Sections 4 and 5 has no code here: the slides report the results of the paper.
