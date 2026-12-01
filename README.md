# Replication code

Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026

Replication code for Lecture 1, the financial accelerator. The code solves the model of Bernanke, Gertler, and Gilchrist (1999) and produces every figure shown in the slides. Comments in the code refer to equation numbers in the paper.

## Requirements

- MATLAB with the Statistics and Optimization toolboxes (tested with R2024b)
- Dynare (tested with 5.0), https://www.dynare.org

In `run_bgg.m`, change the `addpath` line to your Dynare installation. Run the script from the `BGG` folder. Figures are written to `BGG/figures/`.

## BGG: Bernanke, Gertler, and Gilchrist (1999)

"The Financial Accelerator in a Quantitative Business Cycle Framework", Handbook of Macroeconomics, Vol. 1C, Ch. 21.

| File | What it does |
|---|---|
| `bgg_contract.m` | Optimal debt contract, Appendix A: Gamma, mu G, the premium s = rho(wbar), Eq. (A.1), and leverage k = Psi(wbar), Eq. (A.2), for a log-normal shock |
| `bgg_steady_state.m` | Calibrates the contract to the paper's three targets (200 bp spread, 3% annual failure rate, K/N = 2), the great ratios, the survival rate gamma, and the elasticity nu |
| `bgg.mod` | The log-linear model, Eqs. (4.14)-(4.27) |
| `run_bgg.m` | Main script: solves the model with and without the financial accelerator and makes all figures |
| `make_figures.m` | Impulse responses, Figures 3 and 4 of the paper |
| `cost_of_funds.m` | Firm-level cost of funds and demand for capital, Figure 1 of the paper |
| `lender_return.m` | Lender's expected return against the default cutoff, the diagram after Eq. (3.4) |

Without the accelerator, the premium elasticity nu is set to zero, so the premium stays at its steady state, and entrepreneurial consumption no longer tracks net worth. Both versions share the same steady state.
