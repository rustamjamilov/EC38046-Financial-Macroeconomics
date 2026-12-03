# Lecture 2 - Macro-Banking

The code solves Gertler and Karadi (2011) and produces every figure shown in the slides. Comments in the code refer to equation numbers in the paper.

In `run_gk.m`, change the `addpath` line to your Dynare installation. Run the script from the `Lecture 2` folder. Figures are written to `Lecture 2/figures/`.

## GK: Gertler and Karadi (2011)

"A Model of Unconventional Monetary Policy", Journal of Monetary Economics 58, 17-34.

| File | What it does |
|---|---|
| `gk.mod` | The nonlinear model of Section 2, Eqs. (1)-(39), and its steady state, with lambda and omega calibrated to the paper's two targets (100 bp spread, leverage of 4). Dynare takes a first-order approximation |
| `run_gk.m` | Main script: solves the model for each experiment and makes all figures |
| `make_gk_figures.m` | Impulse responses: monetary shock (Figure 1), crisis (Figure 2), and credit policy with nu = 0, 10, 100 (Figure 3) |
| `make_fed_figure.m` | Credit policy in the model against the Fed's balance sheet after 2008 (our comparison, not in the paper) |
| `data/` | FRED series for `make_fed_figure.m`, downloaded 3 December 2026: Fed total assets (`WALCL`), Treasuries held by the Fed (`TREAST`), private fixed assets (`K1PTOTL1ES000`) |

Three switches in `run_gk.m`: financial frictions on or off (`FF`), the credit policy feedback nu in Eq. (39) (`NUG`), and interest rate smoothing rho in Eq. (37) (`RHOI`; 0.8 for the monetary shock, 0 in the crisis, as in the paper).

Without financial frictions, the expected premium stays at its steady-state level. Both versions share the same steady state. The efficiency cost of central bank lending, tau, is set to zero.

Gertler and Kiyotaki (2010), the second paper of the lecture, has no code here: the slides report the results of the paper.
