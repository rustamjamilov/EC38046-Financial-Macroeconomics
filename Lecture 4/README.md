# Lecture 4 - Ex-Post Bank Heterogeneity

The code solves the problem of a fringe bank in Corbae and D'Erasmo (2021) in partial equilibrium, and produces every figure of ours shown in the slides. Comments in the code refer to equation numbers in the paper.

Run `run_cd.m` from the `Lecture 4` folder (about ten minutes). It needs only MATLAB (tested with R2024b). Figures are written to `Lecture 4/figures/`.

## CD: Corbae and D'Erasmo (2021)

"Capital Buffers in a Quantitative Model of Banking Industry Dynamics", Econometrica 89, 2975-3023.

| File | What it does |
|---|---|
| `cd_params.m` | Parameters of a fringe bank, Tables VA and VB; the deposit process, Eq. (40), and productivity on four states, Section 5.1 |
| `cd_borrower.m` | Borrowers, Section 4.1: the choice of project risk R at a given loan rate, success probabilities, and the bank return per unit of loans, Eq. (4) |
| `cd_bank.m` | The fringe bank problem, Eq. (25), by value function iteration: loans, net worth, dividends and equity issuance, exit, Eqs. (26)-(28) and (32); the value of entry, Eq. (35) |
| `cd_simulate.m` | A panel of fringe banks under a path of aggregate states; banks that exit are replaced by entrants |
| `make_cd_figures.m` | Default against the loan rate, payout against equity, capital ratios, loan supply and exit against the loan rate, for capital requirements of 4% and 8.5% |
| `run_cd.m` | Main script |

Partial equilibrium means that the loan rate is given and the same in all aggregate states. There is no big bank, no loan market clearing, and the distribution of banks does not enter the bank's problem. The paper's industry equilibrium, with the big bank as a Stackelberg leader and the distribution of fringe banks summarized by two moments, has no code here: the slides report the results of the paper.

Deposits are at capacity, d' = delta, because r^A > r^D (Section 5.1). Mean deposit capacity is constant; in the paper it varies with productivity. The paper's transition matrix for productivity is in its online appendix; we use a Tauchen (1986) approximation on the paper's four states. The free-entry loan rate is the loan rate at which the value of entry, Eq. (35), is zero at median productivity.
