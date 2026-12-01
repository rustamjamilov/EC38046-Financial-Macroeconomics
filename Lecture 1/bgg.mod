// Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026
//
// Bernanke, Gertler, and Gilchrist (1999), "The Financial Accelerator in a
// Quantitative Business Cycle Framework", Handbook of Macroeconomics, Ch. 21.
// The log-linear model of Section 4.2, Eqs. (4.14)-(4.27), pp. 1361-1362.
//
// Lower-case variables are percent deviations from steady state.
// Timing: Dynare dates a variable by the period in which it is chosen, so
//   kk  = k_{t+1} in BGG (capital bought at t, used at t+1)
//   nn  = n_{t+1} in BGG (net worth at the end of t)
//   rr  = r_{t+1} in BGG (safe real rate from t to t+1, known at t)
//   rn  = r^n_{t+1} in BGG (nominal rate from t to t+1, set at t)
//   rk  = r^k_t in BGG (realized return on capital from t-1 to t)
// Run with ACC=1 (financial accelerator on) or ACC=0 (premium fixed at its
// steady state). run_bgg.m does both.

// default: financial accelerator on
@#ifndef ACC
@#define ACC = 1
@#endif

var y        // output
    c        // household consumption
    i        // investment
    g        // government spending
    ce       // entrepreneurial consumption
    kk       // capital k_{t+1}
    nn       // entrepreneurial net worth n_{t+1}
    q        // price of capital
    rk       // realized return on capital r^k_t
    rr       // safe real rate r_{t+1}
    rn       // nominal interest rate r^n_{t+1}
    x        // retail markup (1/X is the relative price of wholesale goods)
    h        // household labor
    pi       // inflation from t-1 to t
    pistar   // inflation expected for t+1, set at t (prices are set one period ahead)
    a        // technology
    phin     // small terms in the net worth equation, phi^n_t in BGG p. 1362
    prem;    // expected premium E_t r^k_{t+1} - r_{t+1}

varexo e_r   // monetary policy shock, epsilon^rn in (4.25)
       e_a   // technology shock, epsilon^a in (4.27)
       e_g   // government spending shock, epsilon^g in (4.26)
       e_n;  // shock to entrepreneurial net worth (BGG Figure 4, "wealth" shock)

parameters beta alpha Omega delta eta theta kappa varphi epsk nu gamma_e R KN s_ss NY X
           CY IY GY CeY rho zeta rho_a rho_g;

// steady state and calibration of the contract (see bgg_steady_state.m)
verbatim;
ss = bgg_steady_state();
end;

beta    = 0.99;                        // discount factor (Section 5.1)
alpha   = 0.35;                        // capital share
Omega   = 1 - 0.01/0.65;               // household labor share in L, Eq. (4.6): (1-alpha)(1-Omega) = 0.01
delta   = 0.025;                       // quarterly depreciation
eta     = 3;                           // labor supply elasticity, eta in (4.21)
theta   = 0.75;                        // Calvo probability of not resetting the price
kappa   = (1 - theta)/theta*(1 - theta*beta);   // slope of the Phillips curve, kappa (p. 1362)
varphi  = 0.25;                        // elasticity of the price of capital to I/K, varphi in (4.19)
rho     = 0.9;                         // interest rate smoothing, rho in (4.25)
zeta    = 0.11;                        // response to lagged inflation, varsigma in (4.25)
rho_a   = 1.0;                         // persistence of technology, rho_a in (4.27)
rho_g   = 0.95;                        // persistence of government spending, rho_g in (4.26)
GY      = 0.2;                         // government spending share G/Y

model(linear);
// (1) aggregate demand
y  = CY*c + IY*i + GY*g + CeY*ce;                           // (4.14) resource constraint; the small monitoring-cost term phi^y is dropped
c  = -rr + c(+1);                                           // (4.15) Euler equation, log utility
ce = @{ACC}*nn;                                             // (4.16) entrepreneurial consumption; switched off without the accelerator

prem = -nu*(nn - (q + kk));                                 // (4.17) external finance premium, right-hand side
rk(+1) - rr = prem;                                         // (4.17) left-hand side: E_t r^k_{t+1} - r_{t+1}
rk = (1 - epsk)*(y - kk(-1) - x) + epsk*q - q(-1);          // (4.18) return on capital, written for r^k_t
q  = varphi*(i - kk(-1));                                   // (4.19) price of capital

// (2) aggregate supply
y  = a + alpha*kk(-1) + (1 - alpha)*Omega*h;                // (4.20) production; entrepreneurial labor is fixed
y - h - x - c = h/eta;                                      // (4.21) labor market
pistar = -kappa*x(+1) + beta*pi(+2);                        // (4.22) Phillips curve: pistar_t = E_t{kappa(-x_{t+1}) + beta*pi_{t+2}}
pi = pistar(-1);                                            // (4.22) pi_t = E_{t-1}{kappa(-x_t) + beta*pi_{t+1}}

// (3) state variables
kk = delta*i + (1 - delta)*kk(-1);                          // (4.23) capital accumulation
nn = gamma_e*R*KN*(rk - rr(-1)) + rr(-1) + nn(-1) + phin + e_n;   // (4.24) net worth; rr(-1) is r_t
phin = (s_ss - 1)*KN*(rk + q(-1) + kk(-1))                  // phi^n_t, p. 1362: (R^k/R - 1)(K/N)(r^k_t + q_{t-1} + k_t)
       + (1 - alpha)*(1 - Omega)/(X*NY)*(y - x);            //   + (1-alpha)(1-Omega)(Y/X)/N (y_t - x_t), the entrepreneurial wage

// (4) policy and shocks
rn = rr + pi(+1);                                           // Fisher relation: r^n_{t+1} = r_{t+1} + E_t pi_{t+1} (p. 1361)
rn = rho*rn(-1) + zeta*pi + e_r;                            // (4.25) policy rule, shifted one period: r^n_{t+1} = rho r^n_t + varsigma pi_t
g  = rho_g*g(-1) + e_g;                                     // (4.26) government spending
a  = rho_a*a(-1) + e_a;                                     // (4.27) technology
end;

// parameters that come from the steady state (bgg_steady_state.m)
verbatim;
set_param_value('nu',      @{ACC}*ss.nu);          % elasticity of the premium to leverage, nu in (4.17); 0 without the accelerator
set_param_value('gamma_e', ss.gamma);              % survival rate of entrepreneurs, gamma in (4.7) and (4.24)
set_param_value('R',       ss.R);                  % gross safe rate R
set_param_value('KN',      ss.KN);                 % capital to net worth K/N
set_param_value('s_ss',    ss.s);                  % steady state premium R^k/R
set_param_value('NY',      ss.NY);                 % net worth to output N/Y
set_param_value('X',       ss.X);                  % steady state markup X
set_param_value('CY',      ss.CY);                 % consumption share C/Y
set_param_value('IY',      ss.IY);                 % investment share I/Y
set_param_value('CeY',     ss.CeY);                % entrepreneurial consumption share C^e/Y
set_param_value('epsk',    (1 - ss.delta)/ss.Rk);  % epsilon in (4.18) = (1-delta)/[(1-delta) + alpha Y/(XK)] = (1-delta)/R^k
end;

shocks;
var e_r; stderr 1;    // unit shocks; make_figures.m scales them to the sizes in the slides
var e_a; stderr 1;
var e_g; stderr 1;
var e_n; stderr 1;
end;

steady;                                              // all deviations are zero in steady state
check;                                               // Blanchard-Kahn conditions
stoch_simul(order = 1, irf = 13, nograph, noprint);  // impulse responses for quarters 0-12
