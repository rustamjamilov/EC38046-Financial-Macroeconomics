// Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026
//
// Gertler and Karadi (2011), "A model of unconventional monetary policy",
// Journal of Monetary Economics 58, 17-34. The nonlinear model of Section 2;
// Dynare takes a first-order approximation. Equation numbers refer to the paper.
//
// All variables are in levels (bgg.mod in Lecture 1 was written in percent deviations).
// Timing: Dynare dates a variable by the period in which it is chosen, so
//   K  = K_{t+1} in the paper (capital bought at t, used at t+1), so K(-1) is the paper's K_t
//   R  = R_{t+1} in the paper (riskless return from t to t+1, known at t), so R(-1) is R_t
//   Rk = R_kt in the paper (return on capital from t-1 to t, known only at t)
//   Lambda = Lambda_{t-1,t}, so Lambda(+1) is the paper's Lambda_{t,t+1}
//   z, x = z_{t-1,t}, x_{t-1,t} (growth of net worth and of assets from t-1 to t)
// Macro switches (run_gk.m sets them):
//   FF   = 1: bank assets are limited by bank net worth, Eq. (15);
//        = 0: no financial friction: Eq. (15) is dropped and the expected premium
//             E[Rk]-R stays at its steady state value (both versions share one steady state)
//   NUG  = feedback of credit policy, nu in Eq. (39)
//   RHOI = interest rate smoothing, rho in Eq. (37) (0.8 in Table 1; zero in the crisis, p. 25)

// defaults: frictions on, no credit policy, no smoothing
@#ifndef FF
@#define FF = 1
@#endif
@#ifndef NUG
@#define NUG = 0
@#endif
@#ifndef RHOI
@#define RHOI = 0
@#endif

var C        // consumption C_t
    varrho   // marginal utility of consumption, varrho_t below Eq. (3)
    Lambda   // growth of marginal utility, Lambda_{t-1,t} = varrho_t/varrho_{t-1}, below Eq. (4)
    L        // labor L_t
    W        // real wage W_t
    R        // riskless gross real rate R_{t+1} on deposits and government debt
    Rk       // gross return on capital R_kt
    Y        // output Y_t (one unit of intermediate goods makes one unit of retail goods, p. 24)
    U        // capital utilization U_t
    Pm       // relative price of intermediate goods P_mt = real marginal cost of retailers = 1/markup
    Q        // price of a unit of capital Q_t
    K        // capital K_{t+1}
    I        // gross investment I_t
    In       // net investment I_nt = I_t - delta(U_t) xi_t K_t, Eq. (26)
    N        // total bank net worth N_t, Eq. (16)
    Ne       // net worth of existing (surviving) banks N_et, Eq. (17)
    Nn       // net worth of new (entering) banks N_nt, Eq. (18)
    phi      // private leverage ratio phi_t: privately funded assets over net worth, Eq. (13)
    phic     // total leverage ratio phi_ct: private plus central bank assets over net worth (p. 23)
    nu       // nu_t in Eq. (11): value to the banker of one more unit of assets, net worth held fixed (p. 21)
    eta_b    // eta_t in Eq. (11): value to the banker of one more unit of net worth, assets held fixed (p. 21)
    z        // gross growth of a bank's net worth z_{t-1,t} = N_{jt}/N_{jt-1} (p. 21)
    x        // gross growth of a bank's assets x_{t-1,t} = Q_t S_{jt}/(Q_{t-1} S_{jt-1}) (p. 21)
    psi      // share of assets intermediated by the central bank psi_t, Eqs. (20), (39)
    xi       // capital quality xi_t: xi_t K_t is the effective capital stock (p. 23)
    A        // total factor productivity A_t
    F        // numerator of the optimal reset price: discounted sum of Pm*Y (recursive form of Eq. (32))
    Zr       // denominator of the optimal reset price: discounted sum of Y (recursive form of Eq. (32))
    pstar    // optimal reset price relative to the price level, P*_t/P_t
    pi       // gross inflation P_t/P_{t-1}
    i        // gross nominal interest rate 1 + i_t
    prem;    // expected premium E_t R_{kt+1} - R_{t+1}, the spread

varexo e_xi  // capital quality shock (the crisis experiment, Section 3.2.1, p. 27); a positive e_xi lowers xi
       e_i   // monetary policy shock, epsilon_t in Eq. (37); a positive e_i raises the policy rate
       e_a;  // technology shock (Figure 1, top row; not plotted here)

parameters beta h chi varphi theta lambda omega alpha delta zeta b delta_c eta_i Iss
           epsilon gam gamP mu kappa_pi kappa_y rho_i G G_Y tau nu_g rho_xi rho_a
           spread_ss phi_ss Pm_ss;

beta     = 0.990;            // discount factor (Table 1)
h        = 0.815;            // habit parameter, h in Eq. (1) (Table 1)
chi      = 3.409;            // relative utility weight of labor, chi in Eq. (1) (Table 1)
varphi   = 0.276;            // inverse Frisch elasticity of labor supply, varphi in Eq. (1) (Table 1)
theta    = 0.972;            // survival rate of bankers (Table 1); average horizon 1/(1-theta) = 36 quarters, about a decade (p. 25)
alpha    = 0.330;            // effective capital share, alpha in Eq. (22) (Table 1)
delta    = 0.025;            // steady state depreciation rate delta(1) (Table 1)
zeta     = 7.200;            // elasticity of marginal depreciation with respect to utilization, U delta''(U)/delta'(U) (Table 1)
eta_i    = 1.728;            // inverse elasticity of net investment to the price of capital, f''(1) below Eq. (26) (Table 1)
epsilon  = 4.167;            // elasticity of substitution between goods, Eq. (28) (Table 1)
gam      = 0.779;            // probability of keeping prices fixed, gamma in Eq. (31) (Table 1)
gamP     = 0.241;            // price indexation to last period's inflation, gamma_P in Eq. (31) (Table 1)
mu       = epsilon/(epsilon - 1);   // steady state markup, mu = 1/(1 - 1/epsilon) below Eq. (32)
kappa_pi = 1.5;              // inflation coefficient of the Taylor rule, Eq. (37) (Table 1)
kappa_y  = 0.5/4;            // output gap coefficient of the Taylor rule, Eq. (37) (Table 1)
rho_i    = @{RHOI};          // smoothing parameter of the Taylor rule, Eq. (37) (0.8 in Table 1, 0 in the crisis)
G_Y      = 0.2;              // steady state share of government spending G/Y (Table 1)
tau      = 0;                // efficiency cost of central bank intermediation, tau in Eq. (34) (set to zero here)
nu_g     = @{NUG};           // credit policy feedback, nu in Eq. (39)
rho_xi   = 0.66;             // persistence of the capital quality shock (p. 27)
rho_a    = 0.95;             // persistence of technology (p. 26)
spread_ss = 0.01/4;          // target: steady state spread of 100 basis points a year, 25 basis points a quarter (p. 25)
phi_ss    = 4;               // target: steady state leverage ratio of 4 (p. 26)
Pm_ss     = 1/mu;            // steady state relative price of intermediate goods: at zero inflation P* = P in Eq. (32), so mu*Pm = 1
lambda = 0; omega = 0;       // placeholders: calibrated in the steady state block below (spread and leverage targets)
b = 0; delta_c = 0;          // placeholders: parameters of the depreciation function delta(U), set in the steady state block below
Iss = 0; G = 0;              // placeholders: steady state investment and government spending, set below

model;
// households, Eqs. (1)-(4)
varrho = 1/(C - h*C(-1)) - beta*h/(C(+1) - h*C);      // marginal utility with habits, below Eq. (3)
Lambda = varrho/varrho(-1);                           // Lambda_{t-1,t} = varrho_t/varrho_{t-1}, below Eq. (4)
varrho*W = chi*L^varphi;                              // labor supply, Eq. (3): wage times marginal utility = marginal disutility of work
1 = beta*Lambda(+1)*R;                                // Euler equation for the riskless asset, Eq. (4)

// banks, Eqs. (11)-(18); bankers discount with the household's stochastic discount factor beta*Lambda(+1)
// nu: exit next period (probability 1-theta) pays the premium; survival pays nu(+1) on assets grown by x(+1)
nu = (1 - theta)*beta*Lambda(+1)*(Rk(+1) - R) + beta*Lambda(+1)*theta*x(+1)*nu(+1);   // Eq. (11), value of assets nu_t
// eta: exit pays the unit of net worth; survival pays eta(+1) on net worth grown by z(+1)
eta_b = (1 - theta) + beta*Lambda(+1)*theta*z(+1)*eta_b(+1);   // Eq. (11), value of net worth eta_t
phi = eta_b/(lambda - nu);                            // leverage, Eq. (13): the incentive constraint (12) binds
z = (Rk - R(-1))*phi(-1) + R(-1);                     // z_{t-1,t} = (R_kt - R_t) phi_{t-1} + R_t, Eq. (14) and p. 21
x = (phi/phi(-1))*z;                                  // x_{t-1,t} = (phi_t/phi_{t-1}) z_{t-1,t}, p. 21
Ne = theta*z*N(-1);                                   // existing banks, Eq. (17): the share theta survives and its net worth grows by z
Nn = omega*Q*K(-1);                                   // new banks, Eq. (18): N_nt = omega Q_t S_{t-1}, and S_{t-1} = K_t by Eq. (21)
N = Ne + Nn;                                          // total net worth, Eq. (16)
@#if FF == 1
Q*K = phic*N;                                         // assets limited by net worth: Q_t K_{t+1} = phi_ct N_t, Eq. (15), p. 23
@#else
// no financial friction: Eq. (15) is dropped, so bank net worth no longer limits capital.
// The paper's frictionless model keeps the premium constant (p. 26); fixing it at its
// steady state value gives both versions the same steady state.
Rk(+1) - R = spread_ss;                               // E_t R_{kt+1} - R_{t+1} = steady state spread
@#endif
prem = Rk(+1) - R;                                    // expected premium E_t R_{kt+1} - R_{t+1}, reported in the figures

// credit policy, Eqs. (19)-(20) and (39)
phic = phi/(1 - psi);                                 // total leverage phi_ct = phi_t/(1 - psi_t), p. 23
psi = nu_g*((log(Rk(+1)) - log(R)) - log((R + spread_ss)/R));   // credit policy rule, Eq. (39), with psi = 0 in steady state

// intermediate goods firms, Eqs. (21)-(25)
// depreciation delta(U) = delta_c + b/(1+zeta)*U^(1+zeta), so delta'(U) = b*U^zeta and U*delta''(U)/delta'(U) = zeta;
// the paper does not give the functional form; this one has the elasticity zeta of Table 1
Y = A*(U*xi*K(-1))^alpha*L^(1 - alpha);               // production, Eq. (22): xi*K(-1) is effective capital, U its utilization
Pm*alpha*Y/U = b*U^zeta*xi*K(-1);                     // utilization, Eq. (23): marginal product = marginal depreciation
Pm*(1 - alpha)*Y/L = W;                               // labor demand, Eq. (24): marginal product of labor = wage
Rk = (Pm*alpha*Y/(xi*K(-1)) + Q - (delta_c + b/(1 + zeta)*U^(1 + zeta)))*xi/Q(-1);   // return on capital, Eq. (25), dated t

// capital producers, Eqs. (26)-(27) and (35)
// adjustment cost f(X) = eta_i/2*(X - 1)^2 with X = (In + Iss)/(In(-1) + Iss), so f(1) = f'(1) = 0, f''(1) = eta_i (Eq. (26));
// net investment In is zero in steady state, so the paper adds steady state investment Iss to keep the ratio defined
In = I - (delta_c + b/(1 + zeta)*U^(1 + zeta))*xi*K(-1);   // net investment I_nt = I_t - delta(U_t) xi_t K_t, Eq. (26)
K = xi*K(-1) + In;                                    // capital accumulation, Eq. (35): K_{t+1} = xi_t K_t + I_nt
Q = 1 + eta_i/2*((In + Iss)/(In(-1) + Iss) - 1)^2     // Q relation for net investment, Eq. (27): Q_t = 1 + f(X_t)
      + eta_i*((In + Iss)/(In(-1) + Iss) - 1)*(In + Iss)/(In(-1) + Iss)      //   + X_t f'(X_t)
      - beta*Lambda(+1)*((In(+1) + Iss)/(In + Iss))^2*eta_i*((In(+1) + Iss)/(In + Iss) - 1);   //   - E_t beta Lambda X_{t+1}^2 f'(X_{t+1})

// resource constraint, Eq. (34). Lump-sum taxes balance the government budget, Eq. (36);
// the household budget constraint, Eq. (2), then holds by Walras' law
Y = C + I + eta_i/2*((In + Iss)/(In(-1) + Iss) - 1)^2*(In + Iss) + G + tau*psi*Q*K;   // C + I + adjustment cost + G + cost of credit policy

// retail firms: Calvo pricing with indexation, Eqs. (31)-(33) in recursive form.
// A firm resets its price with probability 1-gam; otherwise it indexes to last period's inflation, pi(-1)^gamP.
// Price dispersion is left out: it does not matter at first order around zero inflation.
F  = Y*Pm + beta*gam*Lambda(+1)*pi(+1)^epsilon*pi^(-epsilon*gamP)*F(+1);   // F_t: discounted marginal cost times output, Eq. (32)
Zr = Y + beta*gam*Lambda(+1)*pi(+1)^(epsilon - 1)*pi^(gamP*(1 - epsilon))*Zr(+1);   // Zr_t: discounted output, Eq. (32)
pstar = mu*F/Zr;                                      // optimal reset price, Eq. (32): P*/P = mu F/Zr
1 = (1 - gam)*pstar^(1 - epsilon) + gam*(pi(-1)^gamP/pi)^(1 - epsilon);                 // price level, Eq. (33) divided by P_t

// monetary policy, Eqs. (37)-(38); minus the markup proxies the output gap (p. 25)
i = R*pi(+1);                                                                           // Fisher relation, Eq. (38)
log(i) = (1 - rho_i)*(log(1/beta) + kappa_pi*log(pi) + kappa_y*log(Pm/Pm_ss)) + rho_i*log(i(-1)) + e_i;   // Taylor rule, Eq. (37), in logs

// shocks
log(xi) = rho_xi*log(xi(-1)) - e_xi;                  // capital quality, AR(1) in logs (p. 27); a positive e_xi lowers xi
log(A)  = rho_a*log(A(-1)) + e_a;                     // technology, AR(1) in logs (p. 26)
end;

// steady state, solved by hand in this order; each line uses only values computed above it
steady_state_model;
R = 1/beta; Rk = R + spread_ss; prem = spread_ss;     // Euler equation, Eq. (4), with Lambda = 1; spread target (p. 25)
Lambda = 1; pi = 1; i = R; pstar = 1; Pm = Pm_ss;     // zero inflation: i = R, pstar = 1, Pm = 1/mu, Eqs. (32), (33), (38)
U = 1; xi = 1; A = 1; Q = 1; psi = 0; In = 0;         // normalizations; Q = 1 from Eq. (27); no credit policy, no net investment
YK = (Rk - 1 + delta)/(Pm*alpha);                     // Y/K from Eq. (25) with U = Q = xi = 1: Rk = Pm*alpha*Y/K + 1 - delta
KL = YK^(1/(alpha - 1));                              // K/L from the production function, Eq. (22): Y/K = (K/L)^(alpha-1)
YL = KL^alpha;                                        // Y/L from Eq. (22)
W  = Pm*(1 - alpha)*YL;                               // wage, Eq. (24)
CL = YL - delta*KL - G_Y*YL;                          // C/L from the resource constraint, Eq. (34), with I = delta*K and no adjustment cost
L  = ((1 - beta*h)*W/((1 - h)*CL*chi))^(1/(1 + varphi));   // labor from Eq. (3) with habits: varrho = (1-beta*h)/((1-h)*C) and C = CL*L
K = KL*L; Y = YL*L; C = CL*L; I = delta*K;            // levels; I = delta*K from Eqs. (26) and (35) with In = 0
G = G_Y*Y; Iss = delta*K;                             // government spending (Table 1 share) and steady state investment Iss in Eq. (26)
b = Pm*alpha*Y/K; delta_c = delta - b/(1 + zeta);     // b: Eq. (23) holds at U = 1; delta_c: delta(1) = delta
varrho = (1 - beta*h)/((1 - h)*C);                    // marginal utility in steady state, below Eq. (3)
phi = phi_ss; phic = phi;                             // leverage target (p. 26); phic = phi because psi = 0
z = spread_ss*phi + R; x = z;                         // growth of net worth, Eq. (14) and p. 21; x = z because phi is constant
nu = (1 - theta)*beta*spread_ss/(1 - beta*theta*x);   // Eq. (11), first line, in steady state
eta_b = (1 - theta)/(1 - beta*theta*z);               // Eq. (11), second line, in steady state
lambda = eta_b/phi + nu;                              // calibrate lambda so that Eq. (13) gives phi = 4 (Table 1: 0.381)
N = K/phi; Ne = theta*z*N; Nn = N - Ne;               // net worth: Eqs. (15) and (21) with Q = 1, then Eq. (17), then Eq. (16)
omega = Nn/(Q*K);                                     // calibrate omega from Eq. (18) (Table 1: 0.002)
F = Y*Pm/(1 - beta*gam); Zr = Y/(1 - beta*gam);       // pricing sums at zero inflation: geometric sums with ratio beta*gam
end;

// impulse responses are to a one standard deviation shock
shocks;
var e_xi; stderr 0.05;      // 5 percent fall in capital quality (crisis experiment, p. 27)
var e_i;  stderr 0.0025;    // 25 basis points on the quarterly rate, 1 percentage point annualized (p. 27; our reading of Figure 1)
var e_a;  stderr 0.01;      // 1 percent rise in technology (Figure 1 uses a 1 percent fall, p. 26; not plotted here)
end;

steady;                                                 // computes the steady state above and checks that it solves the model
check;                                                  // Blanchard-Kahn conditions: a unique stable solution
stoch_simul(order = 1, irf = 41, nograph, noprint);     // first-order solution; impulse responses for quarters 0-40, stored in oo_.irfs
