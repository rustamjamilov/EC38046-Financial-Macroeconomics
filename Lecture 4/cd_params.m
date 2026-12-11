% Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026
%
function p = cd_params()
% Parameters of Corbae and D'Erasmo (2021) for a fringe bank, Tables VA and VB
% (imperfect competition). One period is one year.

% Rates, Table VA
p.rD   = 0.00688;            % deposit rate = household storage rate r^s, 0.688%
p.rA   = 0.01851;            % return on cash and securities r^A, 1.851%
p.betaH = 1/(1 + p.rD);      % household discount factor, beta_H (1 + r^s) = 1
p.lam  = 0.397;              % charge-off rate on a failed loan, lambda
p.xi   = 0.1965;             % liquidation cost of the loan portfolio on exit, xi, Eq. (32)
p.phi  = 0.04;               % capital requirement, Basel II, Eq. (28)
p.wA   = 0;                  % risk weight on cash and securities

% Borrowers, Table VB: p(R, z') = Phi((psi0 z' - psi1 R^psi2)/sig_e), Section 5.1
p.psi0 = 4.743;
p.psi1 = 26.313;
p.psi2 = 0.922;
p.sige = 0.107;

% Fringe bank, Table VB
p.gam  = 0.981;              % manager's discount factor gamma, Eq. (9)
p.c0   = 0.001;              % marginal cost of loans, linear term, Eq. (41)
p.c1   = 0.063;              % marginal cost of loans, quadratic term, Eq. (41)
p.kap  = 0.003;              % fixed cost kappa
p.zeta0 = 0.200;             % equity issuance cost, linear term
p.zeta1 = 4.500;             % equity issuance cost, quadratic term
p.zetaz = 4.00;              % equity issuance cost, cyclical term
p.Ups  = 0.008;              % entry cost Upsilon_f, Eq. (35)

% Deposit capacity delta of a fringe bank, Eq. (40) and Table II: log AR(1), 5 states
p.rhod = 0.881;              % autocorrelation
p.sigud = 0.1726;            % standard deviation of the innovation
p.mud  = 0.162;              % mean deposit capacity, Table VB (constant here; in the paper it varies with z)
p.Nd   = 5;
[ld, p.Pd] = tauchen(p.Nd, p.rhod, p.sigud, 2);
p.dgrid = exp(ld);
p.dgrid = p.dgrid*p.mud/(stat(p.Pd)'*p.dgrid);   % scale so that the mean is mu_d
p.dstat = stat(p.Pd);                            % stationary distribution, also used for entrants

% Aggregate productivity z, Table VA: log AR(1) with rho_z = 0.299, sigma_uz = 0.010.
% Four states as in Section 5.1: crisis (0.976), bad and good at 1.25 standard
% deviations, median 1. The transition matrix is our Tauchen approximation.
p.rhoz = 0.299; p.siguz = 0.010;
sz = p.siguz/sqrt(1 - p.rhoz^2);
p.zgrid = [0.976; 1 - 1.25*sz; 1; 1 + 1.25*sz];
p.Nz = 4;
p.Pz = tauchen_grid(log(p.zgrid), p.rhoz, p.siguz);
p.zG = p.zgrid(4);

% Loan rate, taken as given (partial equilibrium): the deposit rate plus the
% loan interest margin of 4.68% that Corbae and D'Erasmo target
p.rc = p.rD + 0.0468;

% Grids for the bank problem
p.Nk = 100; p.kmax = 0.09;   % equity k
p.Nn = 130;                  % net worth n = l' + A' - d'
p.Nl = 200; p.lmax = 0.45;   % loans l'
p.kgrid = p.kmax*linspace(0, 1, p.Nk)'.^1.5;
p.ngrid = p.kmax*linspace(0, 1, p.Nn)'.^1.5;
p.lgrid = p.lmax*linspace(0, 1, p.Nl)';
end

function [x, P] = tauchen(N, rho, sig, m)
% Tauchen (1986): N states for x' = rho x + u, u ~ N(0, sig^2), m standard deviations wide
sx = sig/sqrt(1 - rho^2);
x = linspace(-m*sx, m*sx, N)';
P = tauchen_grid(x, rho, sig);
end

function P = tauchen_grid(x, rho, sig)
% Transition probabilities on a given grid x (possibly unevenly spaced): the
% probability of moving to x_j is the mass of rho x_i + u between the midpoints
N = numel(x); mid = (x(1:end-1) + x(2:end))/2;
P = zeros(N);
for i = 1:N
    c = 0.5*erfc(-(mid - rho*x(i))/(sig*sqrt(2)));   % normal cdf
    P(i, :) = diff([0; c; 1])';
end
end

function s = stat(P)
% stationary distribution of a Markov chain
[V, D] = eig(P'); [~, i] = min(abs(diag(D) - 1));
s = V(:, i)/sum(V(:, i));
end
