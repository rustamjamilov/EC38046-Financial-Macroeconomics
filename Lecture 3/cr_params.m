% Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026
%
function p = cr_params()
% Parameters of Coimbra and Rey (2024), Table 1. One period is one year.
% The partial equilibrium of Section 4 uses the technology and banking parameters;
% the deposit rate is taken as given, so beta, psi and the monetary policy
% parameters only enter the general equilibrium of Section 5.

p.theta = 0.35;      % capital share of output
p.delta = 0.1;       % depreciation rate
p.sigz  = 0.03;      % standard deviation of exp(e), the productivity shock in levels, as in the authors' code (Eq. (8) states it for e)
p.zeta  = 0.01;      % probability that a bank's capital produces nothing, Eq. (6)
p.omega = 0.697;     % equity of each bank
p.abar  = 0.4961;    % upper bound of the uniform distribution G of VaR parameters alpha
p.alow  = 0;         % lower bound of G

% Expected return on capital, Eq. (6). The paper treats Ze as expected productivity,
% so E[R^K] = 1 - delta + (1 - zeta)*theta*Ze*K^(theta-1), as in the authors' code.
% Their code draws exp(e) with mean 1/(1 - zeta) (below) for the VaR constraint and
% the payoffs, and this E[R^K] does not include that mean.
% true (default): as in the paper's Eq. (6) and the authors' code. Reproduces Figure 7
%   and matches the general equilibrium solution in ./data.
% false: E[R^K] = 1 - delta + theta*Ze*K^(theta-1), consistent with the mean of exp(e).
%   The results are the same in kind.
p.published = true;

% Productivity shock, Eq. (6): a bank hit by no idiosyncratic shock earns
% theta*Ze*exp(e)*K^(theta-1) + 1 - delta. As in the authors' code, exp(e) is
% log-normal with mean 1/(1 - zeta) and standard deviation sigz.
m       = 1/(1 - p.zeta);                       % mean of exp(e)
p.sig2  = sqrt(log(1 + p.sigz^2/m^2));          % standard deviation of e
p.mu2   = log(m) - p.sig2^2/2;                  % mean of e
end
