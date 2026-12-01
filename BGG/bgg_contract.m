% Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026
%
function [s, k, Gam, muG, F] = bgg_contract(wbar, par)
% Optimal debt contract of Bernanke, Gertler, and Gilchrist (1999), Appendix A,
% for a given default cutoff wbar (can be a vector).
% The idiosyncratic shock is log-normal: log(omega) ~ N(-sigma^2/2, sigma^2), so E(omega) = 1.
% Inputs
%   wbar      : default cutoff omega-bar, Eq. (3.3)
%   par.sigma : standard deviation of log(omega)
%   par.mu    : monitoring cost, share of a defaulting firm's return lost, Eq. (3.4)
% Returns
%   s   : premium on external funds Rk/R that makes wbar optimal, Eq. (A.1)
%   k   : capital to net worth ratio QK/N, Eq. (A.2)
%   Gam : lender's expected gross share of profits, Gamma(wbar)
%   muG : expected monitoring costs as a share of profits, mu*G(wbar)
%   F   : default probability F(wbar)

sig = par.sigma; mu = par.mu;
z    = (log(wbar) + 0.5*sig^2)/sig;     % standardized log cutoff
F    = normcdf(z);                      % F(wbar) = Pr(omega < wbar), the default probability
G    = normcdf(z - sig);                % G(wbar) = int_0^wbar omega dF(omega), log-normal formula
Gam  = G + wbar.*(1 - F);               % Gamma(wbar) = G(wbar) + wbar*(1 - F(wbar)): defaulters pay all, others pay wbar
dGam = 1 - F;                           % Gamma'(wbar) = 1 - F(wbar)
dG   = normpdf(z)/sig;                  % G'(wbar) = wbar*f(wbar)
muG  = mu*G;                            % expected monitoring costs mu*G(wbar)
lam  = dGam./(dGam - mu*dG);            % multiplier on the lender's constraint, from the FOC for wbar
s    = lam./(1 - Gam + lam.*(Gam - muG));    % FOC for k: premium s = rho(wbar), Eq. (A.1)
k    = 1 + lam.*(Gam - muG)./(1 - Gam);      % lender's constraint: leverage k = Psi(wbar), Eq. (A.2)
end
