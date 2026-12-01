% Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026
%
function ss = bgg_steady_state()
% Steady state of Bernanke, Gertler, and Gilchrist (1999), calibration of Section 5.1.
% The contract is chosen to deliver the paper's three targets:
%   (1) an annual spread Rk - R of 200 basis points,
%   (2) an annual business failure rate F(wbar) of 3 percent,
%   (3) a ratio of capital to net worth K/N of 2.
% Unknowns: wbar, sigma, mu. For each sigma, the failure rate gives wbar; then
% sigma and mu solve s = rho(wbar) and k = Psi(wbar). The survival rate gamma
% follows from the steady state of net worth, Eqs. (4.7)-(4.8):
%   N = gamma*(1 - Gamma(wbar))*Rk*K + We.

p.beta  = 0.99;            % discount factor
p.alpha = 0.35;            % capital share
p.Omega = 1 - 0.01/0.65;   % household labor share in L, Eq. (4.6), so that (1-alpha)(1-Omega) = 0.01
p.delta = 0.025;           % quarterly depreciation
p.GY    = 0.2;             % government spending share G/Y
p.X     = 1.1;             % steady state markup (not reported in the chapter)

R  = 1/p.beta;             % gross quarterly safe rate, from the Euler equation
Rk = (R^4 + 0.02)^(1/4);   % target (1): return on capital 200 basis points above R, annual rates
Fq = 1 - (1 - 0.03)^(1/4); % target (2): 3 percent annual failure rate, per quarter
KN = 2;                    % target (3): capital to net worth

% solve for sigma and mu (in transformed units so that sigma > 0 and 0 < mu < 1)
x = fsolve(@(x) resid(x, Fq, Rk/R, KN), [log(0.3); log(0.12/0.88)], ...
    optimset('TolX', 1e-12, 'TolFun', 1e-12, 'Display', 'off'));
p.sigma = exp(x(1));                       % standard deviation of log(omega)
p.mu    = 1/(1 + exp(-x(2)));              % monitoring cost
wbar    = cutoff(Fq, p.sigma);             % default cutoff that gives F(wbar) = Fq
[s, k, Gam, muG, F] = bgg_contract(wbar, p);   % contract at the steady state, Appendix A

% great ratios
KY  = p.alpha/(p.X*(Rk - 1 + p.delta));          % K/Y from Eq. (4.4) with Q = 1: Rk = alpha*Y/(X*K) + 1 - delta
WeK = (1 - p.alpha)*(1 - p.Omega)/(p.X*KY);      % entrepreneurial wage over K, Eq. (4.12) with H^e = 1
p.gamma = (1/k - WeK)/((1 - Gam)*Rk);            % survival rate from Eq. (4.7): N/K = gamma*(1-Gamma)*Rk + We/K
IY  = p.delta*KY;                                % investment share: I = delta*K in steady state, Eq. (4.2)
CeY = (1 - p.gamma)*(1 - Gam)*Rk*KY;             % exiting entrepreneurs consume their equity, C^e = (1-gamma)V (p. 1358)
MY  = muG*Rk*KY;                                 % monitoring costs as a share of output
CY  = 1 - IY - p.GY - CeY - MY;                  % household consumption share from the resource constraint

% elasticity of the premium s to leverage QK/N: nu in Eq. (4.17), by a central difference along the contract
h = 1e-6;
[s1, k1] = bgg_contract(wbar*(1 + h), p);
[s0, k0] = bgg_contract(wbar*(1 - h), p);
nu = (log(s1) - log(s0))/(log(k1) - log(k0));   % nu = d log s / d log k at the steady state

% collect everything bgg.mod needs
ss = p;
ss.R = R; ss.Rk = Rk; ss.s = s; ss.wbar = wbar; ss.F = F;
ss.KN = k; ss.KY = KY; ss.IY = IY; ss.NY = KY/k; ss.CeY = CeY; ss.CY = CY; ss.MY = MY;
ss.nu = nu;
end

function w = cutoff(Fq, sig)
% cutoff wbar such that F(wbar) = Fq when log(omega) ~ N(-sig^2/2, sig^2)
w = exp(norminv(Fq)*sig - 0.5*sig^2);
end

function r = resid(x, Fq, s_target, KN)
% residuals of targets (1) and (3), given that wbar already hits target (2)
p.sigma = exp(x(1)); p.mu = 1/(1 + exp(-x(2)));
[s, k] = bgg_contract(cutoff(Fq, p.sigma), p);
r = [log(s) - log(s_target); log(k) - log(KN)];
end
