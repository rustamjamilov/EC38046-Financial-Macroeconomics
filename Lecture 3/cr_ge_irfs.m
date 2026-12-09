% Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026
%
function irf = cr_ge_irfs(shock)
% General equilibrium of Coimbra and Rey (2024), Section 5: impulse responses
% computed from the authors' global solution (data/cr_ge_solution.mat, taken from
% their replication package, Zenodo 7762752). Solving the model from scratch takes
% many hours; the impulse responses take seconds.
% shock = 'mp'  : 100 basis point rise in the funding subsidy gamma_t, Eq. (35) (Figures 8 and 9)
% shock = 'tfp' : one standard deviation rise in productivity, Eq. (7) (Figure 10)
% Three scenarios, one per column: high initial capital (low funding rate), low
% initial capital (high funding rate), and the risky steady state.
% Each scenario is simulated with and without the shock; the responses are the difference.
% The bank block of the solution uses the authors' E[R^K] (see cr_params.m).

load(fullfile(pwd, 'data', 'cr_ge_solution.mat'), 'sol');
p = cr_params();
theta = p.theta; d = p.delta; zeta = p.zeta; omega = p.omega; ah = p.abar; al = p.alow;
mu = 1/(1 - zeta);                       % mean of exp(e)
rho_z = 0.9;                             % persistence of productivity, Table 1
mu_mp = 0.023; rho_mp = 0.816;           % target subsidy and its persistence, Table 1
lambda = 0.41/(1 - 0.41);                % wholesale funding chi per unit of deposits: chi/(1+chi) = 0.41, Table 1

% policy functions: funding price q^F = 1/R^F chosen by households, given wealth,
% subsidy and productivity; bank block K and cutoffs given productivity and q^F (Eqs. 40-41)
iqf = griddedInterpolant({sol.Wgrid, sol.mpgrid, sol.Zgrid}, sol.qf, 'spline');
iK  = griddedInterpolant({sol.Zb, sol.qt}, sol.K, 'spline');
iaL = griddedInterpolant({sol.Zb, sol.qt}, sol.aL, 'spline');
iaN = griddedInterpolant({sol.Zb, sol.qt}, sol.aN, 'spline');
qmax = sol.qt(end);

T = 31;                                  % year 1 is before the shock, as in the authors' code
q0 = 0.97437361024336733;                % funding price at the risky steady state
dq = 0.02*strcmp(shock, 'mp') + 0.01*strcmp(shock, 'tfp');   % starting funding price 2 (monetary) or 1 (productivity) points above/below the risky steady state, as in the authors' code
qinit = [q0 + dq, q0 + dq, q0 - dq, q0 - dq, q0, q0];   % columns: (no shock, shock) x (high K, low K, steady state)
deepZ = mu*ones(T, 6); sub = mu_mp*ones(T, 6);
qf = repmat(qinit, T, 1);
[K, aL, aN, D, Y, Tax, W] = deal(zeros(T, 6));
K(1,:) = iK(deepZ(1,:), qf(1,:)); aL(1,:) = iaL(deepZ(1,:), qf(1,:)); aN(1,:) = iaN(deepZ(1,:), qf(1,:));
oN = omega*(aL - aN)/(ah - al);          % equity of safe banks, all in capital
oL = omega*(ah - aL)/(ah - al);          % equity of levered banks
Klev = K - oN;                           % capital held by levered banks
D(1,:) = (Klev(1,:) - oL(1,:))./((1 + lambda)*qf(1,:));   % deposits of Eq. (43) times R^F = 1/q^F: repaid to households next year
for t = 2:T
    sub(t,:)   = mu_mp^(1 - rho_mp)*sub(t-1,:).^rho_mp;    % subsidy, Eq. (35)
    deepZ(t,:) = mu^(1 - rho_z)*deepZ(t-1,:).^rho_z;       % productivity, Eq. (7)
    if t == 2                                              % the shock hits the even columns
        if strcmp(shock, 'mp'), sub(t, 2:2:6) = sub(t, 1:2:5) + 0.01;
        else, deepZ(t, 2:2:6) = deepZ(t, 1:2:5)*exp(p.sig2); end
    end
    Y(t,:)   = (1 - zeta)*deepZ(t,:).*K(t-1,:).^theta;     % output from last year's capital, Eq. (2)
    Tax(t,:) = zeta*(Klev(t-1,:).*(1./qf(t-1,:) - 1 + d) - oL(t-1,:)./qf(t-1,:));   % deposit insurance after idiosyncratic defaults
    W(t,:)   = D(t-1,:) - Tax(t,:) + (1 - theta)*Y(t,:);   % household wealth: deposits back, minus taxes, plus wages
    qf(t,:)  = min(qmax, iqf(W(t,:), sub(t,:), deepZ(t,:)));   % capped at the top of the bank-block grid
    if strcmp(shock, 'mp'), Zb = deepZ(t,:); else, Zb = mu^(1 - rho_z)*deepZ(t,:).^rho_z; end   % productivity argument, as in the authors' code
    K(t,:)  = iK(Zb, qf(t,:)); aL(t,:) = iaL(Zb, qf(t,:)); aN(t,:) = iaN(Zb, qf(t,:));
    oN(t,:) = omega*(aL(t,:) - aN(t,:))/(ah - al);
    oL(t,:) = omega*(ah - aL(t,:))/(ah - al);
    Klev(t,:) = K(t,:) - oN(t,:);
    D(t,:)  = (Klev(t,:) - oL(t,:))./((1 + lambda)*qf(t,:));
end
qd  = qf*(1 + lambda)./(1 + lambda*(1 + sub));           % deposit price, as in the authors' code; Eq. (38) gives qf.*(1 + lambda*(1 - sub))/(1 + lambda), a premium about 1 basis point lower
eRk = (1 - zeta)*theta*mu^(1 - rho_z)*deepZ.^rho_z.*K.^(theta - 1) + 1 - d;   % expected return on capital (authors' definition)

% option value of default of levered banks, weighted by assets (Figure 9, right)
ovd = zeros(T, 6);
if strcmp(shock, 'mp')
    for t = 2:T
        for c = 1:6
            ovd(t, c) = optval(K(t,c), aL(t,c), Klev(t,c), 1/qf(t,c), mu, p);
        end
    end
end

r = 2:T;                                 % drop the year before the shock
dpct = @(x) 100*(x(r, 2:2:6)./x(r, 1:2:5) - 1);          % percent change, shock minus no shock
dbp  = @(x) 1e4*(x(r, 2:2:6) - x(r, 1:2:5));              % basis points
irf.Y    = dpct(Y);
irf.aL   = dpct(aL);
irf.lev  = dpct(Klev./oL);               % leverage of levered banks
irf.levT = dpct(K/omega);                % total leverage: all capital over all equity
irf.RF   = dbp(1./qf);                   % funding rate R^F
irf.prem = dbp(eRk - 1./qd);             % expected return on capital minus the deposit rate
irf.ovd  = dpct(ovd);
end

function v = optval(K, aL, Klev, Rf, Ze, p)
% Asset-weighted option value of default: expected payoff with limited liability
% minus expected payoff without it, averaged over levered banks with weights k_i/K_lev
A    = p.theta*Ze*K^(p.theta - 1);
Finv = @(a) exp(p.mu2 + p.sig2*norminv((a - p.zeta)/(1 - p.zeta)));
k    = @(a) p.omega*(Rf - 1)./((Rf - 1) - (A*Finv(a) - p.delta));   % Eq. (21): omega r^F/(r^F - r^alpha)
ERk  = 1 - p.delta + (1 - p.zeta)*A;    % Eq. (6), as in the authors' code and their Figure 9
f = @(a) arrayfun(@(x) k(x)/Klev/p.abar*(levered(k(x)) - (k(x)*(ERk - Rf) + p.omega*Rf)), a);
v = integral(f, aL, p.abar, 'RelTol', 1e-8);

    function val = levered(kk)
        % expected payoff with limited liability, Eq. (27) left side (Black-Scholes form)
        c = kk*(Rf - 1 + p.delta) - p.omega*Rf; B = kk*A;
        if c <= 0
            v1 = B*exp(p.mu2 + p.sig2^2/2) - c;
        else
            ls = log(c/B);
            v1 = B*exp(p.mu2 + p.sig2^2/2)*normcdf((p.mu2 + p.sig2^2 - ls)/p.sig2) - c*normcdf((p.mu2 - ls)/p.sig2);
        end
        val = p.zeta*max(0, kk*(1 - p.delta) - (kk - p.omega)*Rf) + (1 - p.zeta)*v1;
    end
end
