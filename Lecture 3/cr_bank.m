% Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026
%
function eq = cr_bank(R, Ze, p)
% Financial market equilibrium of Coimbra and Rey (2024), Section 3.3, for a
% given gross deposit rate R = 1 + r^D and expected productivity Ze.
% Unknowns: the aggregate capital stock K and the cutoff alpha^L.
%   alpha^L : the marginal levered bank is indifferent between levering up and
%             investing only its equity in capital, Eq. (27)
%   K       : capital demanded by levered and safe banks equals K, Eq. (30)
% Returns a struct with K, alpha^L, alpha^N, the leverage function lev(alpha)
% of levered banks, Eq. (21), and the expected return on capital E[R^K].

rD = R - 1;                                                  % net deposit rate r^D
A  = @(K) p.theta*Ze*K.^(p.theta - 1);                       % theta*Ze*K^(theta-1), the marginal product before the shock
Finv = @(a) exp(p.mu2 + p.sig2*norminv((a - p.zeta)/(1 - p.zeta)));   % F^{-1}((alpha - zeta)/(1 - zeta)), quantile of exp(e)
ra = @(a, K) A(K).*Finv(a) - p.delta;                        % r^alpha: the return on capital at which the return on equity is zero, Eq. (22)
k  = @(a, K) p.omega*rD./(rD - ra(a, K));                    % assets of a levered bank at its VaR constraint, Eq. (21)
if p.published
    ERk = @(K) 1 - p.delta + (1 - p.zeta)*A(K);              % E[R^K], Eq. (6), as in the paper and the authors' code
else
    ERk = @(K) 1 - p.delta + A(K);                           % zeta*(1-delta) + (1-zeta)*(A*E[exp(e)] + 1-delta), with E[exp(e)] = 1/(1-zeta)
end
aN = @(K) min(p.abar, max(p.alow, ...
    p.zeta + (1 - p.zeta)*logncdf(p.delta./A(K), p.mu2, p.sig2)));   % marginal safe bank, Eq. (29)

% Smallest K: below Klow the bank with the loosest constraint, alpha = abar,
% would have infinite leverage (r^alpha >= r^D in Eq. (21)).
Klow = (p.theta*Ze*Finv(p.abar)/(rD + p.delta))^(1/(1 - p.theta));

% Market clearing, Eq. (30): find K, solving for the cutoff alpha^L(K) at each K
mc = @(K) supply(K) - K;
K  = fzero(mc, [Klow*(1 + 1e-9), 50*Klow], optimset('TolX', 1e-12));   % K just above Klow keeps every leverage finite
aL = cutoff(K);

eq.R = R; eq.Ze = Ze; eq.K = K; eq.aL = aL; eq.aN = aN(K);
eq.ERk = ERk(K);
eq.lev = @(a) k(a, K)/p.omega;                               % leverage lambda = k/omega of a levered bank, Eq. (21)
eq.levav = (K - (aL - eq.aN)*p.omega/p.abar)/((p.abar - aL)*p.omega/p.abar);   % assets over equity of all levered banks
eq.ra = @(a) ra(a, K);
eq.gap = @(a) levered(a, K) - p.omega*ERk(K);                % payoff of levering up minus payoff of staying safe, Eq. (26)

    function Ks = supply(K)
        % Right-hand side of Eq. (30) at a given K
        a = cutoff(K);
        Ks = integral(@(x) k(x, K), a, p.abar, 'RelTol', 1e-10)/p.abar ...   % levered banks, density 1/abar
            + (a - aN(K))*p.omega/p.abar;                                    % safe banks invest their equity omega
    end

    function a = cutoff(K)
        % Cutoff alpha^L at a given K: the levered payoff, Eq. (27) left side,
        % equals the safe payoff omega*E[R^K]. At alpha^N the two are equal
        % (leverage is one). If E[R^K] >= R, levering a little more pays, so
        % every bank above alpha^N levers up. If E[R^K] < R, levering pays only
        % through the option value of default, which needs high leverage.
        a0 = aN(K);
        if ERk(K) >= R, a = a0; return; end      % E[R^K] >= R: every bank above alpha^N levers up
        gap = @(x) levered(x, K) - p.omega*ERk(K);   % Eq. (26): positive if levering up is better
        x = linspace(a0 + 1e-8, p.abar, 400);
        g = arrayfun(gap, x);
        i = find(g(1:end-1) < 0 & g(2:end) >= 0, 1, 'last');   % last crossing from below
        if isempty(i), a = p.abar; return; end                 % nobody levers up
        a = fzero(gap, [x(i) x(i+1)], optimset('TolX', 1e-14));
    end

    function v = levered(a, K)
        % Expected payoff of a levered bank with VaR parameter a, Eq. (27) left side.
        % Net cash flow k*R^K - (k - omega)*R, floored at zero by limited liability.
        kk = k(a, K);
        c  = kk*(R - 1 + p.delta) - p.omega*R;   % cash flow = kk*A*exp(e) - c without the idiosyncratic shock
        B  = kk*A(K);
        if c <= 0                                % never defaults without the idiosyncratic shock
            v1 = B*exp(p.mu2 + p.sig2^2/2) - c;
        else                                     % default below e* = c/B: Black-Scholes formula for a call on exp(e)
            ls = log(c/B);
            v1 = B*exp(p.mu2 + p.sig2^2/2)*normcdf((p.mu2 + p.sig2^2 - ls)/p.sig2) ...
                - c*normcdf((p.mu2 - ls)/p.sig2);
        end
        v0 = max(0, kk*(1 - p.delta) - (kk - p.omega)*R);   % idiosyncratic shock: capital produces nothing
        v  = p.zeta*v0 + (1 - p.zeta)*v1;
    end
end
