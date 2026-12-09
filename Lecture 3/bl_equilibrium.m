% Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026
%
function eq = bl_equilibrium(theta, p)
% Competitive equilibrium of the two-period model of Begenau and Landvoigt (2022),
% Section 3, with the payoff shocks rho_j ~ Uniform[0,1] of Assumption 2.
% With uniform shocks: default probability F(L) = L, rho^+ = (1+L)/2, and the
% expected dividend per unit of capital is (1 - F(L))(rho^+ - L) = (1 - L)^2/2.
% Unknowns: S-bank share of capital K_S and S-bank leverage L_S.
%   C-banks: the capital requirement (3.16) binds, L_C = E(rho_C)(1 - theta) = (1 - theta)/2
%   S-banks: leverage trades off liquidity against default, L_S f_S(L_S) = psi*H_S, so L_S = psi*H_S
%   capital market (3.26): with L_S = psi*H_S, it becomes (L_S^2 - L_C^2)/2 = psi*L_C*H_C
% Returns K_S, L_S, L_C, the liquidity wedge m of Eq. (3.27), household welfare and A_S/A_C.

LC = (1 - theta)/2;
[H, HS, HC] = liquidity(p);
k  = linspace(1e-6, 1 - 1e-6, 2000);                     % grid of K_S to bracket the root
r  = arrayfun(@(K) resid(K), k);
i  = find(r(1:end-1) > 0 & r(2:end) <= 0, 1);            % capital market clears here
KS = fzero(@resid, [k(i) k(i+1)], optimset('TolX', 1e-14));
LS = sleverage(KS);
AS = LS*KS; AC = LC*(1 - KS);                            % deposits A_j = L_j K_j

eq.theta = theta; eq.KS = KS; eq.LS = LS; eq.LC = LC; eq.AS = AS; eq.AC = AC;
eq.m = LC/(p.psi*HC(AS, AC)) - 1;                        % Eq. (3.27): L_C f_C(L_C) = (1+m) psi H_C, f_C = 1
eq.W = welfare(KS, LS, LC, p);                           % Eq. (3.20), the planner's objective at the equilibrium allocation
eq.prem_S = p.psi*HS(AS, AC); eq.prem_C = p.psi*HC(AS, AC);   % liquidity premia psi*H_j in the deposit prices (3.22)-(3.23)

    function L = sleverage(KS)
        % S-bank leverage given K_S: L_S = psi*H_S(L_S K_S, L_C (1 - K_S)), at most 1
        g = @(L) L - p.psi*HS(L*KS, LC*(1 - KS));
        if g(1) <= 0, L = 1; else, L = fzero(g, [1e-12 1]); end
    end

    function x = resid(KS)
        % Capital market condition (3.26), simplified with L_S = psi*H_S
        L = sleverage(KS);
        x = (L^2 - LC^2)/2 - p.psi*LC*HC(L*KS, LC*(1 - KS));
    end
end

function W = welfare(KS, LS, LC, p)
% Household welfare (3.20): expected payoff net of default losses plus liquidity utility
H = liquidity(p);
W = KS*(1 - LS^2)/2 + (1 - KS)*(1 - LC^2)/2 + p.psi*H(LS*KS, LC*(1 - KS));
end

function [H, HS, HC] = liquidity(p)
% Liquidity utility (3.19), H = X^((1-gamma_H)/eps)/(1 - gamma_H), X = alpha*A_S^eps + (1-alpha)*A_C^eps,
% and its partial derivatives H_S and H_C
X  = @(AS, AC) p.alpha*AS.^p.eps + (1 - p.alpha)*AC.^p.eps;
e  = (1 - p.gH)/p.eps;
H  = @(AS, AC) X(AS, AC).^e/(1 - p.gH);
HS = @(AS, AC) p.alpha*AS.^(p.eps - 1).*X(AS, AC).^(e - 1);
HC = @(AS, AC) (1 - p.alpha)*AC.^(p.eps - 1).*X(AS, AC).^(e - 1);
end
