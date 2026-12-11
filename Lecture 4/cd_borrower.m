% Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026
%
function b = cd_borrower(r, p)
% Borrowers of Corbae and D'Erasmo (2021), Section 4.1, at loan rate r.
% A borrower who runs a project chooses its risk R to maximize the expected
% payoff E[p(R, z') (z' R - r) | z], Table I and Eq. (12): limited liability, so
% after a failure the borrower gets zero. One R for each current state z.
% Returns, for each z (rows) and z' (columns):
%   b.R    risk chosen by the borrower
%   b.ps   success probability p(R, z')
%   b.ret  bank return per unit of loans, p r - (1 - p) lambda, as in Eq. (4)
%   b.def  expected default frequency, E[1 - p | z]
psucc = @(R, zp) 0.5*erfc(-(p.psi0*zp - p.psi1*R.^p.psi2)/(p.sige*sqrt(2)));   % p(R, z'), Section 5.1
b.R = zeros(p.Nz, 1); b.ps = zeros(p.Nz); b.def = zeros(p.Nz, 1);
for i = 1:p.Nz
    payoff = @(R) -p.Pz(i, :)*(psucc(R, p.zgrid).*(p.zgrid*R - r));   % minus expected payoff
    Rg = linspace(1e-4, 0.5, 5001);                                      % coarse grid search first:
    [~, j] = min(arrayfun(payoff, Rg));                                  % the payoff is flat at zero for very risky projects
    b.R(i) = fminbnd(payoff, Rg(max(j-1, 1)), Rg(min(j+1, end)), optimset('TolX', 1e-12));
    b.ps(i, :) = psucc(b.R(i), p.zgrid)';
    b.def(i) = 1 - p.Pz(i, :)*b.ps(i, :)';
end
b.ret = b.ps*r - (1 - b.ps)*p.lam;
end
