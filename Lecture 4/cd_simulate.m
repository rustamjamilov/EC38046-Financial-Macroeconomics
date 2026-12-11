% Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026
%
function sim = cd_simulate(s, zpath, Nb)
% Simulates a panel of fringe banks under the solution s of cd_bank and a path of
% aggregate states zpath (indices). Partial equilibrium: the loan rate is fixed, and
% every bank that exits is replaced by an entrant with equity k_e (Eq. 35) and
% deposit capacity drawn from the stationary distribution, so the number of
% banks is constant. Policies are interpolated linearly in equity k. Nb: number of banks.
p = s.p; b = s.b;
T = numel(zpath);
rng(1);                                      % same draws every run
k = s.ke*ones(Nb, 1);                        % start from entrants
id = randsample_(p.dstat, Nb);
sim.exit = zeros(T, 1); sim.def = zeros(T, 1);
sim.cr = zeros(T, 1); sim.loans = zeros(T, 1); sim.div = zeros(T, 1); sim.iss = zeros(T, 1);
sim.crall = [];
for t = 1:T
    iz = zpath(t);
    % stage 4: choices, by interpolation in k
    l = zeros(Nb, 1); n = zeros(Nb, 1); pay = zeros(Nb, 1);
    for j = 1:p.Nd
        w = id == j;
        l(w) = interp1(p.kgrid, s.l(:, j, iz), k(w), 'linear', 'extrap');
        n(w) = interp1(p.kgrid, s.n(:, j, iz), k(w), 'linear', 'extrap');
        pay(w) = interp1(p.kgrid, s.pay(:, j, iz), k(w), 'linear', 'extrap');
    end
    d = p.dgrid(id);
    A = max(n + d - l, 0);                    % cash and securities, Eq. (27)
    % next period: aggregate state, cash flow and equity, Eqs. (4)-(5)
    if t < T, jz = zpath(t + 1); else, jz = iz; end
    kp = n + b.ret(iz, jz)*l + p.rA*A - p.rD*d;
    % exit: capital requirement fails, Eq. (28), or exit value is higher, Eq. (32)
    stay = kp >= p.phi*l;
    Ev = zeros(Nb, 1);
    for j = 1:p.Nd
        w = id == j;
        Ev(w) = interp1(p.kgrid, s.EVd(:, j, jz), kp(w), 'linear', 'extrap');
    end
    stay = stay & (Ev >= max(0, kp - p.xi*l));
    % statistics for period t
    assets = l + A;
    sim.cr(t) = sum(kp(stay))/sum(l(stay));                   % capital ratio k'/l' of survivors, Eq. (28)
    sim.loans(t) = mean(l);                                   % loans per bank
    sim.div(t) = sum(max(pay, 0))/sum(assets);                % dividends over assets
    sim.iss(t) = sum(max(-pay, 0))/sum(assets);               % equity issuance over assets
    sim.exit(t) = mean(~stay);                                % exit rate
    sim.def(t) = 1 - b.ps(iz, jz);                            % loan default frequency
    if t > 100, sim.crall = [sim.crall; kp(stay)./l(stay)]; end %#ok<AGROW>
    % next period's banks: survivors keep k', exits are replaced by entrants
    k = kp; k(~stay) = s.ke;
    u = rand(Nb, 1);
    idn = id;
    for j = 1:p.Nd
        w = id == j;
        idn(w) = 1 + sum(u(w) > cumsum(p.Pd(j, :)), 2);       % delta' given delta
    end
    idn(~stay) = randsample_(p.dstat, sum(~stay));
    id = idn;
end
sim.z = zpath;
end

function i = randsample_(pr, N)
% N draws from the discrete distribution pr
u = rand(N, 1); i = 1 + sum(u > cumsum(pr(:))', 2);
end
