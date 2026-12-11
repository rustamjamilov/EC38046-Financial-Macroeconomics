% Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026
%
function s = cd_bank(p)
% Problem of a fringe bank in Corbae and D'Erasmo (2021), Eq. (25), in partial
% equilibrium: the loan rate p.rc is given and the same in all aggregate states.
%
% State at stage 4: equity k, deposit capacity delta, productivity z.
% Choices: loans l', and net worth n = l' + A' - d' (Eq. 27), which
% pins down cash and securities A' = n + d' - l' >= 0. Deposits are at capacity,
% d' = delta, because r^A > r^D (Section 5.1). Payout D - e follows from the
% budget constraint, Eq. (26):
%   n = k - kappa - c(l') - D + e - zeta(e, z)
% with dividends 0 <= D <= E[pi'] and equity issuance e >= 0 at cost zeta(e, z).
% Next period, after z': cash flow pi', Eq. (4), and equity k' = n + pi', Eq. (5).
% The bank exits if k' < phi l' (capital requirement, Eq. 28) or if it prefers
% the exit value max(0, k' - xi l'), Eq. (32).
%
% Returns the value V(k, delta, z), policies, and everything the simulation needs.

b = cd_borrower(p.rc, p);                    % borrower risk and bank loan returns, by z and z'
Nk = p.Nk; Nl = p.Nl; Nn = p.Nn; Nd = p.Nd; Nz = p.Nz;
k = p.kgrid; l = p.lgrid; n = p.ngrid; d = p.dgrid;
gb = p.gam*p.betaH;                          % manager's effective discount factor, Eq. (9)

% Next-period equity k'(l', n, delta, z, z') and what goes with it
[L, N] = ndgrid(l, n);                       % Nl x Nn
Kp = zeros(Nl, Nn, Nd, Nz, Nz); Ep = zeros(Nl, Nn, Nd, Nz);
for id = 1:Nd
    A = N + d(id) - L;                       % cash and securities, balance sheet Eq. (27)
    for iz = 1:Nz
        for jz = 1:Nz
            pip = b.ret(iz, jz)*L + p.rA*A - p.rD*d(id);  % cash flow, Eq. (4)
            Kp(:, :, id, iz, jz) = N + pip;               % equity, Eq. (5)
            Ep(:, :, id, iz) = Ep(:, :, id, iz) + p.Pz(iz, jz)*pip;   % expected cash flow
        end
    end
end
Afeas = (N + reshape(d, 1, 1, Nd) - L) >= 0;            % A' >= 0, Nl x Nn x Nd
CRok = Kp >= p.phi*L + p.wA*(N + reshape(d, 1, 1, Nd) - L);   % capital requirement, Eq. (28)
Xv = max(0, Kp - p.xi*L);                     % exit, Eq. (32)
% k' does not change across iterations: precompute where it falls on the k grid,
% for linear interpolation (and extrapolation) of the value in k
lo = discretize(Kp, [-inf; k(2:end-1); inf]);           % k(lo) <= k' < k(lo+1)
wt = (Kp - k(lo))./(k(lo + 1) - k(lo));
[~, ~, Did, ~, Jz] = ndgrid(1:Nl, 1:Nn, 1:Nd, 1:Nz, 1:Nz);
ix = lo + Nk*(Did - 1) + Nk*Nd*(Jz - 1);                % index into E(k, delta, z')
clear Did Jz
Pz5 = reshape(p.Pz, 1, 1, 1, Nz, Nz);                   % P(z' | z)

% Payout D - e for each (k, l', n): internal funds after costs, and what must be raised
m = k - p.kap - (p.c0*l' + p.c1*l'.^2);      % Nk x Nl
x = reshape(n, 1, 1, Nn) - m;                % funds the bank needs to raise, Nk x Nl x Nn

% Value function iteration with policy-evaluation steps (Howard)
V = repmat(max(k - p.kap, 0), 1, Nd, Nz);    % initial guess, Nk x Nd x Nz
pol = ones(Nk, Nd, Nz); Fpol = zeros(Nk, Nd, Nz);
[~, Id, Iz] = ndgrid(1:Nk, 1:Nd, 1:Nz);
PzQ = p.Pz(Iz(:), :);
for it = 1:200
    W = contval(V);
    Vnew = zeros(Nk, Nd, Nz);
    for iz = 1:Nz
        for id = 1:Nd
            Wv = reshape(W(:, :, id, iz), 1, []);
            [vmax, imax] = max(payout(iz, id) + gb*Wv, [], 2);  % Eq. (25)
            Vnew(:, id, iz) = vmax; pol(:, id, iz) = imax;
            Fpol(:, id, iz) = Vnew(:, id, iz) - gb*Wv(pol(:, id, iz))';   % payout at the policy
        end
    end
    dV = max(abs(Vnew(:) - V(:)));
    V = Vnew;
    if dV < 1e-9, break; end
    % evaluate the current policy: only k' at the chosen (l', n) is needed
    base = pol(:) + Nl*Nn*(Id(:) - 1) + Nl*Nn*Nd*(Iz(:) - 1);   % index of (l', n, delta, z)
    Q = base + Nl*Nn*Nd*Nz*(0:Nz - 1);                          % ... and z', Nk*Nd*Nz x Nz
    for h = 1:100
        E = evd(V);
        Ek = E(ix(Q)).*(1 - wt(Q)) + E(ix(Q) + 1).*wt(Q);
        c = Xv(Q); st = CRok(Q);
        c(st) = max(c(st), Ek(st));
        V = reshape(Fpol(:) + gb*sum(PzQ.*c, 2), Nk, Nd, Nz);
    end
end
s.iter = it; s.dV = dV;

% Policies
[il, in] = ind2sub([Nl Nn], pol);
s.l = l(il); s.n = n(in);                    % loans and net worth, Nk x Nd x Nz
s.pay = Fpol;                                % dividends minus equity issued
s.V = V; s.b = b; s.p = p;
s.EVd = evd(V);                              % E over delta' of V, given delta: Nk x Nd x Nz'

% Entry, Eq. (35): an entrant pays the entry cost Upsilon and its initial equity k_e,
% both raised at the issuance cost zeta, and draws delta from the stationary
% distribution. Value of entry at median productivity.
iz = 3; sz = (p.zG/p.zgrid(iz))^p.zetaz;
ce = k + p.Ups;                              % k_e + Upsilon
Ve = -ce.*(1 + sz*(p.zeta0*ce + p.zeta1*ce.^2)) + squeeze(V(:, :, iz))*p.dstat;
[s.Ve, ie] = max(Ve); s.ke = k(ie);

    function f = payout(iz, id)
        % payout D - e for all (k, l', n) in state (delta, z), -inf where not feasible.
        % Equity issuance: e - zeta(e, z) = x, with zeta = (zeta0 e + zeta1 e^2)(z_G/z)^zeta_z
        sz = (p.zG/p.zgrid(iz))^p.zetaz;     % equity is dearer in bad times
        aq = sz*p.zeta1; bq = 1 - sz*p.zeta0;
        disc = bq^2 - 4*aq*max(x, 0);
        e = (bq - sqrt(max(disc, 0)))/(2*aq); % equity issued, smaller root
        f = -x;                              % dividends when x <= 0
        f(x > 0) = -e(x > 0);                % equity issuance when x > 0
        cap = reshape(max(Ep(:, :, id, iz), 0), 1, Nl, Nn);   % dividends at most E[pi']
        ok = ~(x > 0 & disc < 0) & reshape(Afeas(:, :, id), 1, Nl, Nn) & (x > 0 | -x <= cap + 1e-12);
        f(~ok) = -inf;
        f = reshape(f, Nk, Nl*Nn);
    end

    function E = evd(V)
        % expected value over delta' for each current delta: E(k, delta, z')
        E = zeros(Nk, Nd, Nz);
        for jz = 1:Nz, E(:, :, jz) = V(:, :, jz)*p.Pd'; end
    end

    function W = contval(V)
        % continuation value W(l', n, delta, z) before z' is drawn: in each z' the bank
        % exits if the capital requirement fails or if exit is worth more
        E = evd(V);
        Ek = E(ix).*(1 - wt) + E(ix + 1).*wt;           % E over delta' of V(k', delta', z')
        c = Xv;
        c(CRok) = max(Xv(CRok), Ek(CRok));            % stay or exit
        W = sum(Pz5.*c, 5);                           % over z'
    end
end
