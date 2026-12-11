% Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026
%
function make_cd_figures()
% Fringe banks of Corbae and D'Erasmo (2021) in partial equilibrium: the loan rate
% is given. Our figures and numbers for the slides. One JPG per panel in ./figures.
% Solid red: capital requirement 4% (Basel II, the paper's benchmark).
% Dashed black: 8.5% (Basel III, Section 7.1).
if ~exist(fullfile(pwd, 'figures'), 'dir'), mkdir(fullfile(pwd, 'figures')); end
p0 = cd_params();
phis = [0.04 0.085];
glab = {'Requirement 4\%', 'Requirement 8.5\%'};
two = [640 520 23];

% Aggregate states for the simulations: one path, used for every case
rng(7); T = 600; z = zeros(T, 1); z(1) = 3;
for t = 2:T, z(t) = 1 + sum(rand > cumsum(p0.Pz(z(t-1), :))); end
w = 101:T;                                   % drop the first 100 years

% 1. Borrowers: risk and default against the loan rate, Section 4.1
rg = linspace(0.02, 0.08, 61);
def = zeros(numel(rg), 2);
for i = 1:numel(rg)
    b = cd_borrower(rg(i), p0);
    def(i, :) = 100*(1 - b.ps(3, [3 1]));   % this year median z; next year median or crisis z
end
zlab = {'Median $z''$', 'Crisis $z''$'};
lines_(100*rg, {def(:, 1), def(:, 2)}, 'Loan rate $r^c$, \%', 'Default frequency next year, \%', two, 'CD_default.jpg', zlab, 'northwest', 100*p0.rc, {'', 'Data $r^c$'});

% 2. Free entry, Eq. (36): the loan rate at which the value of entry is zero
rstar = zeros(1, 2);
for j = 1:2
    p = p0; p.phi = phis(j);
    rstar(j) = fzero(@(r) entryvalue(r, p), [0.046 0.050], optimset('TolX', 1e-6));
end

% 3. Policies and the distribution of capital ratios at the free-entry loan rate
S = cell(1, 2); SIM = cell(1, 2);
for j = 1:2
    p = p0; p.phi = phis(j); p.rc = rstar(j);
    S{j} = cd_bank(p); SIM{j} = cd_simulate(S{j}, z, 20000);
end
% payout against equity, for the bank with median deposits in the median state,
% both at the free-entry loan rate of the 4% requirement (the same prices)
p = p0; p.phi = phis(2); p.rc = rstar(1); s2 = cd_bank(p);
kk = p0.kgrid <= 0.04;
lines_(100*p0.kgrid(kk), {100*S{1}.pay(kk, 3, 3), 100*s2.pay(kk, 3, 3)}, 'Equity $k$, $\times 100$', ...
    'Payout $\mathcal{D}-e$, $\times 100$', two, 'CD_payout.jpg', glab, 'southeast', [], {}, 0);
% distribution of capital ratios k'/l', Eq. (28)
edges = 0:1:30; xc = edges(1:end-1) + 0.5;
h = cell(1, 2);
for j = 1:2, h{j} = 100*histcounts(100*SIM{j}.crall, edges, 'Normalization', 'probability'); end
lines_(xc, h, 'Capital ratio $k''/\ell''$, \%', 'Share of banks, \%', two, 'CD_crdist.jpg', glab, 'northeast');

% 4. Loan supply of the fringe and exit against the loan rate
rr = 0.044:0.002:0.060;
Ls = zeros(numel(rr), 2); X = zeros(numel(rr), 2);
for j = 1:2
    for i = 1:numel(rr)
        p = p0; p.phi = phis(j); p.rc = rr(i);
        s = cd_bank(p); sm = cd_simulate(s, z(1:300), 10000);
        Ls(i, j) = mean(sm.loans(101:300)); X(i, j) = 100*mean(sm.exit(101:300));
        fprintf('.');
    end
end
lines_(100*rr, {Ls(:, 1), Ls(:, 2)}, 'Loan rate $r^c$, \%', 'Loans per fringe bank', two, 'CD_supply.jpg', glab, 'southeast');
lines_(100*rr, {X(:, 1), X(:, 2)}, 'Loan rate $r^c$, \%', 'Exit rate, \%', two, 'CD_exit.jpg', glab, 'northeast');

% numbers quoted in the slides
fprintf('\nCorbae and D''Erasmo, fringe banks in partial equilibrium:\n');
b = cd_borrower(p0.rc, p0);
fprintf('  data loan rate %.2f%%: risk R %.4f, default frequency %.2f%% (next year median z), %.2f%% (next year crisis z)\n', ...
    100*p0.rc, b.R(3), 100*(1 - b.ps(3, 3)), 100*(1 - b.ps(3, 1)));
for j = 1:2
    sm = SIM{j}; s = S{j};
    fprintf('  requirement %.1f%%: free-entry loan rate %.3f%%, entrant equity %.4f, default frequency %.2f%%\n', 100*phis(j), 100*rstar(j), s.ke, 100*mean(sm.def(w)));
    fprintf('    capital ratio %.2f%% (median %.2f%%, 5th pct %.2f%%), loans per bank %.4f, dividends/assets %.2f%%, equity issued/assets %.3f%%, exit %.2f%%\n', ...
        100*mean(sm.cr(w)), 100*median(sm.crall), 100*prctile(sm.crall, 5), mean(sm.loans(w)), 100*mean(sm.div(w)), 100*mean(sm.iss(w)), 100*mean(sm.exit(w)));
    p = p0; p.phi = phis(j); p.rc = p0.rc; sd = cd_bank(p);
    fprintf('    at the data loan rate: value of entry %.4f (positive: entry would lower the loan rate)\n', sd.Ve);
end
fprintf('  Basel III raises the free-entry loan rate by %.1f basis points\n', 1e4*(rstar(2) - rstar(1)));
i0 = find(X(:, 1) > 0.5, 1, 'last');
fprintf('  exit above 0.5%% only for loan rates up to %.1f%% (4%% requirement)\n', 100*rr(i0));
end

function v = entryvalue(r, p)
p.rc = r; s = cd_bank(p); v = s.Ve;
end

function lines_(x, ys, xlab, ylab, sz, fname, leg, loc, vx, vlab, hz)
% Lines: solid red, dashed black. Optional: dashed grey vertical line at vx with
% labels vlab{1} (left) and vlab{2} (right); thin horizontal line at hz.
styles = {{'-', [0.48 0.07 0.07], 3.5}, {'--', [0 0 0], 3}};
f = figure('Visible', 'off', 'Units', 'pixels', 'Position', [100 100 sz(1) sz(2)], 'Color', 'w');
ax = axes(f); hold(ax, 'on');
if nargin > 10, plot(ax, [x(1) x(end)], [hz hz], '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 1); end
h = gobjects(1, numel(ys));
for j = numel(ys):-1:1
    st = styles{j};
    h(j) = plot(ax, x, ys{j}, st{1}, 'Color', st{2}, 'LineWidth', st{3});
end
legend(ax, h, leg, 'Location', loc, 'Interpreter', 'latex', 'Box', 'off', 'FontSize', sz(3) - 2);
set(ax, 'FontSize', sz(3), 'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 1);
xlim(ax, [x(1) x(end)]);
xlabel(ax, xlab, 'Interpreter', 'latex', 'FontSize', sz(3));
ylabel(ax, ylab, 'Interpreter', 'latex', 'FontSize', sz(3));
yl = ylim(ax); pad = 0.05*(yl(2) - yl(1)); ylim(ax, [yl(1) - pad, yl(2) + pad]);
if nargin > 8 && ~isempty(vx)
    yl = ylim(ax); yt = yl(1) + 0.9*(yl(2) - yl(1));
    plot(ax, [vx vx], yl, '--', 'Color', [0.45 0.45 0.45], 'LineWidth', 2, 'HandleVisibility', 'off');
    text(ax, vx, yt, ['  ' vlab{2}], 'HorizontalAlignment', 'left', 'Interpreter', 'latex', 'FontSize', sz(3) - 3);
    ylim(ax, yl);
end
print(f, fullfile(pwd, 'figures', fname), '-djpeg', '-r300');
close(f);
end
