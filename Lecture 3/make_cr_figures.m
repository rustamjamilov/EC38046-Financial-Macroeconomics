% Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026
%
function make_cr_figures(p)
% Partial equilibrium of Coimbra and Rey (2024), Section 4: the deposit rate is
% given. One JPG per panel in ./figures. Solid red: low interest rate (or low
% productivity in Figure 6). Dashed black: medium. Dash-dot grey: high.
%   Figure 5: leverage across banks, for three deposit rates
%   Figure 6: cutoff alpha^L, capital K and skewness of leverage against the deposit rate
%   Figure 7: a 100 basis point fall in the deposit rate, for three target rates

outdir = fullfile(pwd, 'figures');
if ~exist(outdir, 'dir'), mkdir(outdir); end
two = [640 520 23]; three = [520 430 22];   % canvas width, height (pixels) and font size for two- and three-column grids
Zmed = exp(p.mu2);                          % Ze at the middle node of the authors' grid, about 1.0097 (the general equilibrium steady state uses 1/(1 - zeta) = 1.0101)
Zall = exp(p.mu2 + [-0.0465 0 0.0465]);     % low, medium, high Ze (nodes 3, 4, 5 of the authors' 7-node grid)

% Figure 6: equilibrium on a grid of deposit rates, for three productivity levels
rD = linspace(0.005, 0.11, 80);             % deposit rates r^D, as in the authors' grid
[aL, K, sk] = deal(zeros(3, numel(rD)));
for j = 1:3
    for i = 1:numel(rD)
        e = cr_bank(1 + rD(i), Zall(j), p);
        aL(j, i) = e.aL; K(j, i) = e.K;
        a = linspace(e.aL, p.abar, 1000);   % levered banks, equally spaced in alpha (G is uniform)
        sk(j, i) = skewness(e.lev(a));      % skewness of leverage across levered banks
    end
end
zlab = {'Low $Z^e$', 'Medium $Z^e$', 'High $Z^e$'};   % legend labels: expected productivity
panel(100*rD, {aL(1,:), aL(2,:), aL(3,:)}, 'Deposit rate $r^D$, \%', 'Cutoff $\alpha^L$', three, 'CR_cutoff_rate.jpg', zlab, 'southeast');
panel(100*rD, {K(1,:), K(2,:), K(3,:)},    'Deposit rate $r^D$, \%', 'Capital $K$', three, 'CR_capital_rate.jpg', zlab, 'northeast');
panel(100*rD, {sk(1,:), sk(2,:), sk(3,:)}, 'Deposit rate $r^D$, \%', 'Skewness of leverage', three, 'CR_skewness_rate.jpg', zlab, 'best');

% Figure 5: medium rate at the bottom of the U in alpha^L; high and low rates
% around it, as in the authors' code (bond price 1/R lower by 0.015, higher by 0.005)
rmin = fminbnd(@(r) cutoffat(1 + r, Zmed, p), 0.005, 0.11, optimset('TolX', 1e-8));
q0 = 1/(1 + rmin);
Rs = 1./(q0 + [0.005 0 -0.015]);            % low, medium, high gross deposit rates
for j = 1:3, eqs(j) = cr_bank(Rs(j), Zmed, p); end %#ok<AGROW>
a0 = 0.47;                                   % alpha axis starts here; everyone below is safe or out
xs = cell(1, 3); ys = cell(1, 3);
for j = 1:3
    a = linspace(eqs(j).aL, p.abar, 400);
    xs{j} = [a0, eqs(j).aL, a];             % zero up to the cutoff, then the jump to the constraint
    ys{j} = [0, 0, eqs(j).lev(a) - 1];      % leverage minus one: zero for safe banks
end
rlab = arrayfun(@(R) sprintf('$r^D=%.2f\\%%$', 100*(R - 1)), Rs, 'UniformOutput', false);   % legend labels: low, medium, high deposit rate
panelxy(xs, ys, 'VaR parameter $\alpha^i$', 'Leverage $\lambda_{it}-1$', two, 'CR_leverage_alpha.jpg', [a0 p.abar], true, rlab);   % no leverage numbers, as in the paper

% Figure 5, right: mean leverage by decile of assets among levered banks, low and high rate
dec = zeros(2, 10); jj = [1 3];            % jj: low and high rate
for m = 1:2
    e = eqs(jj(m));
    a = linspace(e.aL, p.abar, 10001); a = a(1:end-1) + diff(a(1:2))/2;   % midpoints: equal mass of banks
    lev = e.lev(a); w = lev;                % assets are proportional to leverage (equity is omega for all)
    cw = cumsum(w)/sum(w);                  % share of levered assets, banks ordered by size
    for d = 1:10
        in = cw > (d - 1)/10 & cw <= d/10;
        dec(m, d) = mean(lev(in));
    end
end
f = figure('Visible', 'off', 'Units', 'pixels', 'Position', [100 100 two(1) two(2)], 'Color', 'w');
ax = axes(f); hold(ax, 'on');
hh = plot(ax, 1:10, dec(2, :), 's', 'MarkerSize', 12, 'MarkerFaceColor', [0.45 0.45 0.45], 'MarkerEdgeColor', [0.45 0.45 0.45]);   % high rate: grey squares, told apart from the red circles by shape, not only by colour
hl = plot(ax, 1:10, dec(1, :), 'o', 'MarkerSize', 11, 'MarkerFaceColor', [0.48 0.07 0.07], 'MarkerEdgeColor', [0.48 0.07 0.07]);   % low rate
legend(ax, [hl hh], rlab([1 3]), 'Location', 'northwest', 'Interpreter', 'latex', 'Box', 'off', 'FontSize', two(3) - 2);
set(ax, 'FontSize', two(3), 'TickLabelInterpreter', 'latex', 'XTick', 1:10, 'YTickLabel', [], 'Box', 'on', 'LineWidth', 1);   % no leverage numbers, as in the paper
xlim(ax, [0.5 10.5]);
xlabel(ax, 'Decile of assets, levered banks', 'Interpreter', 'latex', 'FontSize', two(3));
ylabel(ax, 'Mean leverage $\lambda_{it}$', 'Interpreter', 'latex', 'FontSize', two(3));
print(f, fullfile(outdir, 'CR_leverage_deciles.jpg'), '-djpeg', '-r300'); close(f);

% Figure 7: 100 basis point fall in the deposit rate, R_t = Rbar^(1-rho)*R_{t-1}^rho - 0.01 (Eq. 33)
rho = 0.24; T = 12;                          % persistence of the shock, years shown
Rbar = 1./(1/1.024 + [0.005 0 -0.005]);      % low, medium, high target rates, as in the authors' code
[Y, cut, lv] = deal(zeros(3, T + 1));
for j = 1:3
    b = cr_bank(Rbar(j), Zmed, p);           % no shock
    R = Rbar(j) - 0.01;                      % year 0: rate falls by 100 basis points
    Kprev = b.K;
    for t = 0:T
        e = cr_bank(R, Zmed, p);
        Y(j, t + 1)   = 100*(Kprev^p.theta/b.K^p.theta - 1);   % output Y_t = K_{t-1}^theta: capital chosen last year
        cut(j, t + 1) = 100*(e.aL/b.aL - 1);
        lv(j, t + 1)  = 100*(e.levav/b.levav - 1);
        Kprev = e.K;
        R = Rbar(j)^(1 - rho)*R^rho;         % the rate returns to target
    end
end
tt = -1:T;                                   % year -1: before the shock, zero by construction, as in the paper
tlab = arrayfun(@(R) sprintf('$\\bar{r}^D=%.1f\\%%$', 100*(R - 1)), Rbar, 'UniformOutput', false);   % legend labels: target rates
irfpanel(tt, {[0 Y(1,:)], [0 Y(2,:)], [0 Y(3,:)]},       'Percent', three, 'CR_irf_output.jpg', tlab, 'northeast');
irfpanel(tt, {[0 cut(1,:)], [0 cut(2,:)], [0 cut(3,:)]}, 'Percent', three, 'CR_irf_cutoff.jpg', tlab, 'northeast');
irfpanel(tt, {[0 lv(1,:)], [0 lv(2,:)], [0 lv(3,:)]},    'Percent', three, 'CR_irf_leverage.jpg', tlab, 'northeast');

% numbers quoted in the slides
fprintf('\nCoimbra and Rey, partial equilibrium (published = %d):\n', p.published);
fprintf('  Figure 5 rates r^D: low %.2f%%, medium %.2f%%, high %.2f%%\n', 100*(Rs - 1));
fprintf('  cutoff alpha^L: %.4f / %.4f / %.4f; share of banks levered %.1f / %.1f / %.1f%%\n', ...
    [eqs.aL], 100*(p.abar - [eqs.aL])/p.abar);
fprintf('  K: %.3f / %.3f / %.3f; mean leverage of levered banks %.0f / %.0f / %.0f\n', [eqs.K], [eqs.levav]);
fprintf('  E[R^K] - 1: %.2f / %.2f / %.2f%%\n', 100*([eqs.ERk] - 1));
fprintf('  top decile mean leverage: low rate %.0f, high rate %.0f; bottom decile %.0f / %.0f\n', dec(1,10), dec(2,10), dec(1,1), dec(2,1));
fprintf('  Figure 6: alpha^L is lowest at r^D = %.2f%% (medium productivity)\n', 100*rmin);
fprintf('  Figure 7 targets r^D: low %.2f%%, medium %.2f%%, high %.2f%%\n', 100*(Rbar - 1));
fprintf('  output peak %.2f / %.2f / %.2f%%\n', max(Y, [], 2));
fprintf('  cutoff on impact %+.2f / %+.2f / %+.2f%%\n', cut(:, 1));
fprintf('  leverage of levered banks on impact %+.1f / %+.1f / %+.1f%%\n', lv(:, 1));
end

function a = cutoffat(R, Ze, p)
e = cr_bank(R, Ze, p); a = e.aL;
end

function panel(x, ys, xlab, ylab, sz, fname, leg, loc)
% Lines against x: solid red, dashed black, dash-dot grey (first is drawn on top).
% leg, loc (optional): legend labels and legend location
if nargin < 7, leg = {}; end
if nargin < 8, loc = 'northwest'; end
panelxy(repmat({x}, 1, numel(ys)), ys, xlab, ylab, sz, fname, [min(x) max(x)], false, leg, loc);
end

function panelxy(xs, ys, xlab, ylab, sz, fname, xl, hidey, leg, loc)
% hidey = true removes the numbers on the vertical axis; leg = legend labels, one per line (optional); loc = legend location
if nargin < 10, loc = 'northwest'; end
styles = {{'-', [0.48 0.07 0.07], 3.5}, {'--', [0 0 0], 3}, {'-.', [0.45 0.45 0.45], 3}};   % line style, color, width
f = figure('Visible', 'off', 'Units', 'pixels', 'Position', [100 100 sz(1) sz(2)], 'Color', 'w');
ax = axes(f); hold(ax, 'on');
if any(cellfun(@(y) min(y) < 0, ys)), plot(ax, xl, [0 0], '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 1); end   % zero line
h = gobjects(1, numel(ys));                 % line handles, for the legend
for k = numel(ys):-1:1
    s = styles{k};
    h(k) = plot(ax, xs{k}, ys{k}, s{1}, 'Color', s{2}, 'LineWidth', s{3});
end
if nargin > 8 && ~isempty(leg)
    legend(ax, h, leg, 'Location', loc, 'Interpreter', 'latex', 'Box', 'off', 'FontSize', sz(3) - 2);
end
set(ax, 'FontSize', sz(3), 'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 1);
xlim(ax, xl);
if nargin > 7 && hidey, set(ax, 'YTickLabel', []); end
xlabel(ax, xlab, 'Interpreter', 'latex', 'FontSize', sz(3));
ylabel(ax, ylab, 'Interpreter', 'latex', 'FontSize', sz(3));
yl = ylim(ax); pad = 0.05*(yl(2) - yl(1)); ylim(ax, [yl(1) - pad, yl(2) + pad]);
print(f, fullfile(pwd, 'figures', fname), '-djpeg', '-r300');
close(f);
end

function irfpanel(t, ys, ylab, sz, fname, leg, loc)
% Impulse responses in years after the shock; leg, loc (optional): legend labels and location
styles = {{'-', [0.48 0.07 0.07], 3.5}, {'--', [0 0 0], 3}, {'-.', [0.45 0.45 0.45], 3}};
f = figure('Visible', 'off', 'Units', 'pixels', 'Position', [100 100 sz(1) sz(2)], 'Color', 'w');
ax = axes(f); hold(ax, 'on');
plot(ax, t, zeros(size(t)), '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 1);
h = gobjects(1, numel(ys));                 % line handles, for the legend
for k = numel(ys):-1:1
    s = styles{k};
    h(k) = plot(ax, t, ys{k}, s{1}, 'Color', s{2}, 'LineWidth', s{3});
end
if nargin > 5 && ~isempty(leg)
    legend(ax, h, leg, 'Location', loc, 'Interpreter', 'latex', 'Box', 'off', 'FontSize', sz(3) - 2);
end
set(ax, 'FontSize', sz(3), 'TickLabelInterpreter', 'latex', 'XTick', 0:2:t(end), 'Box', 'on', 'LineWidth', 1);
xlim(ax, [t(1) t(end)]);
xlabel(ax, 'Years', 'Interpreter', 'latex', 'FontSize', sz(3));
ylabel(ax, ylab, 'Interpreter', 'latex', 'FontSize', sz(3));
yl = ylim(ax); pad = 0.05*(yl(2) - yl(1)); ylim(ax, [yl(1) - pad, yl(2) + pad]);
print(f, fullfile(pwd, 'figures', fname), '-djpeg', '-r300');
close(f);
end
