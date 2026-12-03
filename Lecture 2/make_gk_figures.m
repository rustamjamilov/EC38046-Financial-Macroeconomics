% Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026
%
function make_gk_figures(res)
% Panels for the slides on Gertler and Karadi (2011): one JPG per panel in
% ./figures, no title or legend. Solid red: baseline with financial frictions.
% Dashed black: comparison. Dash-dot grey: third case.
% Units (see to_percent in run_gk.m): quantities and prices in percent
% deviation from steady state; the spread and the nominal rate in annualized
% percentage points; psi in percent of assets.
% Field names are variable_shock: Y_e_xi is the response of output to the
% capital quality shock, Y_e_i the response to the monetary shock.

outdir = fullfile(pwd, 'figures');    % panels are saved here
if ~exist(outdir, 'dir'), mkdir(outdir); end
T = 0:40;                              % quarters shown
two = [640 520 23]; three = [520 430 22];   % canvas width, height (pixels) and font size for two- and three-column grids
a = res.crisis_ff; b = res.crisis_noff;     % crisis with (a) and without (b) financial frictions

% Figure 2: capital quality shock, with and without financial frictions
panel(T, {a.Y_e_xi, b.Y_e_xi},       'Percent', two, 'GK_crisis_output.jpg');
panel(T, {a.I_e_xi, b.I_e_xi},       'Percent', two, 'GK_crisis_investment.jpg');
panel(T, {a.Q_e_xi, b.Q_e_xi},       'Percent', two, 'GK_crisis_q.jpg');
panel(T, {a.prem_e_xi, b.prem_e_xi}, 'Percentage points', two, 'GK_crisis_spread.jpg');   % expected premium E_t R_{kt+1} - R_{t+1}
panel(T, {a.N_e_xi},                 'Percent', two, 'GK_crisis_networth.jpg');   % bank net worth only matters with frictions
panel(T, {a.i_e_xi, b.i_e_xi},       'Percentage points', two, 'GK_crisis_rate.jpg');   % nominal policy rate

% Figure 3: credit policy, nu = 0 (solid red), 10 (dashed black), 100 (dash-dot grey)
c = res.policy_10; d = res.policy_100;     % crisis with credit policy nu = 10 (c) and nu = 100 (d)
panel(T, {a.Y_e_xi, c.Y_e_xi, d.Y_e_xi},          'Percent', two, 'GK_policy_output.jpg');
panel(T, {a.prem_e_xi, c.prem_e_xi, d.prem_e_xi}, 'Percentage points', two, 'GK_policy_spread.jpg');
panel(T, {a.N_e_xi, c.N_e_xi, d.N_e_xi},          'Percent', two, 'GK_policy_networth.jpg');
panel(T, {a.psi_e_xi, c.psi_e_xi, d.psi_e_xi},    'Percent of assets', two, 'GK_policy_psi.jpg');   % central bank share psi, Eq. (39)

% Figure 1, middle row: 25 basis point rise in the quarterly policy rate
m = res.mon_ff; o = res.mon_noff;          % monetary shock with (m) and without (o) financial frictions
panel(T, {m.Y_e_i, o.Y_e_i},       'Percent', three, 'GK_mon_output.jpg');
panel(T, {m.I_e_i, o.I_e_i},       'Percent', three, 'GK_mon_investment.jpg');
panel(T, {m.prem_e_i, o.prem_e_i}, 'Percentage points', three, 'GK_mon_spread.jpg');

% numbers quoted in the slides; element 1 is the impact quarter 0, min is the trough
q = @(x, k) x(k + 1);                  % value k quarters after the shock
fprintf('\nCrisis, with / without frictions:\n');
fprintf('  output impact %.2f / %.2f, trough %.2f / %.2f\n', a.Y_e_xi(1), b.Y_e_xi(1), min(a.Y_e_xi), min(b.Y_e_xi));
fprintf('  investment trough %.1f / %.1f\n', min(a.I_e_xi), min(b.I_e_xi));
fprintf('  Q impact %.1f / %.1f; net worth impact %.1f; spread impact %.2f\n', a.Q_e_xi(1), b.Q_e_xi(1), a.N_e_xi(1), a.prem_e_xi(1));
fprintf('  nominal rate impact %.2f / %.2f\n', a.i_e_xi(1), b.i_e_xi(1));
fprintf('  output after 20 quarters %.2f / %.2f\n', q(a.Y_e_xi, 20), q(b.Y_e_xi, 20));
fprintf('Credit policy nu = 0 / 10 / 100:\n');
fprintf('  output trough %.2f / %.2f / %.2f\n', min(a.Y_e_xi), min(c.Y_e_xi), min(d.Y_e_xi));
fprintf('  spread impact %.2f / %.2f / %.2f\n', a.prem_e_xi(1), c.prem_e_xi(1), d.prem_e_xi(1));
fprintf('  psi peak %.1f / %.1f\n', max(c.psi_e_xi), max(d.psi_e_xi));
fprintf('Monetary shock, with / without:\n');
fprintf('  output trough %.2f / %.2f; investment trough %.2f / %.2f; spread impact %.2f\n', ...
    min(m.Y_e_i), min(o.Y_e_i), min(m.I_e_i), min(o.I_e_i), m.prem_e_i(1));
end

function panel(T, ys, ylab, sz, fname)
% One figure panel with up to three lines: solid red, dashed black, dash-dot grey.
% ys is a list of responses; the first is the baseline. sz = [width height fontsize].
styles = {{'-', [0.48 0.07 0.07], 3.5}, {'--', [0 0 0], 3}, {'-.', [0.45 0.45 0.45], 3}};   % line style, color, width
f = figure('Visible', 'off', 'Units', 'pixels', 'Position', [100 100 sz(1) sz(2)], 'Color', 'w');
ax = axes(f); hold(ax, 'on');
plot(ax, T, zeros(size(T)), '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 1);   % zero line
for k = numel(ys):-1:1                                                      % draw the baseline last, on top
    s = styles{k};
    plot(ax, T, ys{k}(1:numel(T)), s{1}, 'Color', s{2}, 'LineWidth', s{3});
end
set(ax, 'FontSize', sz(3), 'TickLabelInterpreter', 'latex', 'XTick', 0:10:40, 'Box', 'on', 'LineWidth', 1);
xlim(ax, [0 40]);
xlabel(ax, 'Quarters', 'Interpreter', 'latex', 'FontSize', sz(3));
ylabel(ax, ylab, 'Interpreter', 'latex', 'FontSize', sz(3));
yl = ylim(ax); pad = 0.05*(yl(2) - yl(1)); ylim(ax, [yl(1) - pad, yl(2) + pad]);   % 5 percent margin
print(f, fullfile(pwd, 'figures', fname), '-djpeg', '-r300');   % 300 dpi JPG
close(f);
end
