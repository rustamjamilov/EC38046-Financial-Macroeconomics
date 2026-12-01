% Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026
%
function make_figures(irf)
% Impulse responses as in Bernanke, Gertler, and Gilchrist (1999), Figures 3 and 4.
% irf(2) = with the financial accelerator (solid red), irf(1) = without (dashed black).
% Each panel is saved as its own JPG in ./figures, without title or legend;
% the slides carry the panel titles and the line key.

outdir = fullfile(pwd, 'figures');
if ~exist(outdir, 'dir'), mkdir(outdir); end
T = 0:12;                 % quarters shown
on = irf(2).oo; off = irf(1).oo;
two = [640 520 23];       % canvas width, height (pixels) and font size for a two-column grid
three = [520 430 22];     % same for a three-column grid

% Figure 3: a 25 basis point (annual) cut in the nominal rate.
% The model shock is in quarterly percent; rates are shown at annual rates (x4).
m = -0.25/4;              % shock size: -25 bp annual = -0.0625 percent quarterly
panel(T, m*on.y_e_r,      m*off.y_e_r,      'Percent',           two, fullfile(outdir, 'BGG_mon_output.jpg'));
panel(T, m*on.i_e_r,      m*off.i_e_r,      'Percent',           two, fullfile(outdir, 'BGG_mon_investment.jpg'));
panel(T, 4*m*on.rn_e_r,   4*m*off.rn_e_r,   'Percentage points', two, fullfile(outdir, 'BGG_mon_rate.jpg'));
panel(T, 4*m*on.prem_e_r, 4*m*off.prem_e_r, 'Percentage points', two, fullfile(outdir, 'BGG_mon_premium.jpg'));
% net worth plays no role without the accelerator, so only the solid line
panel(T, m*on.nn_e_r,     NaN(size(T)),     'Percent',           two, fullfile(outdir, 'BGG_mon_networth.jpg'));
panel(T, m*on.q_e_r,      m*off.q_e_r,      'Percent',           two, fullfile(outdir, 'BGG_mon_q.jpg'));

% Figure 4: output after a 1 percent shock to technology, government
% spending, and entrepreneurial net worth.
panel(T, on.y_e_a, off.y_e_a, 'Percent', three, fullfile(outdir, 'BGG_output_technology.jpg'));
panel(T, on.y_e_g, off.y_e_g, 'Percent', three, fullfile(outdir, 'BGG_output_demand.jpg'));
panel(T, on.y_e_n, off.y_e_n, 'Percent', three, fullfile(outdir, 'BGG_output_wealth.jpg'));

% numbers quoted in the slides (element 1 = impact, element 5 = quarter 4)
fprintf('\nMonetary shock (25bp annual cut), impact and quarter 4:\n');
fprintf('  output     on %6.2f %6.2f   off %6.2f %6.2f\n', m*on.y_e_r([1 5]), m*off.y_e_r([1 5]));
fprintf('  investment on %6.2f %6.2f   off %6.2f %6.2f\n', m*on.i_e_r([1 5]), m*off.i_e_r([1 5]));
fprintf('  premium    on %6.3f            off %6.3f\n', 4*m*on.prem_e_r(1), 4*m*off.prem_e_r(1));
fprintf('  net worth  on %6.2f, price of capital on %6.2f\n', m*on.nn_e_r(1), m*on.q_e_r(1));
fprintf('Output on impact, 1%% shocks (on / off):\n');
fprintf('  technology %5.2f / %5.2f\n', on.y_e_a(1), off.y_e_a(1));
fprintf('  demand     %5.2f / %5.2f\n', on.y_e_g(1), off.y_e_g(1));
fprintf('  wealth     %5.2f / %5.2f\n', on.y_e_n(1), off.y_e_n(1));
end

function panel(T, yon, yoff, ylab, sz, fname)
% One figure panel: zero line, dashed black (without), solid red (with).
maroon = [0.48 0.07 0.07];
f = figure('Visible', 'off', 'Units', 'pixels', 'Position', [100 100 sz(1) sz(2)], 'Color', 'w');
ax = axes(f); hold(ax, 'on');
plot(ax, T, zeros(size(T)), '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 1);   % zero line
plot(ax, T, yoff(1:numel(T)), '--', 'Color', [0 0 0], 'LineWidth', 3);      % without the accelerator
plot(ax, T, yon(1:numel(T)),  '-',  'Color', maroon, 'LineWidth', 3.5);     % with the accelerator
set(ax, 'FontSize', sz(3), 'TickLabelInterpreter', 'latex', 'XTick', 0:4:12, 'Box', 'on', 'LineWidth', 1);
xlim(ax, [0 12]);
xlabel(ax, 'Quarters', 'Interpreter', 'latex', 'FontSize', sz(3));
ylabel(ax, ylab, 'Interpreter', 'latex', 'FontSize', sz(3));
yl = ylim(ax); pad = 0.05*(yl(2) - yl(1)); ylim(ax, [yl(1) - pad, yl(2) + pad]);   % 5 percent margin
print(f, fname, '-djpeg', '-r300');   % 300 dpi JPG
close(f);
end
