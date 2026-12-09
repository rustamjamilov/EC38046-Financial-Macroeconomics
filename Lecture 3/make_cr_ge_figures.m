% Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026
%
function make_cr_ge_figures()
% General equilibrium of Coimbra and Rey (2024), Figures 8-10, from the authors'
% global solution (see cr_ge_irfs.m). One JPG per panel in ./figures.
% Solid red: high initial capital (low funding rate). Dashed black: risky steady
% state. Dash-dot grey: low initial capital (high funding rate).
% Rates in basis points; everything else in percent change from the path without the shock.
if ~exist(fullfile(pwd, 'figures'), 'dir'), mkdir(fullfile(pwd, 'figures')); end   % panels are saved here

m = cr_ge_irfs('mp');                    % 100 basis point rise in the funding subsidy
z = cr_ge_irfs('tfp');                   % one standard deviation rise in productivity
three = [520 430 22];
o = @(x) {x(:,1), x(:,3), x(:,2)};       % order: high K, steady state, low K
glab = {'High initial $K$', 'Steady state', 'Low initial $K$'};   % legend labels, same order

% Figure 8: monetary policy shock
irfpanel(o(m.Y),   'Percent', three, 'CR_ge_mp_output.jpg', glab, 'southeast');
irfpanel(o(m.aL),  'Percent', three, 'CR_ge_mp_cutoff.jpg', glab, 'northeast');
irfpanel(o(m.lev), 'Percent', three, 'CR_ge_mp_leverage.jpg', glab, 'northeast');
% Figure 9: monetary policy shock, financial variables
irfpanel(o(m.RF),   'Basis points', three, 'CR_ge_mp_fundingrate.jpg', glab, 'northeast');
irfpanel(o(m.prem), 'Basis points', three, 'CR_ge_mp_premium.jpg', glab, 'southeast');
irfpanel(o(m.ovd),  'Percent', three, 'CR_ge_mp_optionvalue.jpg', glab, 'northeast');
% Figure 10: productivity shock
irfpanel(o(z.levT), 'Percent', three, 'CR_ge_tfp_leverage.jpg', glab, 'southeast');
irfpanel(o(z.aL),   'Percent', three, 'CR_ge_tfp_cutoff.jpg', glab, 'northeast');
irfpanel(o(z.prem), 'Basis points', three, 'CR_ge_tfp_premium.jpg', glab, 'southeast');

% numbers quoted in the slides (high K / steady state / low K)
s = @(v) sprintf('%.2f / %.2f / %.2f', v(1), v(3), v(2));
fprintf('\nCoimbra and Rey, general equilibrium (high K / steady state / low K):\n');
fprintf('  monetary shock: output peak %s%%\n', s(max(m.Y)));
fprintf('    cutoff peak %s%%, trough %s%%\n', s(max(m.aL)), s(min(m.aL)));
fprintf('    leverage of levered banks peak %s%%\n', s(max(m.lev)));
fprintf('    funding rate trough %s bp; premium on impact %s bp\n', s(min(m.RF)), s(m.prem(1,:)));
fprintf('    option value of default peak %s%%\n', s(max(m.ovd)));
fprintf('  productivity shock: total leverage peak %s%%, cutoff trough %s%%, premium on impact %s bp\n', ...
    s(max(z.levT)), s(min(z.aL)), s(z.prem(1,:)));
end

function irfpanel(ys, ylab, sz, fname, leg, loc)
% Impulse responses, years after the shock: solid red, dashed black, dash-dot grey
% leg, loc (optional): legend labels and location
styles = {{'-', [0.48 0.07 0.07], 3.5}, {'--', [0 0 0], 3}, {'-.', [0.45 0.45 0.45], 3}};
t = 0:numel(ys{1}) - 1;
f = figure('Visible', 'off', 'Units', 'pixels', 'Position', [100 100 sz(1) sz(2)], 'Color', 'w');
ax = axes(f); hold(ax, 'on');
plot(ax, t, zeros(size(t)), '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 1);
h = gobjects(1, numel(ys));                 % line handles, for the legend
for k = numel(ys):-1:1
    s = styles{k};
    h(k) = plot(ax, t, ys{k}, s{1}, 'Color', s{2}, 'LineWidth', s{3});
end
if nargin > 4 && ~isempty(leg)
    legend(ax, h, leg, 'Location', loc, 'Interpreter', 'latex', 'Box', 'off', 'FontSize', sz(3) - 2);
end
set(ax, 'FontSize', sz(3), 'TickLabelInterpreter', 'latex', 'XTick', 0:10:t(end), 'Box', 'on', 'LineWidth', 1);
xlim(ax, [t(1) t(end)]);
xlabel(ax, 'Years', 'Interpreter', 'latex', 'FontSize', sz(3));
ylabel(ax, ylab, 'Interpreter', 'latex', 'FontSize', sz(3));
yl = ylim(ax); pad = 0.05*(yl(2) - yl(1)); ylim(ax, [yl(1) - pad, yl(2) + pad]);
print(f, fullfile(pwd, 'figures', fname), '-djpeg', '-r300');
close(f);
end
