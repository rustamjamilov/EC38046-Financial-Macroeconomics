% Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026
%
function make_bl_figures()
% Two-period model of Begenau and Landvoigt (2022), Section 3: the effect of the
% C-bank capital requirement theta (Proposition 3, Corollary 1). Our figures; the
% paper states these results analytically. One JPG per panel in ./figures.
% Solid red: decreasing returns to liquidity, gamma_H = 1.6 (Table 1).
% Dashed black: constant returns, gamma_H = 0 (Corollary 1).
if ~exist(fullfile(pwd, 'figures'), 'dir'), mkdir(fullfile(pwd, 'figures')); end   % panels are saved here
% In both cases psi is set so that C-banks produce liquidity efficiently (m = 0)
% at theta = 10%, the capital requirement in Table 1.

base.alpha = 0.33;      % CES weight on S-bank deposits, Table 1
base.eps   = 0.2;       % elasticity parameter: substitution elasticity 1/(1 - eps) = 1.25, Table 1
gHs = [1.6 0];          % curvature of liquidity utility: Table 1, and Corollary 1
psib = [0.03 0.15; 0.3 1.5];   % brackets for psi in the two cases

th = linspace(0, 0.5, 101);                 % capital requirements
[KS, LS, LC, W, thopt, Wopt] = deal(cell(1, 2));
for j = 1:2
    p = base; p.gH = gHs(j);
    p.psi = fzero(@(s) mwedge(0.1, s, p), psib(j, :));    % m = 0 at theta = 10%
    ps(j) = p; %#ok<AGROW>
    e = arrayfun(@(t) bl_equilibrium(t, p), th);
    KS{j} = 100*[e.KS]; LS{j} = [e.LS]; LC{j} = [e.LC];
    W{j} = 100*([e.W] - e(1).W)/0.5;       % welfare change from theta = 0, percent of expected output E(rho) = 1/2
    thopt{j} = fminbnd(@(t) -getW(t, p), 0, 0.9, optimset('TolX', 1e-6));   % welfare-maximizing theta in [0, 0.9]
    eo = bl_equilibrium(thopt{j}, p); Wopt{j} = eo;
end
pl = bl_planner(ps(1));                     % planner allocation, gamma_H = 1.6

x = 100*th;
two = [640 520 23];
glab = {'Decreasing returns, $\gamma_H=1.6$', 'Constant returns, $\gamma_H=0$'};   % legend labels
panel(x, {KS{1}, KS{2}}, 'S-bank share of capital, \%', two, 'BL_share.jpg', 100*pl.KS, [glab, {'Planner'}], 'east');
panel(x, {LS{1}, LS{2}}, 'S-bank leverage $L_S$', two, 'BL_leverage.jpg', [], glab, 'northeast');
panel(x, {W{1}}, 'Welfare gain, \% of output', two, 'BL_welfare.jpg', [], {}, '', ...
    100*thopt{1}, {{'C-sector', 'too large'}, {'C-sector', 'too small'}});   % dashed line at the welfare-maximizing theta

% numbers quoted in the slides
fprintf('\nBegenau and Landvoigt, two-period model:\n');
for j = 1:2
    e0 = bl_equilibrium(0.1, ps(j)); e1 = bl_equilibrium(0.2, ps(j));
    fprintf('  gamma_H = %.1f, psi = %.4f\n', gHs(j), ps(j).psi);
    fprintf('    theta 10%% -> 20%%: S share %.1f%% -> %.1f%%, L_S %.3f -> %.3f, L_C %.3f -> %.3f, premium %.3f -> %.3f\n', ...
        100*e0.KS, 100*e1.KS, e0.LS, e1.LS, e0.LC, e1.LC, e0.prem_S, e1.prem_S);
    fprintf('    welfare-maximizing theta %.1f%% (m = %.2f there), gain over theta = 0: %.3f%% of output\n', ...
        100*thopt{j}, Wopt{j}.m, 100*(Wopt{j}.W - bl_equilibrium(0, ps(j)).W)/0.5);
end
fprintf('  planner (gamma_H = 1.6): S share %.1f%%, L_S = L_C = %.3f\n', 100*pl.KS, pl.LS);
end

function d = mwedge(theta, psi, p)
p.psi = psi; e = bl_equilibrium(theta, p); d = e.m;
end

function w = getW(theta, p)
e = bl_equilibrium(theta, p); w = e.W;
end

function pl = bl_planner(p)
% Planner allocation, Proposition 1: maximize (3.20) over K_S, L_S, L_C
X = @(AS, AC) p.alpha*AS.^p.eps + (1 - p.alpha)*AC.^p.eps;
H = @(AS, AC) X(AS, AC).^((1 - p.gH)/p.eps)/(1 - p.gH);
W = @(KS, LS, LC) KS*(1 - LS^2)/2 + (1 - KS)*(1 - LC^2)/2 + p.psi*H(LS*KS, LC*(1 - KS));
lg = @(x) 1./(1 + exp(-x));                 % keeps K_S and leverage in (0, 1)
z = fminsearch(@(z) -W(lg(z(1)), lg(z(2)), lg(z(3))), [0 0 0],   ... % maximize (3.20) over logistic transforms
     optimset('TolX', 1e-12, 'TolFun', 1e-14, 'MaxFunEvals', 1e5, 'MaxIter', 1e5));
pl.KS = lg(z(1)); pl.LS = lg(z(2)); pl.LC = lg(z(3));
end

function panel(x, ys, ylab, sz, fname, hline, leg, loc, vx, vlab)
% Lines against the capital requirement theta: solid red, dashed black; dotted grey: planner.
% leg, loc (optional): legend labels (lines first, then the planner if hline is given) and location
% vx, vlab (optional): dashed grey vertical line at vx, with text vlab{1} to its left and vlab{2} to its right
styles = {{'-', [0.48 0.07 0.07], 3.5}, {'--', [0 0 0], 3}};
f = figure('Visible', 'off', 'Units', 'pixels', 'Position', [100 100 sz(1) sz(2)], 'Color', 'w');
ax = axes(f); hold(ax, 'on');
hp = gobjects(0);
if ~isempty(hline), hp = plot(ax, [x(1) x(end)], [hline hline], ':', 'Color', [0.4 0.4 0.4], 'LineWidth', 2); end   % planner
h = gobjects(1, numel(ys));                 % line handles, for the legend
for k = numel(ys):-1:1
    s = styles{k};
    h(k) = plot(ax, x, ys{k}, s{1}, 'Color', s{2}, 'LineWidth', s{3});
end
if nargin > 6 && ~isempty(leg)
    legend(ax, [h hp], leg, 'Location', loc, 'Interpreter', 'latex', 'Box', 'off', 'FontSize', sz(3) - 2);
end
set(ax, 'FontSize', sz(3), 'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 1);
xlim(ax, [x(1) x(end)]);
xlabel(ax, 'Capital requirement $\theta$, \%', 'Interpreter', 'latex', 'FontSize', sz(3));
ylabel(ax, ylab, 'Interpreter', 'latex', 'FontSize', sz(3));
yl = ylim(ax); pad = 0.05*(yl(2) - yl(1)); ylim(ax, [yl(1) - pad, yl(2) + pad]);
if nargin > 8 && ~isempty(vx)
    yl = ylim(ax); yt = yl(1) + 0.25*(yl(2) - yl(1));   % height of the side labels
    plot(ax, [vx vx], yl, '--', 'Color', [0.45 0.45 0.45], 'LineWidth', 2);
    text(ax, (x(1) + vx)/2, yt, vlab{1}, 'HorizontalAlignment', 'center', 'Interpreter', 'latex', 'FontSize', sz(3) - 3);     % centred left of the line
    text(ax, (vx + x(end))/2, yt, vlab{2}, 'HorizontalAlignment', 'center', 'Interpreter', 'latex', 'FontSize', sz(3) - 3);   % centred right of the line
    ylim(ax, yl);
end
print(f, fullfile(pwd, 'figures', fname), '-djpeg', '-r300');
close(f);
end
