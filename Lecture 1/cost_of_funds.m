% Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026
%
function cost_of_funds(ss)
% Firm-level cost of funds and demand for capital, as in Bernanke, Gertler,
% and Gilchrist (1999), Figure 1 (p. 1354). Net worth N = 4.6. The cost of
% external funds, Eq. (3.9), rises with K/N; the demand for capital is flat at
% the steady state return, 200 basis points above R.

N = 4.6;                                     % net worth, as in the paper
w = linspace(1e-4, 0.9, 4000);               % grid of default cutoffs wbar
[s, k] = bgg_contract(w, ss);                % premium s = rho(wbar) and leverage k = Psi(wbar), Appendix A
ok = [true, diff(k) > 0 & diff(s) > 0];      % keep the increasing (non-rationing) part
s = s(ok); k = k(ok);
prem = 1e2*((s*ss.R).^4 - ss.R^4);           % annual premium Rk - R, percentage points

maroon = [0.48 0.07 0.07];
f = figure('Visible', 'off', 'Units', 'pixels', 'Position', [100 100 640 520], 'Color', 'w');
ax = axes(f); hold(ax, 'on');
p1 = plot(ax, [4 N N*k], [0 0 prem], '-', 'Color', maroon, 'LineWidth', 3.5);          % cost of funds: flat at R until K = N, then Eq. (3.9)
p2 = plot(ax, [4 1.15*N 1.15*N*k], [0 0 prem], '--', 'Color', maroon, 'LineWidth', 3);  % same after a 15 percent rise in N
p3 = plot(ax, [4 13], [2 2], '-', 'Color', [0 0 0], 'LineWidth', 3);                    % demand for capital, 2 points above R
xline(ax, N*2, ':', 'Color', [0.4 0.4 0.4], 'LineWidth', 2);                            % K = 9.2 at point E (K/N = 2)
xline(ax, 1.15*N*2, ':', 'Color', [0.4 0.4 0.4], 'LineWidth', 2);                       % K = 10.6 at point E'
set(ax, 'FontSize', 22, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 1);
xlim(ax, [4 13]); ylim(ax, [-0.2 4]);
xlabel(ax, 'Capital stock $K$', 'Interpreter', 'latex', 'FontSize', 22);
ylabel(ax, 'Premium, \% a year', 'Interpreter', 'latex', 'FontSize', 22);
legend(ax, [p1 p2 p3], {'$N=4.6$', '$N$ up 15\%', 'Demand for capital'}, ...
    'Interpreter', 'latex', 'FontSize', 22, 'Location', 'northwest', 'Box', 'off');
print(f, fullfile(pwd, 'figures', 'BGG_cost_of_funds.jpg'), '-djpeg', '-r300');
close(f);
fprintf('Capital demand: K = %.2f at N = 4.6, K = %.2f at N = %.2f\n', 2*N, 2*1.15*N, 1.15*N);
end
