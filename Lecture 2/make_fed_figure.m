% Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026
%
function make_fed_figure(res)
% Credit policy in the model against the Fed after 2008 (slide "Results: Credit Policy and the Fed").
% Solid red: central bank share of assets psi_t in the crisis with credit policy nu = 10, Eq. (39).
% Dashed black: Fed assets other than Treasuries, change since 2007Q2, as a share of private fixed assets.
% Data from FRED (downloaded 3 Dec 2026), saved in ./data so no API key is needed:
%   WALCL         Fed total assets, weekly, millions of dollars
%   TREAST        Treasury securities held outright by the Fed, weekly, millions of dollars
%   K1PTOTL1ES000 current-cost net stock of private fixed assets, annual, millions of dollars

% Fed holdings of private assets: total assets minus Treasuries (MBS, agency debt, lending facilities, swaps)
fed = readtable(fullfile(pwd, 'data', 'fed_balance_sheet.csv'));   % weekly
k   = readtable(fullfile(pwd, 'data', 'private_fixed_assets.csv')); % annual
yr  = year(fed.date); qt = ceil(month(fed.date)/3);                % calendar year and quarter of each week
priv = fed.WALCL - fed.TREAST;                                     % assets other than Treasuries

% quarterly averages from 2006Q1
key = yr*4 + qt;                                   % one number per quarter
[uq, ~, g] = unique(key);                          % quarters in the data, in order
pq  = accumarray(g, priv, [], @mean);              % quarterly average of private assets
yq  = floor((uq - 1)/4);                           % year of each quarter

base  = pq(uq == 2007*4 + 2);                      % 2007Q2: before the crisis facilities
K     = arrayfun(@(y) k.K1PTOTL1ES000(k.year == y), yq);   % private fixed assets of the same year
share = 100*(pq - base)./K;                        % change since 2007Q2, percent of private fixed assets

T  = 0:40;                                         % quarters after 2008Q3
i0 = find(uq == 2008*4 + 3);                       % 2008Q3 = quarter 0 (Lehman, September 2008)
d  = share(i0:i0 + 40);                            % data, quarters 0 to 40
m  = res.policy_10.psi_e_xi(1:41);                 % model psi_t, percent of assets

% one panel in the style of the other slides
f = figure('Visible', 'off', 'Units', 'pixels', 'Position', [100 100 640 520], 'Color', 'w');
ax = axes(f); hold(ax, 'on');
plot(ax, T, zeros(size(T)), '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 1);   % zero line
plot(ax, T, d, '--', 'Color', [0 0 0], 'LineWidth', 3);                     % Fed data
plot(ax, T, m, '-', 'Color', [0.48 0.07 0.07], 'LineWidth', 3.5);           % model, on top
set(ax, 'FontSize', 23, 'TickLabelInterpreter', 'latex', 'XTick', 0:10:40, 'Box', 'on', 'LineWidth', 1);
xlim(ax, [0 40]); ylim(ax, [-0.5 7]);
xlabel(ax, 'Quarters after 2008Q3', 'Interpreter', 'latex', 'FontSize', 23);
ylabel(ax, 'Percent of assets', 'Interpreter', 'latex', 'FontSize', 23);
print(f, fullfile(pwd, 'figures', 'GK_fed_psi.jpg'), '-djpeg', '-r300');   % 300 dpi JPG
close(f);

% numbers quoted in the slide
fprintf('\nCredit policy and the Fed:\n');
fprintf('  model psi peak %.1f%%; Fed share 2009Q1 %.1f%%, peak %.1f%% (quarter %d)\n', ...
    max(m), d(3), max(d), find(d == max(d)) - 1);
end
