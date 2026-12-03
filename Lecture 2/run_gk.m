% Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026
%
% Replicates the main experiments of Gertler and Karadi (2011).
%   Figure 2: capital quality shock, with and without financial frictions
%   Figure 3: capital quality shock with credit policy, nu = 0, 10, 100
%   Figure 1 (middle row): monetary shock, with and without financial frictions
%   plus our comparison of credit policy with the Fed's balance sheet (make_fed_figure.m)
% Solves gk.mod six times, once for each setting of its switches, and keeps the
% impulse responses. Each run gives the responses to all three shocks; the
% figures use the capital quality shock from the crisis runs and the monetary
% shock from the monetary runs.
% Requires MATLAB and Dynare (tested with MATLAB R2024b and Dynare 5.0). Run from this folder.

clear; clear global; close all;    % clear global removes Dynare results left from earlier runs
addpath('C:\dynare\5.0\matlab');   % change to your Dynare installation

% experiment name and macro switches for gk.mod:
%   FF = financial friction on/off, NUG = credit policy feedback nu in Eq. (39),
%   RHOI = interest rate smoothing rho in Eq. (37): 0 in the crisis, 0.8 otherwise (p. 25)
runs = { ...
    'crisis_ff',   '-DFF=1 -DNUG=0   -DRHOI=0'; ...    % crisis, with frictions (Figure 2)
    'crisis_noff', '-DFF=0 -DNUG=0   -DRHOI=0'; ...    % crisis, without frictions (Figure 2)
    'policy_10',   '-DFF=1 -DNUG=10  -DRHOI=0'; ...    % crisis with credit policy nu = 10 (Figure 3)
    'policy_100',  '-DFF=1 -DNUG=100 -DRHOI=0'; ...    % crisis with credit policy nu = 100 (Figure 3)
    'mon_ff',      '-DFF=1 -DNUG=0   -DRHOI=0.8'; ...  % monetary shock, with frictions (Figure 1)
    'mon_noff',    '-DFF=0 -DNUG=0   -DRHOI=0.8'};     % monetary shock, without frictions (Figure 1)

res = struct();                    % impulse responses of all experiments
for r = 1:size(runs, 1)
    eval(['dynare gk ' runs{r, 2} ' noclearall nolog']);   % solve the model for this experiment; noclearall keeps res and runs in memory
    res.(runs{r, 1}) = to_percent(oo_, M_);                 % store impulse responses in percent
end
p = M_.params; n = cellstr(M_.param_names);   % parameter values and names of the last run
fprintf('Calibrated: lambda = %.3f, omega = %.4f\n', p(strcmp(n, 'lambda')), p(strcmp(n, 'omega')));   % compare with Table 1: 0.381, 0.002
save('gk_irfs.mat', 'res');        % keep the impulse responses

make_gk_figures(res);   % plot the panels and print the numbers quoted in the slides
make_fed_figure(res);   % model credit policy against the Fed after 2008, data in ./data

function out = to_percent(oo, M)
% Percent deviations from steady state; rates in annualized percentage points.
% Dynare stores each response as the deviation from steady state in levels.
v  = cellstr(M.endo_names);                   % names of the endogenous variables
ss = oo.steady_state;                         % steady state values, same order as v
f  = fieldnames(oo.irfs);                     % one field per variable and shock, such as Y_e_xi
out = struct();                               % responses in percent
rates = {'prem', 'i', 'R', 'Rk'};              % gross quarterly rates (prem is a difference of two of them)
for k = 1:numel(f)
    name = f{k}; base = regexprep(name, '_e_(xi|i|a)$', '');   % variable name without the shock suffix
    x = oo.irfs.(name);                        % response in levels, deviation from steady state
    if any(strcmp(base, rates))
        out.(name) = 400*x;                    % change in a quarterly rate: x100 for percentage points, x4 to annualize
    elseif strcmp(base, 'psi')
        out.(name) = 100*x;                    % psi is zero in steady state: change in the share, in percent of assets
    else
        out.(name) = 100*x/ss(strcmp(v, base));   % percent deviation from steady state (In is not plotted: its steady state is 0)
    end
end
end
