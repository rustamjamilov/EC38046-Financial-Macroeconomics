% Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026
%
% Replicates Figures 1, 3, and 4 of Bernanke, Gertler, and Gilchrist (1999).
% Solves bgg.mod twice: with the financial accelerator (ACC=1) and with the
% external finance premium fixed at its steady state (ACC=0).
% Requires MATLAB (Statistics and Optimization toolboxes) and Dynare
% (tested with MATLAB R2024b and Dynare 5.0). Run from this folder.

clear; clear global; close all;    % clear global removes Dynare results left from earlier runs
addpath('C:\dynare\5.0\matlab');   % change to your Dynare installation

ss = bgg_steady_state();           % calibrate the contract and the steady state
fprintf('Calibration: sigma^2 = %.3f (annual %.2f), mu = %.3f, gamma = %.4f, nu = %.4f\n', ...
    ss.sigma^2, 4*ss.sigma^2, ss.mu, ss.gamma, ss.nu);

irf = struct();
for acc = [1 0]                    % 1: with the accelerator, 0: without
    eval(sprintf('dynare bgg -DACC=%d noclearall nolog', acc));
    irf(acc + 1).oo = oo_.irfs;    % impulse responses to unit shocks
end
save('bgg_irfs.mat', 'irf', 'ss');

make_figures(irf);                 % Figures 3 and 4: impulse responses
cost_of_funds(ss);                 % Figure 1: firm-level cost of funds
lender_return();                   % lender's expected return against the cutoff (slide diagram)
