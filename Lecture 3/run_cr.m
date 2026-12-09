% Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026
%
% Replicates the main results of Coimbra and Rey (2024).
%   Partial equilibrium, Section 4 (make_cr_figures.m):
%     Figure 5: leverage across banks, for three deposit rates
%     Figure 6: cutoff, capital and skewness of leverage against the deposit rate
%     Figure 7: a 100 basis point fall in the deposit rate
%   General equilibrium, Section 5 (make_cr_ge_figures.m), from the authors' global solution in ./data:
%     Figures 8 and 9: monetary policy shock
%     Figure 10: productivity shock
% Requires MATLAB (tested with R2024b) and the Statistics and Machine Learning Toolbox. Run from this folder.

clear; close all;
warning('off', 'MATLAB:integral:MinStepSize');   % fires only at fzero's lower bracket, K just above Klow, where leverage at alpha = abar is near infinite; at the solution the integral is accurate

p = cr_params();          % Table 1
tic;
make_cr_figures(p);       % solves the bank problem on all grids, plots the panels and prints the numbers quoted in the slides
make_cr_ge_figures();     % impulse responses in general equilibrium
fprintf('Done in %.0f seconds\n', toc);
