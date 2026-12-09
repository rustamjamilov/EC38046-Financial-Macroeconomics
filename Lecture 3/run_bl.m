% Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026
%
% Solves the two-period model of Begenau and Landvoigt (2022), Section 3, for a
% range of C-bank capital requirements: S-bank share, S-bank leverage, liquidity
% premium and welfare (Proposition 3 and Corollary 1).
% Requires MATLAB (tested with R2024b). Run from this folder.

clear; close all;
tic;
make_bl_figures();      % solves the model, plots the panels and prints the numbers quoted in the slides
fprintf('Done in %.0f seconds\n', toc);
