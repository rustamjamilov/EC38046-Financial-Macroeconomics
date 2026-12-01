% Rustam Jamilov, Banking and Financial Macroeconomics (PhD), Stockholm University, Fall 2026
%
function lender_return()
% Lender's expected return as a function of the default cutoff wbar: the
% left side of Eq. (3.4) in Bernanke, Gertler, and Gilchrist (1999), divided
% by Rk*Q*K, which is Gamma(wbar) - mu*G(wbar) (Appendix A).
% Prints the coordinates used for the TikZ diagram in the slides.
% The parameters are exaggerated (mu = 0.5) so that the hump is visible;
% with the calibrated mu = 0.112 the curve is almost flat beyond its peak.

par.sigma = 0.4;                            % standard deviation of log(omega)
par.mu    = 0.5;                            % monitoring cost, exaggerated for the picture
wbar = 0.01:0.01:3;                         % grid of cutoffs
[~, ~, Gam, muG] = bgg_contract(wbar, par); % Gamma(wbar) and mu*G(wbar)
ret = Gam - muG;                            % lender's expected return per unit of Rk*Q*K

[peak, ipk] = max(ret);                     % the peak: beyond it, a higher cutoff lowers the return
fprintf('Lender''s return peaks at wbar = %.2f (value %.3f)\n', wbar(ipk), peak);

% TikZ coordinates: x = 1.8*wbar, y = 4*return, every 0.1 in wbar
X = 1.8; Y = 4;
pts = [0, 0];                               % the curve starts at the origin
for w = 0.1:0.1:3
    [~, j] = min(abs(wbar - w));
    pts(end + 1, :) = [X*w, Y*ret(j)]; %#ok<AGROW>
end
fprintf('(%.2f,%.2f) ', pts'); fprintf('\n');
end
