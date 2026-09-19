function [f_trap, F_old] = feature_integral(ubar, fp)

% Compute trapezoidal feature contributions
%
% Input:
%   ubar : feature point parameter locations
%   fp   : feature function values
%
% Output:
%   f_trap : trapezoidal contribution of each interval
%   F_old  : cumulative feature function

n = length(ubar);

% Allocate memory
f_trap = zeros(1, n-1);
F_old  = zeros(1, n);

% Compute trapezoidal contributions
for j = 1:n-1

    f_trap(j) = 0.5 * (fp(j) + fp(j+1)) ...
                * (ubar(j+1) - ubar(j));

end

% Compute cumulative feature function
for j = 2:n

    F_old(j) = F_old(j-1) + f_trap(j-1);

end

end