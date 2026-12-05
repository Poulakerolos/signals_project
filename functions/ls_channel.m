function h = ls_channel(x, d, N, lambda)
% LS_CHANNEL  Least-squares estimate of an N-tap FIR channel.
%   h = ls_channel(x, d, N, lambda)
%
%   x      : training signal (the samples that were played), M x 1
%   d      : recorded signal d[n], M x 1
%   N      : number of taps of the model
%   lambda : regularisation (0 = plain least squares, Eq. (7); > 0 = Eq. (8))
%
%   The data matrix X (M x N) has the delayed copies of x as columns.
%   The zeros at the top are the samples before n = 0 (no input before the start).
%
%   lambda = 0 :  h = argmin ||d - X h||^2              (X\d, solved by QR)
%   lambda > 0 :  h = argmin ||d - X h||^2 + lambda ||h||^2
%                 solved as a least-squares problem with the extra rows sqrt(lambda)*I

if nargin < 4, lambda = 0; end

x = x(:);
d = d(:);
M = length(x);
assert(length(d) == M, 'x and d must have the same length.');

X = toeplitz(x, [x(1), zeros(1, N-1)]);          % M x N data matrix

if lambda == 0
    h = X \ d;
else
    h = [X; sqrt(lambda)*eye(N)] \ [d; zeros(N, 1)];
end
end