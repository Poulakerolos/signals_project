function G = agc_gain(w, p)
% AGC_GAIN  Static gain G = 1/a, so that at most a fraction p of G*w exceeds 1.
%   w : calibration signal (column vector)
%   p : fraction of samples allowed to exceed full scale (0 <= p < 1)
%   a : the ceil((1-p)*K)-th smallest value of |w|

    K = length(w);
    s = sort(abs(w(:)));                      % |w| from smallest to largest
    k = ceil((1 - p) * K - 1e-9);             % position of a (1e-9 avoids rounding errors)
    a = s(k);
    G = 1 / a;
end
