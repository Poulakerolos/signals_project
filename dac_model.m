function [xc, xs, xq] = dac_model(x, OSR, rec, B, G)
% DAC_MODEL  Gainless quantiser -> zero-order hold -> reconstruction filter.
%   x   : samples at fs (column vector)
%   OSR : Fa/fs (integer)
%   rec : reconstruction filter, L x 6 sos matrix ([] = no filter)
%   B   : number of bits (Inf = no quantiser)
%   G   : AGC gain
%
%   xq : samples that are really converted (quantised)
%   xs : zero-order-hold staircase on the fine grid
%   xc : output of the reconstruction filter (= xs if rec = [])

    x = x(:);

    % ---- gainless quantiser: multiply by G, round, clip, divide by G ----
    if isinf(B)
        xq = x;                                % no quantiser
    else
        q  = 2 / 2^B;                          % quantisation step
        v  = round(G * x / q) * q;             % round to the nearest multiple of q
        v  = min(max(v, -1), 1 - q);           % clip to [-1, 1-q]
        xq = v / G;
    end

    % ---- zero-order hold: repeat every sample OSR times ----
    xs = repelem(xq, OSR);

    % ---- reconstruction low-pass filter (starts from rest) ----
    if isempty(rec)
        xc = xs;
    else
        xc = sosfilt(rec, xs);
    end
end
