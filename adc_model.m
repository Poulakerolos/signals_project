function d = adc_model(mc, OSR, aa, B, G)
% ADC_MODEL  Anti-aliasing filter -> sampler -> gainless quantiser.
%   mc  : fine-grid signal (column vector)
%   OSR : Fa/fs (integer)
%   aa  : anti-aliasing filter, L x 6 sos matrix ([] = no filter)
%   B   : number of bits (Inf = no quantiser)
%   G   : AGC gain
%   d   : samples d[n]

    mc = mc(:);

    % ---- anti-aliasing filter ----
    if isempty(aa)
        y = mc;
    else
        y = sosfilt(aa, mc);
    end

    % ---- sampler: keep points 1, OSR+1, 2*OSR+1, ... ----
    d = y(1 : OSR : end);

    % ---- gainless quantiser: multiply by G, round, clip, divide by G ----
    if ~isinf(B)
        q = 2 / 2^B;
        v = round(G * d / q) * q;
        v = min(max(v, -1), 1 - q);
        d = v / G;
    end
end
