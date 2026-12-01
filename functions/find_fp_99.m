function [fp_chosen, frac_chosen] = find_fp_99(x, fs)
    x = x(:);
    N = length(x);
    P = abs(fft(x)).^2;
    E_tot = sum(P);

    half = floor(N/2) + 1;
    wt = 2*ones(half,1);
    wt(1) = 1;
    if mod(N,2) == 0, wt(end) = 1; end
    C = cumsum(wt .* P(1:half)) / E_tot;

    candidates = 100 : 100 : (fs/2);
    k    = floor(candidates * N / fs + 1e-9) + 1;
    frac = C(k);

    i = find(frac >= 0.99, 1);
    if isempty(i), i = numel(candidates); end
    fp_chosen   = candidates(i);
    frac_chosen = frac(i);
end
