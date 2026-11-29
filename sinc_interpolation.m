function y = sinc_interp(x, L)
    x = x(:);
    N = length(x);
    K = 16;
    y = zeros((N-1)*L + 1, 1);

    for k = 1:length(y)
        t = (k-1)/L;
        c = floor(t);

        m = max(0, c-K+1) : min(N-1, c+K);
        d = t - m;

        s = ones(size(d));
        nz = (d ~= 0);
        s(nz) = sin(pi*d(nz)) ./ (pi*d(nz));

        w = 0.5*(1 + cos(pi*d/K));

        y(k) = sum( x(m+1).' .* s .* w );
    end
end
