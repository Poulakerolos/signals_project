function y = my_up(x, L)
    x = x(:);
    K = 16;
    n = (-K*L : K*L)';

    h = ones(size(n));
    idx = (n ~= 0);
    h(idx) = sin(pi*n(idx)/L) ./ (pi*n(idx)/L);
    h = h .* (0.5*(1 + cos(pi*n/(K*L))));

    xs = zeros(length(x)*L, 1);
    xs(1:L:end) = x;

    y = conv(xs, h);
    y = y(K*L+1 : K*L + length(x)*L);
end
