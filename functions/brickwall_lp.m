function y = brickwall_lp(x, fs, fc)
    x = x(:);
    N = length(x);
    X = fft(x);

    f = (0:N-1)' * fs / N;
    f_mag = min(f, fs - f);

    X(f_mag > fc) = 0;
    y = real(ifft(X));
end
