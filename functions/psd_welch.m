function [f, P] = psd_welch(x, fs, nfft)
% PSD_WELCH  One-sided power spectral density by Welch's method (no toolbox needed).
%   x    : signal (column vector) sampled at fs
%   fs   : sampling rate of x (Hz)  -- use Fa for a fine-grid (continuous-time) signal
%   nfft : segment length (even); Hann window, 50 % overlap
%   f    : frequency axis (Hz), 0 ... fs/2, spacing fs/nfft
%   P    : PSD in (unit of x)^2 / Hz, so that sum(P)*(f(2)-f(1)) = power of x

    x    = x(:);
    hop  = nfft / 2;
    nseg = floor((length(x) - nfft) / hop) + 1;
    w    = 0.5 - 0.5*cos(2*pi*(0:nfft-1)'/nfft);          % periodic Hann window
    acc  = zeros(nfft/2 + 1, 1);

    for k = 1:nseg
        seg = x((k-1)*hop + 1 : (k-1)*hop + nfft) .* w;
        S   = fft(seg);
        acc = acc + abs(S(1:nfft/2+1)).^2;
    end

    P = acc / (nseg * fs * sum(w.^2));                    % two-sided density
    P(2:end-1) = 2 * P(2:end-1);                          % fold negative frequencies: one-sided
    f = (0:nfft/2)' * fs / nfft;
end
