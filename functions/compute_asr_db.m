function asr_db = compute_asr_db(x, Fa, fs)
% COMPUTE_ASR_DB  Alias-to-Signal Ratio (in dB) without anti-aliasing filter.
%   x     : signal sampled on fine grid Fa
%   Fa    : fine sampling rate (Hz)
%   fs    : target sampling rate (Hz)

    x = x(:);
    N = length(x);

    % Frequency vector aligned with fftshift(fft(x))
    if mod(N, 2) == 0
        k = (-N/2) : (N/2 - 1);
    else
        k = (-(N-1)/2) : ((N-1)/2);
    end
    f = k * (Fa / N);

    % Power spectrum
    X = fftshift(fft(x));
    P = abs(X).^2;

    % Split in-band (|f| <= fs/2) vs out-of-band / aliasing (|f| > fs/2)
    in_band = abs(f) <= (fs / 2);
    out_band = abs(f) > (fs / 2);

    P_sig = sum(P(in_band));
    P_alias = sum(P(out_band));

    asr_db = 10 * log10(P_alias / max(P_sig, eps));
end
