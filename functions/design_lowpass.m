function [sos, n] = design_lowpass(type, fp, fst, Fa)
% DESIGN_LOWPASS  Minimum-order Butterworth or elliptic low-pass on the fine grid.
%   type : 'butter' or 'ellip'
%   fp   : passband edge (Hz), at most Rp = 1 dB of attenuation up to fp
%   fst  : stopband edge (Hz), at least Rs = 40 dB of attenuation from fst
%   Fa   : sampling rate of the fine grid (Hz)
%   sos  : L x 6 matrix of second-order sections [b0 b1 b2 1 a1 a2]
%   n    : order of the filter

    Rp = 1;  Rs = 40;
    Wp = fp  / (Fa/2);                       % edges normalised to Fa/2
    Ws = fst / (Fa/2);

    switch type
        case 'butter'
            [n, Wn] = buttord(Wp, Ws, Rp, Rs);
            [z, p, k] = butter(n, Wn);
        case 'ellip'
            n = ellipord(Wp, Ws, Rp, Rs);
            [z, p, k] = ellip(n, Rp, Rs, Wp);
        otherwise
            error('type must be ''butter'' or ''ellip''');
    end
    sos = zp2sos(z, p, k);                   % zeros, poles, gain -> second-order sections
end