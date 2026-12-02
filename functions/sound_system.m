function d = sound_system(x, hc, sc, sigma_v, P)
% SOUND_SYSTEM  Complete DAC -> room -> microphone -> ADC model.
%
%   d = sound_system(x, hc, sc, sigma_v, P)
%
% Inputs
%   x       : far-end digital samples x[n] (column or row vector)
%   hc      : room impulse response on the fine grid Fa (column or row)
%   sc      : near-end talker on the fine grid Fa; use [] for no near-end talker
%   sigma_v : standard deviation of white microphone noise on the fine grid
%   P       : converter parameter structure with fields:
%               OSR : Fa/fs, integer
%               rec : DAC reconstruction-filter SOS matrix ( [] = no filter )
%               aa  : ADC anti-alias-filter SOS matrix ( [] = no filter )
%               BD  : DAC quantiser bits ( Inf = quantiser disabled )
%               BA  : ADC quantiser bits ( Inf = quantiser disabled )
%               GD  : DAC static AGC gain
%               GA  : ADC static AGC gain
%
% Output
%   d       : microphone ADC samples, at fs
%
% The room convolution is full convolution so that its complete echo tail is
% retained. Near-end speech and microphone noise are added on the fine grid.
% The function deliberately uses the existing dac_model and adc_model so the
% Phase 3 model stays consistent with Phases 1 and 2.

    % ---- Validate and convert input vectors to columns ----
    x  = x(:);
    hc = hc(:);

    if isempty(x)
        error('sound_system:EmptyInput', 'x must contain at least one sample.');
    end
    if isempty(hc)
        error('sound_system:EmptyRoom', 'hc must contain at least one sample.');
    end
    if ~isscalar(sigma_v) || sigma_v < 0
        error('sound_system:InvalidNoise', 'sigma_v must be a nonnegative scalar.');
    end
    required = {'OSR','rec','aa','BA','BD','GD','GA'};
    for k = 1:numel(required)
        if ~isfield(P, required{k})
            error('sound_system:MissingParameter', ...
                'P is missing the required field ''%s''.', required{k});
        end
    end
    if P.OSR < 1 || P.OSR ~= round(P.OSR)
        error('sound_system:InvalidOSR', 'P.OSR must be a positive integer.');
    end

    % ---- DAC: quantisation (if enabled), zero-order hold and reconstruction ----
    [xc, ~, ~] = dac_model(x, P.OSR, P.rec, P.BD, P.GD);
    xc = xc(:);

    % ---- Acoustic room: continuous-time room represented on the Fa grid ----
    mc = conv(xc, hc, 'full');

    % ---- Add near-end talker on the same fine grid (or silence if sc = []) ----
    if isempty(sc)
        sc = zeros(0,1);
    else
        sc = sc(:);
    end
    L = max(length(mc), length(sc));
    if length(mc) < L
        mc(end+1:L,1) = 0;
    end
    if length(sc) < L
        sc(end+1:L,1) = 0;
    end
    mc = mc + sc;

    % ---- Add white microphone noise before the ADC anti-aliasing filter ----
    if sigma_v > 0
        mc = mc + sigma_v * randn(size(mc));
    end

    % ---- ADC: anti-aliasing filter, downsampling and quantisation (if enabled) ----
    d = adc_model(mc, P.OSR, P.aa, P.BA, P.GA);
    d = d(:);
end
