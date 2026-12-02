% Phase 3 - Q24 and Q25: equivalent channel and impulse measurement
% Run this script from any current folder. It expects the project layout:
%   phase3.m, functions/, data/room_A.txt, results/

clear; close all; clc;
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'functions'));

%% Baseline converter configuration from the project handout
fs  = 16000;             % digital converter sampling rate (Hz)
Fa  = 192000;            % fine-grid sampling rate (Hz)
OSR = Fa / fs;           % 12 fine-grid samples per digital sample
fp  = 7200;              % audio passband edge (Hz)
fst = fs - fp;           % stopband edge (Hz)

% The Phase 1 design is elliptic, 5th order, represented in SOS form.
[sos, filterOrder] = design_lowpass('ellip', fp, fst, Fa);

% P describes the converter chain used by sound_system.
% Quantisers are disabled for Q25; static gains are retained as the Phase 2
% calibrated values, but have no effect while the quantisers are disabled.
P.OSR = OSR;
P.rec = sos;              % DAC reconstruction filter
P.aa  = sos;              % ADC anti-aliasing filter
P.BD  = Inf;              % no DAC quantisation for the impulse measurement
P.BA  = Inf;              % no ADC quantisation for the impulse measurement
P.GD  = 1.0182;           % Phase 2 calibrated far-end/DAC gain
P.GA  = 1.7889;           % Phase 2 calibrated near-end/ADC gain

if ~exist(fullfile(root, 'results'), 'dir')
    mkdir(fullfile(root, 'results'));
end

fprintf('Phase 3 Q24-Q25 baseline\n');
fprintf('fs = %g Hz, Fa = %g Hz, OSR = %g\n', fs, Fa, OSR);
fprintf('Elliptic filter order = %d, SOS sections = %d\n', filterOrder, size(sos,1));

%% Q24: why the complete chain is an equivalent discrete-time LTI system
% With quantisation disabled and the AGC gains held constant, each block is
% linear and time invariant:
%   x[n] -> DAC hold/reconstruction -> room convolution -> ADC AA filter
%        -> sampling at n*Ts.
% Therefore the cascade is LTI. If p_DAC(t) is the DAC pulse response,
% h_c(t) the room response and g_AA(t) the ADC AA-filter response, then
%   h_tot(t) = p_DAC(t) * h_c(t) * g_AA(t),
% and the equivalent sampled channel is h[n] = h_tot(n*Ts).
% Assumptions: room and filters are time-invariant; all blocks are linear;
% sampling clocks are synchronized with fixed phase; no clipping or
% quantisation; AGC gains are fixed (not adapting during the signal); and
% near-end speech/noise are zero when defining the far-end channel.

fprintf('\nQ24 assumptions used for the measured channel:\n');
fprintf('  fixed room and fixed LTI converter filters; fixed sampling phase;\n');
fprintf('  quantisers disabled, no clipping, fixed AGC gains; sc = 0 and sigma_v = 0.\n');

%% Q25: measure h[n] by applying a digital unit impulse
% Load the supplied baseline room: each row is [path delay in seconds, gain].
R = load(fullfile(root, 'data', 'room_A.txt'));
tau = R(:,1);
a   = R(:,2);

% Convert the room paths to the fine-grid impulse response. Multiple paths
% that round to the same fine-grid sample are added together.
hc = accumarray(round(tau * Fa) + 1, a, [max(round(tau * Fa) + 1), 1]);

% The project baseline channel length is N = 1024 taps (64 ms at 16 kHz).
N = 1024;
xImpulse = zeros(N,1);
xImpulse(1) = 1;          % delta[n]

% Q25 explicitly requires no noise and no quantisation.
sc = [];
sigma_v = 0;
d = sound_system(xImpulse, hc, sc, sigma_v, P);

% The first N output samples are the specified 1024-tap equivalent channel.
h = d(1:N);
n = (0:N-1)';
t_ms = n / fs * 1000;

% Report the strongest discrete-time tap and compare with the direct path.
[largestTap, iLargest] = max(abs(h));
tLargest_ms = (iLargest - 1) / fs * 1000;
[directDelay_s, iDirect] = min(tau);
fprintf('\nQ25 measured channel:\n');
fprintf('  direct room path = %.4f ms (gain %.4f)\n', ...
    directDelay_s*1000, a(iDirect));
fprintf('  largest |h[n]| tap = n = %d, t = %.4f ms, h[n] = %.8g\n', ...
    iLargest-1, tLargest_ms, h(iLargest));
fprintf('  measured channel length = %d taps (%.1f ms)\n', N, N/fs*1000);

% Plot the equivalent discrete-time channel and the original analog room paths.
fig = figure('Name', 'Q25 equivalent channel and room paths');
subplot(2,1,1);
stem(t_ms, h, 'Marker', 'none'); hold on; grid on;
plot(tLargest_ms, h(iLargest), 'ro', 'MarkerFaceColor', 'r');
xlabel('Time (ms)'); ylabel('h[n]');
title('Measured equivalent discrete-time channel h[n]');
legend('h[n]', 'largest-magnitude tap', 'Location', 'best');

subplot(2,1,2);
stem(tau*1000, a, 'Marker', 'none'); grid on;
xlabel('Path delay (ms)'); ylabel('Path gain');
title('Original analog room paths');

saveas(fig, fullfile(root, 'results', 'Q25_channel_and_room_paths.png'));

% Save the measured channel and key parameters for Phase 3 Q26 onward.
save(fullfile(root, 'results', 'phase3_channel.mat'), ...
    'h', 'fs', 'Fa', 'OSR', 'fp', 'P', 'tau', 'a', 'hc');

fprintf('\nSaved:\n');
fprintf('  results/Q25_channel_and_room_paths.png\n');
fprintf('  results/phase3_channel.mat\n');
fprintf('\nQ24-Q25 completed.\n');
