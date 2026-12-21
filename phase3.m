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
% phase3_q26_q27.m  -  Phase 3, Q26 and Q27
% Run Q24-Q25 first: it saves results/phase3_channel.mat (P, hc, tau, a, fs, Fa, ...).
% Needs your functions: sound_system (and the converter models it uses).
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'functions'));

S   = load(fullfile(root, 'results', 'phase3_channel.mat'));
fs  = S.fs;   Fa = S.Fa;   OSR = S.OSR;   fp = S.fp;
P   = S.P;                               % converters WITH the anti-aliasing filter
tau = S.tau;  a  = S.a;    hc  = S.hc;   % room: paths and fine-grid impulse response
Ts  = 1/fs;

P0    = P;
P0.aa = [];                              % converters WITHOUT the anti-aliasing filter

%% ================= Q26: sound_system against filter(h,1,x) =================
rng(1);
M = 32000;
x = 0.25 * randn(M,1);                   % white noise, r.m.s. 0.25 (no quantisers, no noise, no near-end voice)

cfgs  = {P, P0};
cname = {'with anti-aliasing filter', 'without anti-aliasing filter'};
Nlist = [1024 4096];                     % length of h: the project value, and a long one
errLong = cell(1,2);

fprintf('Q26: difference between sound_system and filter(h,1,x), relative to the output of sound_system\n');
for c = 1:2
    d = sound_system(x, hc, [], 0, cfgs{c});
    d = d(1:M);
    for j = 1:2
        h = measure_h(Nlist(j), hc, cfgs{c});       % h[n] from a digital impulse
        y = filter(h, 1, x);
        e = d - y;
        fprintf('  %-30s N = %4d taps: %8.1f dB   (largest |e| = %.2e)\n', ...
                cname{c}, Nlist(j), 10*log10(sum(e.^2)/sum(d.^2)), max(abs(e)));
        if j == 2, errLong{c} = e; end
    end
end

figure; hold on; grid on;
semilogy(abs(errLong{1}) + 1e-20, 'b');
semilogy(abs(errLong{2}) + 1e-20, 'r');
set(gca, 'YScale', 'log');
xlabel('Sample n'); ylabel('| d[n] - (h * x)[n] |');
title('Q26: difference between sound\_system and filter(h,1,x), N = 4096');
legend(cname, 'Location', 'best');
saveas(gcf, fullfile(root, 'results', 'Q26_difference.png'));

%% ================= Q27: DTFT of h[n] against the product of the analog responses =================
Nh = 4096;
h  = measure_h(Nh, hc, P);               % long channel, with the filters of the baseline
n  = (0:Nh-1)';
f  = (0:5:fs/2)';                        % 0 ... fs/2 (h is real, so negative frequencies are the mirror image)

H  = exp(-1j*2*pi*f*n.'*Ts) * h;         % DTFT of h[n]

tG = round(tau*Fa) / Fa;                 % the delays that the simulation really uses (rounded to the grid)

% (A) the formula of the question:  sinc(f Ts) exp(-j pi f Ts) Hrec(f) Hc(f) Haa(f)
GA = analog_response(f, P, tG, a, fs, Fa, false);

% (B) the same formula plus the images that fold into |f| < fs/2 (k = +-1, +-2, +-3)
GB = zeros(size(f));
for k = -3:3
    GB = GB + analog_response(f - k*fs, P, tG, a, fs, Fa, false);
end

% (C) formula (A) with the zero-order hold as it is computed on the fine grid
GC = analog_response(f, P, tG, a, fs, Fa, true);

% (D) both: grid hold and folded images
GD = zeros(size(f));
for k = -3:3
    GD = GD + analog_response(f - k*fs, P, tG, a, fs, Fa, true);
end

rel = @(A, B, m) 10*log10(sum(abs(A(m) - B(m)).^2) / sum(abs(A(m)).^2));
b1  = f <= fp;                           % audio band
b2  = f > fp;                            % between fp and fs/2

fprintf('\nQ27: relative difference (energy of the difference / energy of the DTFT)\n');
fprintf('  %-46s   0..fp      fp..fs/2\n', '');
names = {'(A) formula of the question', '(B) + folded images', '(C) + hold as computed on the fine grid', '(D) + both'};
G = {GA, GB, GC, GD};
for i = 1:4
    fprintf('  %-46s %7.1f dB  %7.1f dB\n', names{i}, rel(H, G{i}, b1), rel(H, G{i}, b2));
end

fprintf('\n  frequency   |H| (dB)   difference to (A) relative to |H|\n');
for fq = [1000 3000 5000 7000 7500 7900]
    [~, i] = min(abs(f - fq));
    fprintf('  %6d Hz   %7.2f    %7.1f dB\n', fq, 20*log10(abs(H(i))), 20*log10(abs(H(i) - GA(i))/abs(H(i))));
end

figure;
subplot(2,1,1); hold on; grid on;
plot(f/1000, 20*log10(abs(H)), 'b', 'LineWidth', 1.5);
plot(f/1000, 20*log10(abs(GA)), 'r--', 'LineWidth', 1.2);
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
title('Q27: DTFT of h[n] (blue) and the product of the analog responses (red)');
legend('DTFT of h[n]', 'sinc \cdot H_{rec} \cdot H_c \cdot H_{aa}', 'Location', 'southwest');
for v = [fp fs-fp]/1000, plot([v v], ylim, 'k:', 'HandleVisibility', 'off'); end

subplot(2,1,2); hold on; grid on;
plot(f/1000, 20*log10(abs(H)),      'Color', [0.6 0.6 0.6]);
plot(f/1000, 20*log10(abs(H - GA)), 'r',  'LineWidth', 1.2);
plot(f/1000, 20*log10(abs(H - GB)), 'm',  'LineWidth', 1.2);
plot(f/1000, 20*log10(abs(H - GC)), 'g',  'LineWidth', 1.2);
plot(f/1000, 20*log10(abs(H - GD)), 'k',  'LineWidth', 1.2);
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
title('Difference to the DTFT');
legend('|DTFT|', '(A) formula', '(B) + folded images', '(C) + grid hold', '(D) + both', 'Location', 'southwest');
saveas(gcf, fullfile(root, 'results', 'Q27_dtft_comparison.png'));

%% ================= local functions =================
function h = measure_h(Nh, hc, P)
% channel h[n] from a digital unit impulse (no noise, no quantisers, no near-end voice)
    d = sound_system([1; zeros(Nh-1, 1)], hc, [], 0, P);
    h = d(1:Nh);
end

function H = sos_resp(sos, f, Fa)
% frequency response (complex) of a filter in sos form that runs on the fine grid
    w = 2*pi*f(:)/Fa;
    H = ones(size(w));
    for k = 1:size(sos, 1)
        H = H .* freqz(sos(k,1:3), sos(k,4:6), w);
    end
end

function g = analog_response(f, P, tG, a, fs, Fa, gridHold)
% sinc(f Ts) exp(-j pi f Ts) Hrec(f) Hc(f) Haa(f), valid for |f| well below Fa/2
    f  = f(:);
    Ts = 1/fs;
    u  = f*Ts;
    sincf = ones(size(f));
    nz = u ~= 0;
    sincf(nz) = sin(pi*u(nz)) ./ (pi*u(nz));
    Hc = exp(-1j*2*pi*f*tG(:).') * a(:);            % room: sum of a_i exp(-j 2 pi f tau_i), grid delays
    g  = sincf .* exp(-1j*pi*f*Ts) .* sos_resp(P.rec, f, Fa) .* Hc .* sos_resp(P.aa, f, Fa);
    if gridHold
        % a hold of OSR points on the fine grid delays by (OSR-1)/2 grid points, not OSR/2:
        % ratio of the grid hold to the analog hold = exp(j pi f/Fa) * (pi f/Fa)/sin(pi f/Fa)
        w = pi*f/Fa;
        r = ones(size(f));
        nz = w ~= 0;
        r(nz) = w(nz) ./ sin(w(nz));
        g = g .* exp(1j*pi*f/Fa) .* r;
    end
end

% phase3_q28_q30.m  -  Phase 3, Q28 to Q30 (self-contained)
% Project layout:  phase3_q28_q30.m, functions/, data/room_A.txt, results/
% Run it from any folder. Needs: sound_system, design_lowpass, agc_gain in functions/.

clear; close all; clc;
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'functions'));
if ~exist(fullfile(root, 'results'), 'dir'), mkdir(fullfile(root, 'results')); end

% ---- baseline settings (shared by Q28, Q29, Q30)
fs = 16000;  Fa = 192000;  OSR = Fa/fs;  fp = 7200;
[sos, ~] = design_lowpass('ellip', fp, fs-fp, Fa);
P0.OSR = OSR;  P0.rec = sos;  P0.aa = sos;
P0.BD = Inf;   P0.BA = Inf;   P0.GD = 1;  P0.GA = 1;

%% ================= Q28: channel zeros and notches =================
% two-path room (gains 1 and 0.7, spacing 1 ms) on the fine grid
hc2 = accumarray(round([0; 0.001]*Fa) + 1, [1; 0.7]);

% 40-tap channel from a digital impulse
N  = 40;
d  = sound_system([1; zeros(N-1,1)], hc2, [], 0, P0);
h  = d(1:N);

z  = roots(h);                          % zeros of the 40-tap h[n]

fz     = angle(z) * fs/(2*pi);          % frequency of each zero (Hz)
near   = abs(z) > 0.8 & fz > 0;         % zeros close to the unit circle, positive frequency
[fzs, i] = sort(fz(near));  rz = abs(z(near));  rz = rz(i);
fprintf('Q28: theory radius = %.4f\n', 0.7^(1/16));
disp([fzs, rz]);                        % frequency (Hz), radius
disp(((0:7)'+0.5)/0.001);               % notch frequencies of Q19: 500, 1500, ...

figure; hold on; grid on; axis equal;
th = linspace(0, 2*pi, 400);
plot(cos(th), sin(th), 'k:');
plot(real(z), imag(z), 'bx');
plot(0, 0, 'r+');
xlabel('Real part'); ylabel('Imaginary part');
title('Zeros of the 40-tap channel');
legend('unit circle', 'zeros', 'poles (z = 0)');
saveas(gcf, fullfile(root, 'results', 'Q28_zeros.png'));

%% ================= Q29: ERL, AGC, noise =================
% original room (the file is in the data folder)
R   = load(fullfile(root, 'data', 'room_A.txt'));
tau = R(:,1);  a = R(:,2);
hcA = accumarray(round(tau*Fa) + 1, a);

% scaling factor k for an ERL of 6 dB
rng(1);
w  = randn(32000,1);  w = 0.25*w/sqrt(mean(w.^2));
sk = 1001:length(w);
d0 = sound_system(w, hcA, [], 0, P0);  d0 = d0(1:length(w));
k  = 10^(-6/20) * sqrt(mean(w(sk).^2)/mean(d0(sk).^2));
hcs = k*hcA;
fprintf('\nQ29: k = %.4f\n', k);

% ERL from the impulse response h
Nh = 4096;
d  = sound_system([1; zeros(Nh-1,1)], hcs, [], 0, P0);
h  = d(1:Nh);
fprintf('||h|| = %.4f, ERL = %.2f dB\n', norm(h), -20*log10(norm(h)));

% ERL measured directly
d1 = sound_system(w, hcs, [], 0, P0);  d1 = d1(1:length(w));
fprintf('ERL measured = %.2f dB\n', 10*log10(mean(w(sk).^2)/mean(d1(sk).^2)));

% GD, GA and their effect on h
GD = agc_gain(w, 0);   GA = agc_gain(d1, 0);
fprintf('GD = %.4f, GA = %.4f\n', GD, GA);

P1 = P0;  P1.GD = GD;  P1.GA = GA;
dG = sound_system([1; zeros(Nh-1,1)], hcs, [], 0, P1);
fprintf('max|h_with_gains - h| = %.2e\n', max(abs(dG(1:Nh) - h)));

P2 = P1;  P2.BD = 14;  P2.BA = 14;
dq = sound_system(w, hcs, [], 0, P2);  dq = dq(1:length(w));
fprintf('ERL with 14-bit quantisers = %.2f dB\n', 10*log10(mean(w(sk).^2)/mean(dq(sk).^2)));

% sigma_v for an ENR of 30 dB
Py        = mean(d1(sk).^2);
Pv_target = Py / 10^(30/10);
rng(3);
vt  = sound_system(zeros(200000,1), hcs, [], 1, P0);
Pv1     = mean(vt(2000:end).^2);
sigma_v = sqrt(Pv_target / Pv1);
fprintf('Py = %.4e, Pv target = %.4e, sigma_v = %.5f\n', Py, Pv_target, sigma_v);

% verify the ENR
rng(4);
dn   = sound_system(w, hcs, [], sigma_v, P2);  dn = dn(1:length(w));
dc   = sound_system(w, hcs, [], 0,       P2);  dc = dc(1:length(w));
vout = dn - dc;
fprintf('verified ENR = %.2f dB\n', 10*log10(mean(dc(sk).^2)/mean(vout(sk).^2)));
fprintf('ERL with noise = %.2f dB\n', 10*log10(mean(w(sk).^2)/mean(dn(sk).^2)));

%% ================= Q30: oversampling ratio =================
% uses fs, fp, tau, a, k from Q29 above
Fl = [64 96 192 384 768]*1000;
Nh = 1024;
hF = zeros(Nh, numel(Fl));
for i = 1:numel(Fl)
    Fi = Fl(i);  Oi = Fi/fs;
    [sosi, ni] = design_lowpass('ellip', fp, fs-fp, Fi);      % redesign the filter for this Fa
    Pi = struct('OSR', Oi, 'rec', sosi, 'aa', sosi, 'BD', Inf, 'BA', Inf, 'GD', 1, 'GA', 1);
    hci = accumarray(round(tau*Fi)+1, k*a);                   % room on the new fine grid
    di  = sound_system([1; zeros(Nh-1,1)], hci, [], 0, Pi);
    hF(:,i) = di(1:Nh);
    fprintf('Fa = %3d kHz, OSR = %2d, elliptic order = %d\n', Fi/1000, Oi, ni);
end

% compare with the 768 kHz reference
href = hF(:, end);
err  = zeros(1, numel(Fl)-1);
fprintf('\n Fa(kHz)  OSR  error to 768 kHz (dB)  largest tap (ms)\n');
for i = 1:numel(Fl)-1
    err(i)  = 10*log10(sum((hF(:,i)-href).^2)/sum(href.^2));
    [~, im] = max(abs(hF(:,i)));
    fprintf(' %7d  %3d  %20.1f  %16.4f\n', Fl(i)/1000, Fl(i)/fs, err(i), (im-1)/fs*1000);
end

tm  = (0:Nh-1)'/fs*1000;
cl  = lines(4);
leg = {'64 kHz','96 kHz','192 kHz','384 kHz'};
out = @(name) fullfile(root, 'results', name);

% (a) first 6 ms
figure; hold on; grid on;
plot(tm(1:100), href(1:100), 'k', 'LineWidth', 2);
for i = 1:4, plot(tm(1:100), hF(1:100,i), '--', 'Color', cl(i,:)); end
xlabel('Time (ms)'); ylabel('h[n]');
title('First 6 ms of h[n] for different Fa');
legend(['768 kHz', leg]);
print(gcf, out('Q30_a_h.png'), '-dpng', '-r200');

% (b) zoom on the direct sound
idx = 22:38;
figure; hold on; grid on;
plot(tm(idx), href(idx), 'k-o', 'LineWidth', 2);
for i = 1:4, plot(tm(idx), hF(idx,i), '--s', 'Color', cl(i,:)); end
xlabel('Time (ms)'); ylabel('h[n]');
title('Zoom on the direct sound');
legend(['768 kHz', leg]);
print(gcf, out('Q30_b_zoom.png'), '-dpng', '-r200');

% (c) difference from the reference
figure; hold on; grid on;
for i = 1:4, plot(tm(1:100), hF(1:100,i)-href(1:100), 'Color', cl(i,:), 'LineWidth', 1.2); end
xlabel('Time (ms)'); ylabel('h_{Fa}[n] - h_{768}[n]');
title('Difference to the 768 kHz reference');
legend(leg);
print(gcf, out('Q30_c_diff.png'), '-dpng', '-r200');

% (d) error versus Fa
figure;
semilogx(Fl(1:4)/1000, err, 'o-', 'LineWidth', 1.5); grid on;
set(gca, 'XTick', Fl(1:4)/1000);
xlabel('Fa (kHz)'); ylabel('Error to 768 kHz (dB)');
title('Relative error of h[n]');
print(gcf, out('Q30_d_error.png'), '-dpng', '-r200');