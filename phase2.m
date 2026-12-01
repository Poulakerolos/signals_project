% phase2_q17_q21.m  -  Phase 2, Q17 to Q21 (the room)
%        room_A.txt, and the Signal Processing Toolbox (fftfilt, findpeaks).
clear; close all; clc;
addpath(fullfile(fileparts(mfilename('fullpath')), 'functions'));

fs     = 16000;                         % baseline converter rate
fp     = 7200;                          % fp of Q9 (change it if your Q9 gave another value)
listen = false;                         % true = play the sounds

[ac, sc, fr, Fa] = get_voices();        % voices on the fine grid (Fa = 192 kHz)
clear ac;
exB = sc(122*Fa+1 : 137*Fa);            % excerpt of Researcher B: 122 s to 137 s
clear sc;

% the baseline room: one line per path = [delay (s), gain]
R   = load(data_file('room_A.txt'));
tau = R(:,1)';                          % delays (row vector)
a   = R(:,2)';                          % gains  (row vector)

% impulse response on the fine grid: gain a(i) at index round(tau(i)*Fa)
room_grid = @(tau, a) accumarray(round(tau(:)*Fa) + 1, a(:));
hc = room_grid(tau, a);

% helpers: fine grid -> fr for listening (ideal sampler), and level control
tofr = @(y) adc_model(y, Fa/fr, [], Inf, 1);
nrm  = @(y) y / max(1, max(abs(y)));

%% ================= Q17: the paths of the room =================
[t0, i0] = min(tau);                    % the direct path is the earliest one
fprintf('Direct path: %.4f ms = %.2f sampling periods (fs = 16 kHz) = %d grid points (gain %.2f)\n', ...
        t0*1000, t0*fs, round(t0*Fa), a(i0));

figure;
subplot(2,1,1);
stem(tau*1000, a, 'MarkerSize', 3); grid on;
xlabel('Delay (ms)'); ylabel('Path gain');
title('Paths of the baseline room');
subplot(2,1,2);
stem(tau*1000, a, 'MarkerSize', 4); grid on; xlim([0 10]);
xlabel('Delay (ms)'); ylabel('Path gain');
title('Zoom: direct path and early reflections');
saveas(gcf, results_file('Q17_paths.png'));

%% ================= Q18: listen to the room =================
% baseline room applied to the excerpt of B (fftfilt = fast convolution)
y0 = fftfilt(hc, [exB; zeros(length(hc)-1, 1)]);
audiowrite(results_file('Q18_excerpt.wav'),  nrm(tofr(exB)), fr);
audiowrite(results_file('Q18_baseline_room.wav'), nrm(tofr(y0)), fr);

% two-path rooms: gains [1 0.7], second path 1 ms, 30 ms and 300 ms after the first
d2   = [0.001 0.030 0.300];
fmax = [8000 500 50];                   % frequency range of each plot (Hz)
y2   = cell(1,3);
figure;
for j = 1:3
    h2 = accumarray(round([0; d2(j)]*Fa) + 1, [1; 0.7]);
    y2{j} = fftfilt(h2, [exB; zeros(length(h2)-1, 1)]);
    audiowrite(results_file(sprintf('Q18_two_path_%dms.wav', round(d2(j)*1000))), nrm(tofr(y2{j})), fr);

    subplot(2,3,j);                     % impulse response
    stem([0 d2(j)]*1000, [1 0.7]); grid on;
    xlabel('Time (ms)'); ylabel('Gain');
    title(sprintf('Impulse response, spacing %d ms', round(d2(j)*1000)));
    ylim([0 1.2]);

    f  = linspace(0, fmax(j), 5000);    % frequency response  Hc(f) = 1 + 0.7 exp(-j 2 pi f d)
    Hf = 1 + 0.7*exp(-1j*2*pi*f*d2(j));
    subplot(2,3,3+j);
    plot(f, 20*log10(abs(Hf))); grid on;
    xlabel('Frequency (Hz)'); ylabel('|H_c(f)| (dB)');
    title('Frequency response (comb)');
end
saveas(gcf, results_file('Q18_two_path.png'));

if listen
    lbl = {'excerpt of B', 'baseline room', 'two paths, 1 ms', 'two paths, 30 ms', 'two paths, 300 ms'};
    snd = {tofr(exB), tofr(y0), tofr(y2{1}), tofr(y2{2}), tofr(y2{3})};
    for k = 1:5
        fprintf('Playing: %s\n', lbl{k});
        s = nrm(snd{k});  sound(s, fr);  pause(length(s)/fr + 1);
    end
end
clear y0 y2 exB;

%% ================= Q19: frequency response =================
% formula:  Hc(f) = sum_i a_i exp(-j 2 pi f tau_i)
nfft = 2^18;
f    = (0:nfft/2)' * Fa / nfft;         % frequency axis (Hz), resolution 0.73 Hz
band = f <= fs/2;                       % compare up to fs/2
fb   = f(band);

Hgrid = fft(hc, nfft);                  % DFT of the grid vector (hc already equals delta * hc(m*delta))
Hgrid = Hgrid(1:nfft/2+1);
Hform = exp(-1j*2*pi*fb*tau) * a(:);    % the formula with the exact delays

dif = max(abs(20*log10(abs(Hgrid(band))./abs(Hform))));
fprintf('\nQ19: largest difference between the formula and the DFT of hc up to fs/2: %.3f dB\n', dif);

figure;
plot(fb/1000, 20*log10(abs(Hform)), 'b', fb/1000, 20*log10(abs(Hgrid(band))), 'r--'); grid on;
xlabel('Frequency (kHz)'); ylabel('|H_c(f)| (dB)');
title('Baseline room: formula (blue) and DFT of the grid vector (red)');
legend('formula', 'DFT of h_c');
saveas(gcf, results_file('Q19_baseline.png'));

% highest peak of |Hc(f)| below fp
m = fb <= fp;
fm = fb(m);  Hm = abs(Hform(m));
[pk, ip] = max(Hm);
fprintf('Highest peak below fp = %d Hz: |Hc| = %.3f (%.2f dB) at f = %.1f Hz\n', fp, pk, 20*log10(pk), fm(ip));

% two-path room (gains 1 and 0.7, spacing 1 ms): |Hc|^2 = 1.49 + 1.4 cos(2 pi f d)
d  = 0.001;
h1 = accumarray(round([0; d]*Fa) + 1, [1; 0.7]);
H1 = fft(h1, nfft);  H1 = H1(1:nfft/2+1);
[~, loc] = findpeaks(-abs(H1(band)), fb, 'MinPeakDistance', 500);     % minima of |H1|
fn = ((0:numel(loc)-1)' + 0.5) / d;                                    % theory: (k + 1/2)/d
fprintf('\nNotches of the two-path room (theory: f = (k+1/2)/d, |Hc| = 1 - 0.7 = 0.3)\n');
fprintf('   theory (Hz)   measured (Hz)   |Hc| measured\n');
for k = 1:numel(loc)
    [~, ii] = min(abs(fb - loc(k)));
    fprintf('   %9.1f   %12.1f   %10.4f\n', fn(k), loc(k), abs(H1(ii)));
end

figure;
plot(fb/1000, 20*log10(abs(H1(band)))); hold on; grid on;
plot(fn/1000, 20*log10(0.3)*ones(size(fn)), 'ro');
xlabel('Frequency (kHz)'); ylabel('|H_c(f)| (dB)');
title('Two-path room, 1 ms: comb filter (red: theoretical notch depth, 0.3)');
saveas(gcf, results_file('Q19_comb.png'));

%% ================= Q20: a 1 kHz cosine through the room =================
f0 = 1000;
t  = (0:Fa-1)' / Fa;                    % 1 s on the fine grid
xin  = cos(2*pi*f0*t);
yout = fftfilt(hc, xin);

idx = (0.1*Fa+1) : (0.9*Fa);            % steady state, 800 whole periods
ph  = exp(-1j*2*pi*f0*t(idx));
c   = 2*mean(yout(idx) .* ph);          % complex amplitude: |c| = amplitude, angle(c) = phase
fprintf('\nQ20: measured amplitude = %.4f, phase = %.2f deg\n', abs(c), angle(c)*180/pi);

H0  = sum(a .* exp(-1j*2*pi*f0*tau));                   % formula, exact delays
tG  = round(tau*Fa) / Fa;                               % delays rounded to the grid
H0g = sum(a .* exp(-1j*2*pi*f0*tG));                    % formula, grid delays (what the simulation uses)
fprintf('     Hc(f0), exact delays : |Hc| = %.4f, phase = %.2f deg\n', abs(H0),  angle(H0)*180/pi);
fprintf('     Hc(f0), grid delays  : |Hc| = %.4f, phase = %.2f deg\n', abs(H0g), angle(H0g)*180/pi);

ii = idx(1) : idx(1) + round(0.003*Fa);                 % 3 ms of the steady state
figure;
plot(t(ii)*1000, xin(ii), 'b', t(ii)*1000, yout(ii), 'r'); grid on;
xlabel('Time (ms)'); ylabel('Amplitude');
title('1 kHz cosine: input (blue) and room output (red)');
legend('input', 'output');
saveas(gcf, results_file('Q20_cosine.png'));

%% ================= Q21: 500 Hz square wave through the two-path room =================
f0 = 500;
M  = Fa / f0;                           % samples per period (384)
mm = (0:Fa-1)';
xsq = 1 - 2*(mod(mm, M) >= M/2);        % square wave, +1 / -1
ysq = fftfilt(h1, xsq);                 % h1 = two-path room, 1 ms

idx  = (0.1*Fa+1) : (0.9*Fa);           % whole periods only
Nseg = length(idx);
Xi = fft(xsq(idx));
Yo = fft(ysq(idx));

kh   = (1:2:9)';                        % first five odd harmonics
bins = kh*f0*Nseg/Fa + 1;               % bin of the harmonic k*f0
Ain  = 2*abs(Xi(bins)) / Nseg;          % measured amplitudes
Aout = 2*abs(Yo(bins)) / Nseg;

Ath_in  = 4 ./ (pi*kh);                                         % square wave: 4/(pi k)
Hth     = abs(1 + 0.7*exp(-1j*2*pi*kh*f0*d));                   % |Hc(k f0)|
Ath_out = Hth .* Ath_in;

fprintf('\nQ21: harmonics of the 500 Hz square wave\n');
fprintf('  k   f (Hz)   in: theory  measured   |Hc|   out: theory  measured\n');
for i = 1:5
    fprintf('  %d  %6d   %9.4f  %8.4f  %6.3f   %9.4f  %8.4f\n', kh(i), kh(i)*f0, ...
            Ath_in(i), Ain(i), Hth(i), Ath_out(i), Aout(i));
end

ii = idx(1) : idx(1) + round(0.006*Fa);                         % 6 ms = 3 periods
figure;
plot(mm(ii)/Fa*1000, xsq(ii), 'b', mm(ii)/Fa*1000, ysq(ii), 'r'); grid on;
xlabel('Time (ms)'); ylabel('Amplitude'); ylim([-1.3 1.3]);
title('500 Hz square wave: input (blue) and two-path room output (red)');
legend('input', 'output');
saveas(gcf, results_file('Q21_square.png'));

%% ================= Q22: talker echo (append to phase2.m, needs ac, Fa, fs, fp, hc, data/functions on path) =================
% NOTE: ac was cleared earlier in phase2.m -> reload it here
[ac, sc, fr, Fa] = get_voices();  clear sc;
OSR = Fa/fs;  BA = 14;  BD = 14;
[sos, ~] = design_lowpass('ellip', fp, fs-fp, Fa);       % 5th-order elliptic, spec (4)

% ---- Step 1: room level (no quantisers, no sc): echo 6 dB below x for white noise rms 0.25
rng(1);  w = randn(32000,1);  w = 0.25*w/sqrt(mean(w.^2));
chain = @(x, k, BDv, GDv, BAv, GAv) adc_model(room_out(dac_model(x,OSR,sos,BDv,GDv), k*hc), OSR, sos, BAv, GAv);
sk = 1001:length(w);
d0 = chain(w, 1, Inf, 1, Inf, 1);
k  = 10^(-6/20) * sqrt(mean(w(sk).^2)/mean(d0(sk).^2));   % common factor on all path gains
fprintf('Room factor k = %.4f\n', k);

% ---- Step 2: AGC calibration of near-end DAC and ADC (p = 0)
d1 = chain(w, k, Inf, 1, Inf, 1);
GD = agc_gain(w, 0);   GA = agc_gain(d1, 0);
fprintf('GD = %.4f, GA = %.4f\n', GD, GA);

% ---- Step 3: check with AGC + quantisers
d2 = chain(w, k, BD, GD, BA, GA);
fprintf('ERL with converters: %.2f dB\n', 10*log10(mean(w(sk).^2)/mean(d2(sk).^2)));

% ---- Q22
exA = ac(60*Fa+1 : 75*Fa);  clear ac;
GF  = agc_gain(adc_model(exA, OSR, sos, Inf, 1), 0);       % far-end ADC calibrated on the far-end voice
x   = adc_model(exA, OSR, sos, BA, GF);
d   = chain(x, k, BD, GD, BA, GA);
ERL = 10*log10(mean(x.^2)/mean(d.^2));
fprintf('Q22: echo return loss for the voice = %.2f dB\n', ERL);

mix = @(T, att) x + [zeros(round(T*fs),1); d(1:end-round(T*fs))] * 10^(-att/20);
cases = [0.02 0; 0.1 0; 0.3 0; 0.3 10; 0.3 20; 0.3 30; 0.3 40; 0.1 10; 0.1 20; 0.1 30; 0.1 40];
M = cell(size(cases,1),1);
for i = 1:size(cases,1), M{i} = mix(cases(i,1), cases(i,2)); end
pk = max(cellfun(@(m) max(abs(m)), M));
for i = 1:size(cases,1)
    audiowrite(results_file(sprintf('Q22_T%03d_att%d.wav', round(cases(i,1)*1000), cases(i,2))), M{i}/pk, fs);
    if listen, sound(M{i}/pk, fs); pause(length(x)/fs + 1); end
end

% local function (put at the END of phase2.m, or in functions/room_out.m)
function y = room_out(xc, h)
    y = fftfilt(h, [xc; zeros(length(h)-1,1)]);  y = y(1:length(xc));
end

%% ================= Q23: howling (append after the Q22 section of phase2.m) =================
% Needs from Q22: k (room factor), sos, OSR, BA, BD, GD, GA, hc.   Put functions/room_out.m and howl_sim.m
% in functions/ and DELETE the local room_out at the end of phase2.m (one function per file).
D  = 1600;  Kb = 100;                                   % 100 ms round trip, 10 s = 100 blocks
hcs = k*hc;
[~, scAll, ~, ~] = get_voices();
talk = scAll(122*Fa+1 : 124*Fa);  clear scAll;          % first 2 s of the excerpt of B
rng(2);
mic = 0.0152*randn(Kb*D*OSR, 1);                        % white microphone noise on the fine grid
mic(1:2*Fa) = mic(1:2*Fa) + talk;                       % talker for 2 s, then silence
tb  = (0:Kb-1)' * D/fs;                                 % time of each 100 ms frame (s)

lvl    = @(d) 10*log10(mean(reshape(d, D, []).^2, 1)' + 1e-20);   % level per 100 ms frame (dB)
% "keeps growing" = at the end the level is > 6 dB above the lowest level reached after the talker stopped
grows  = @(L) L(end) - min(L(tb > 2.2)) > 6;
sim    = @(gdB) howl_sim(10^(gdB/20), hcs, sos, OSR, BD, GD, BA, GA, mic, D, Kb);

% ---- search gcrit: scan up in 0.5 dB steps until it grows, then bisect to 0.25 dB
gs = -10;
while ~grows(lvl(sim(gs))) && gs < 12, gs = gs + 0.5; end
lo = gs - 0.5;  hi = gs;
fprintf('first growing step: %.1f dB\n', gs);
while hi - lo > 0.25
    mid = (lo+hi)/2;
    if grows(lvl(sim(mid))), hi = mid; else, lo = mid; end
end
gcrit_dB = (lo+hi)/2;
fprintf('Q23: gcrit = %.2f dB (+-0.25)  (g = %.3f)\n', gcrit_dB, 10^(gcrit_dB/20));

% ---- theory check: tone at the highest peak of |Hc|, loop gain = g * k * |Hc|max  ->  gcrit ~ -20log10(k*|Hc|max)
fpk = fm(ip);  Hpk = Hm(ip);                            % from Q19 (peak below fp, unscaled room)
fprintf('     Q19 peak: %.1f Hz, |Hc| = %.3f  ->  predicted gcrit = %.2f dB\n', fpk, Hpk, -20*log10(k*Hpk));

% ---- the four listening cases + level plot
off  = [-6 -1 1 3];
cols = lines(4);  dd = cell(1,4);
figure; hold on; grid on;
for j = 1:4
    dd{j} = sim(gcrit_dB + off(j));
    L = lvl(dd{j});
    plot(tb, L, 'Color', cols(j,:), 'LineWidth', 1.2);
    pkv = max(abs(dd{j}));
    audiowrite(results_file(sprintf('Q23_gcrit%+ddB.wav', off(j))), dd{j}/max(1,pkv), fs);
    if listen, sound(dd{j}/max(1,pkv), fs); pause(Kb*D/fs + 1); end
end
xlabel('Time (s)'); ylabel('Level of d[n] (dB), 100 ms frames');
title(sprintf('Howling loop, g_{crit} = %.2f dB', gcrit_dB));
legend(arrayfun(@(o) sprintf('g_{crit} %+d dB', o), off, 'UniformOutput', false), 'Location', 'best');
saveas(gcf, results_file('Q23_levels.png'));

% ---- frequency and growth rate (case +1 dB)
L1 = lvl(dd{3});
seg = dd{3}(end-2*fs+1:end);                            % last 2 s
Sg = abs(fft(seg .* hann(length(seg)), 2^18));  ff = (0:2^17)' * fs / 2^18;
[~, im] = max(Sg(1:2^17+1));
fprintf('     growing tone at %.1f Hz (Q19 peak %.1f Hz)\n', ff(im), fpk);
ok = find(tb > 2.2 & L1 > min(L1(tb > 2.2)) + 10 & L1 < max(L1) - 10);   % exponential part, away from floor and clipping
if numel(ok) >= 3
    pf = polyfit(tb(ok), L1(ok), 1);
    fprintf('     growth rate at gcrit+1 dB: %.1f dB/s (expected about 10 dB/s per dB above gcrit)\n', pf(1));
else
    fprintf('     too few frames in the exponential part: look at the plot and fit by hand\n');
end

