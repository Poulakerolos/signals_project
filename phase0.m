% Phase 0: Q1 to Q6
% Needs (in functions/): data_file, results_file, get_voices, my_up, sinc_interp.
clear; close all; clc;
addpath(fullfile(fileparts(mfilename('fullpath')), 'functions'));

resDir  = fileparts(results_file('dummy.txt'));
if ~exist(resDir, 'dir'), mkdir(resDir); end
logFile = results_file('phase0_log.txt');
if exist(logFile, 'file'), delete(logFile); end
diary(logFile);
R = struct();

names  = {'Researcher A', 'Researcher B'};
colors = {'b', 'r'};

%% ---------------- Q1: read both files ----------------
[A, frA] = audioread(data_file('ResearcherA.wav'));
[B, frB] = audioread(data_file('ResearcherB.wav'));
infoA = audioinfo(data_file('ResearcherA.wav'));
infoB = audioinfo(data_file('ResearcherB.wav'));

fprintf('A: fr = %d Hz, %d samples, %d channel(s), %.2f s\n', frA, size(A,1), size(A,2), size(A,1)/frA);
fprintf('B: fr = %d Hz, %d samples, %d channel(s), %.2f s\n', frB, size(B,1), size(B,2), size(B,1)/frB);
R.nSamples  = [size(A,1) size(B,1)];
R.nChannels = [size(A,2) size(B,2)];

if size(A,2) == 2
    stepA = 2 / 2^infoA.BitsPerSample;
    R.channelDiffA = max(abs(A(:,1) - A(:,2)));
    fprintf('A: max difference between channels = %g (step = %g)\n', R.channelDiffA, stepA);
end
if size(B,2) == 2
    stepB = 2 / 2^infoB.BitsPerSample;
    R.channelDiffB = max(abs(B(:,1) - B(:,2)));
    fprintf('B: max difference between channels = %g (step = %g)\n', R.channelDiffB, stepB);
end

A = A(:,1);
B = B(:,1);
fr = frA;
R.fr = fr;
x = {A, B};

%% ---------------- Q2: time axis, plot, speaking intervals ----------------
tA = (0:length(A)-1)' / fr;
tB = (0:length(B)-1)' / fr;

pieceLen = 0.1;
frame = round(pieceLen * fr);
active = cell(1,2);

for i = 1:2
    nPieces = floor(length(x{i}) / frame);
    pw = zeros(nPieces, 1);
    for m = 1:nPieces
        piece = x{i}((m-1)*frame+1 : m*frame);
        pw(m) = mean(piece.^2);
    end
    active{i} = pw > 0.01 * max(pw);

    for m = 2:nPieces-1
        if active{i}(m) && ~active{i}(m-1) && ~active{i}(m+1)
            active{i}(m) = false;
        end
    end
end

starts = cell(1,2);
ends   = cell(1,2);
for i = 1:2
    dd = diff([0; active{i}; 0]);
    starts{i} = (find(dd == 1) - 1) * pieceLen;
    ends{i}   = (find(dd == -1) - 1) * pieceLen;
    fprintf('%s speaks in %d intervals (start, end in s):\n', names{i}, length(starts{i}));
    fprintf('   %7.1f  %7.1f\n', [starts{i} ends{i}]');
end

n = min(length(active{1}), length(active{2}));
both = active{1}(1:n) & active{2}(1:n);
overlapTime = sum(both) * pieceLen;
fprintf('Total overlap = %.1f s out of %.2f s\n', overlapTime, length(A)/fr);
if overlapTime == 0
    disp('The speakers never overlap.');
else
    disp('Overlap found at these times (s):');
    disp(((find(both) - 1) * pieceLen)');
end
R.starts = starts;  R.ends = ends;  R.overlapTime = overlapTime;

figure; hold on; grid on;
plot(tA, A, 'b');
plot(tB, B, 'r');
for k = 1:length(starts{1})
    plot([starts{1}(k) ends{1}(k)], [1.05 1.05], 'b', 'LineWidth', 4);
end
for k = 1:length(starts{2})
    plot([starts{2}(k) ends{2}(k)], [1.12 1.12], 'r', 'LineWidth', 4);
end
xlabel('Time (s)'); ylabel('Amplitude');
title('Researcher A (blue) and B (red); thick lines = speaking');
legend('Researcher A', 'Researcher B');
ylim([-1 1.2]);
saveas(gcf, results_file('Q2_voices.png'));

%% ---------------- Q3: spectrum with the FFT ----------------
figure;
for i = 1:2
    N = length(x{i});
    X = fft(x{i});

    half = X(1 : floor(N/2) + 1);
    mag  = 2 * abs(half) / N;
    magdB = 20 * log10(mag + eps);
    f = (0 : length(half)-1)' * fr / N;

    fprintf('%s: frequency resolution = fr/N = %.4f Hz\n', names{i}, fr/N);
    R.df(i) = fr / N;

    subplot(2,1,1); hold on;
    plot(f, magdB, colors{i});

    subplot(2,1,2); hold on;
    plot(f, magdB, colors{i});
end

subplot(2,1,1); grid on; xlim([0 fr/2]);
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
title('Spectrum, 0 to fr/2'); legend(names);

subplot(2,1,2); grid on; xlim([0 1000]);
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
title('Zoom, 0 to 1 kHz'); legend(names);
saveas(gcf, results_file('Q3_spectra.png'));

%% ---------------- Q4: pitch of a 50 ms voiced segment ----------------
q4_showMarks = false;

segStart = [66.600, 173.075];
Lseg = round(0.05 * fr);
Nfft = 2^16;
w    = 0.5 - 0.5*cos(2*pi*(0:Lseg-1)'/(Lseg-1));
tms  = (0:Lseg-1)' / fr * 1000;
fq   = (0:Nfft/2)' * fr / Nfft;
F0a  = zeros(1,2);
F0b  = zeros(1,2);
F0b4 = zeros(1,2);
T0all = zeros(1,2);

figure;
for i = 1:2
    n0  = round(segStart(i) * fr) + 1;
    seg = x{i}(n0 : n0 + Lseg - 1);

    % autocorrelation period estimate (70-300 Hz)
    s  = seg - mean(seg);
    r  = real(ifft(abs(fft(s, 2*Lseg)).^2));
    lagMin = round(fr/300);
    lagMax = round(fr/70);
    [~, k] = max(r(lagMin+1 : lagMax+1));
    lag = lagMin + k - 1;
    y1 = r(lag);  y2 = r(lag+1);  y3 = r(lag+2);
    lagRef = lag + 0.5*(y1 - y3)/(y1 - 2*y2 + y3);
    T0     = lagRef / fr;
    F0a(i) = 1 / T0;
    T0all(i) = T0;

    % harmonic spacing from spectrum
    S   = fft(seg .* w, Nfft);
    SdB = 20*log10(2*abs(S(1:Nfft/2+1)) / sum(w) + eps);

    K  = floor(1000 / F0a(i));
    hk = (1:K)';
    hf = zeros(K,1);
    idx = zeros(K,1);
    for m = 1:K
        win = find(fq > (m-0.4)*F0a(i) & fq < (m+0.4)*F0a(i));
        [~, j] = max(SdB(win));
        idx(m) = win(j);
        hf(m)  = fq(idx(m));
    end
    c      = polyfit(hk, hf, 1);
    F0b(i) = c(1);
    F0b4(i) = (hf(4) - hf(1)) / 3;
    fprintf('%s: harmonics below 1 kHz (Hz):', names{i}); fprintf(' %.3f', hf); fprintf('\n');
    fprintf('%s: spacing (f4 - f1)/3 = %.1f Hz, slope of the fitted line = %.1f Hz\n', names{i}, F0b4(i), F0b(i));

    fprintf('%s: (a) T0 = %.3f ms -> F0 = %.1f Hz | (b) harmonic spacing F0 = %.1f Hz\n', ...
            names{i}, T0*1000, F0a(i), F0b(i));

    subplot(2,2,2*i-1);
    plot(tms, seg, colors{i}); grid on;
    xlabel('Time (ms)'); ylabel('Amplitude');
    title(sprintf('%s: 50 ms segment, T_0 = %.2f ms', names{i}, T0*1000));

    subplot(2,2,2*i);
    plot(fq, SdB, colors{i}); grid on; xlim([0 1500]); hold on;
    if q4_showMarks, plot(fq(idx), SdB(idx), 'ko'); end  %#ok<UNRCH>
    xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
    title(sprintf('%s: spectrum, F_0 = %.1f Hz', names{i}, F0b(i)));
end
saveas(gcf, results_file('Q4_pitch.png'));
R.F0a = F0a;  R.F0b = F0b;  R.F0b4 = F0b4;  R.T0 = T0all;

%% ---------------- Q5: cumulative energy E(f) ----------------
figure; hold on; grid on;
hp = zeros(1,2);
for i = 1:2
    N    = length(x{i});
    P5   = abs(fft(x{i})).^2;
    half = floor(N/2) + 1;
    wt   = 2 * ones(half, 1);
    wt(1) = 1;
    if mod(N,2) == 0, wt(end) = 1; end
    E    = 100 * cumsum(wt .* P5(1:half)) / sum(P5);
    f    = (0 : half-1)' * fr / N;

    f99   = f(find(E >= 99, 1));
    k34   = round(3400 * N / fr) + 1;
    k4    = round(4000 * N / fr) + 1;
    fprintf('%s: 99%% of the energy is below %.0f Hz\n', names{i}, f99);
    fprintf('%s: energy above 3.4 kHz = %.2f %%, above 4 kHz = %.2f %%\n', names{i}, 100-E(k34), 100-E(k4));
    fprintf('%s: check, E at fr/2 = %.4f %%\n', names{i}, E(end));
    R.f99(i) = f99;  R.above34(i) = 100 - E(k34);  R.above4(i) = 100 - E(k4);

    kStart = ceil(50 * N / fr) + 1;
    pick   = unique(round(logspace(log10(kStart), log10(half), 2000)));
    hp(i)  = plot(f(pick), E(pick), colors{i}, 'LineWidth', 1.5);
end
clear P5 E wt;
set(gca, 'XScale', 'log');
plot([3400 3400], [0 100], 'k--');  text(3400, 8, ' 3.4 kHz');
plot([4000 4000], [0 100], 'k:');   text(4000, 18, ' 4 kHz');
xlim([50 fr/2]); ylim([0 100]);
xlabel('Frequency f (Hz)'); ylabel('E(f) (%)');
title('Cumulative energy'); legend(hp, names, 'Location', 'southeast');
saveas(gcf, results_file('Q5_energy.png'));

%% ---------------- Q6: both voices on the 192 kHz grid ----------------
Fa = 192000;
L  = Fa / fr;
assert(L == floor(L), 'Fa must be an integer multiple of fr');
M  = 32;
R.Fa = Fa;  R.L = L;
fprintf('\nQ6: fr = %d Hz, Fa = %d Hz, L = %d\n', fr, Fa, L);

chunk = 10*fr;
NA    = length(A);
peakA = 0;  peakB = 0;
for s0 = 1:chunk:NA
    e0 = min(NA, s0+chunk-1);
    a0 = max(1, s0-M);
    b0 = min(NA, e0+M);
    upA = my_up(A(a0:b0), L);
    upB = my_up(B(a0:b0), L);
    i1 = (s0-a0)*L + 1;
    i2 = (e0-a0+1)*L;
    peakA = max(peakA, max(abs(upA(i1:i2))));
    peakB = max(peakB, max(abs(upB(i1:i2))));
end
kA = 0.9 / peakA;
kB = 0.2 / peakB;
fprintf('A: peak of samples = %.4f, peak of up-sampled = %.4f, kA = %.4f\n', max(abs(A)), peakA, kA);
fprintf('B: peak of samples = %.4f, peak of up-sampled = %.4f, kB = %.4f\n', max(abs(B)), peakB, kB);
R.peakA = peakA;  R.peakB = peakB;  R.kA = kA;  R.kB = kB;
kRaw = 0.2 / max(abs(B));
fprintf('B: with the sample peak the factor would be %.4f and the curve would reach %.4f (> 0.2)\n', kRaw, kRaw*peakB);
R.kRawB = kRaw;  R.overshootB = kRaw*peakB;

[ac, sc, fr6, Fa6] = get_voices();
assert(fr6 == fr && Fa6 == Fa, 'get_voices uses other rates');
fprintf('Peak of ac = %.4f (should be 0.9), peak of sc = %.4f (should be 0.2)\n', max(abs(ac)), max(abs(sc)));
R.peakAc = max(abs(ac));  R.peakSc = max(abs(sc));
clear ac;

q6_checks = true;
t0 = 173.075;
n0 = round(t0*fr) + 1;
N20 = round(0.020*fr);
segB = n0 : n0+N20-1;

if q6_checks
    Bseg  = B(n0-M : n0+N20-1+M);
    Blin  = linear_up(Bseg, L);
    Bmy   = my_up(Bseg, L);
    Bsinc = sinc_interp(Bseg, L);
    p0 = M*L + 1;
    fprintf('\nB around t0: linear interpolation, my_up and sinc_interp (k = 0, 4, 8, ... are the original samples)\n');
    fprintf(' k  | type     | linear     | my_up      | sinc_interp\n');
    for k = 0:12
        if mod(k,L) == 0, tag = 'original'; else, tag = 'new'; end
        fprintf('%2d  | %-8s | %10.6f | %10.6f | %10.6f\n', k, tag, Blin(p0+k), Bmy(p0+k), Bsinc(p0+k));
    end
    fprintf('Original B samples:'); disp(B(n0:n0+3)');

    xs = sin(2*pi*10000*(0:99)'/fr);
    yl = linear_up(xs, L);
    ym = my_up(xs, L);
    ys = sinc_interp(xs, L);
    yt = sin(2*pi*10000*(0:length(ym)-1)'/Fa);
    el = abs(yl - yt);
    em = abs(ym - yt);
    es = abs(ys - yt(1:length(ys)));
    q0 = 201;
    fprintf('\n10 kHz sine sampled at 48 kHz (k = 0, 4, 8 are samples)\n');
    fprintf(' k | true      | linear    | my_up     | err linear | err my_up\n');
    for k = 0:8
        q = q0 + k;
        fprintf('%2d | %9.6f | %9.6f | %9.6f | %9.6f  | %9.6f\n', k, yt(q), yl(q), ym(q), el(q), em(q));
    end
    ii = 80 : length(ym)-80;
    fprintf('Largest interior error: linear = %.6f, my_up = %.2e, sinc_interp = %.2e\n', max(el(ii)), max(em(ii)), max(es(ii)));
    R.sineErrLinear = max(el(ii));  R.sineErrMyUp = max(em(ii));  R.sineErrSinc = max(es(ii));
end

Bseg   = B(n0-M : n0+N20-1+M);
Bup    = my_up(Bseg, L);
s_fine = kB * Bup(M*L+1 : M*L+N20*L);
t_fine = (0:N20*L-1)' / Fa * 1e3;
s_rec  = kB * B(segB);
t_rec  = (0:N20-1)' / fr * 1e3;

figure;
subplot(2,1,1);
plot(t_fine, s_fine, 'b'); hold on;
stem(t_rec, s_rec, 'r', 'filled', 'MarkerSize', 3);
xlabel('t - t_0 (ms)'); ylabel('Amplitude'); grid on;
legend('s_c(t) fine grid', 'recorded samples');
title('B: 20 ms starting at t = 173.075 s');

subplot(2,1,2);
kf = 1 : Fa/1000;
kr = 1 : fr/1000;
plot(t_fine(kf), s_fine(kf), 'b'); hold on;
stem(t_rec(kr), s_rec(kr), 'r', 'filled', 'MarkerSize', 4);
xlabel('t - t_0 (ms)'); ylabel('Amplitude'); grid on;
title('First 1 ms');
saveas(gcf, results_file('Q6_time_domain.png'));

on_curve = s_fine(1:L:end);
R.maxDeviation = max(abs(on_curve - s_rec));
fprintf('\nLargest distance between a recorded sample and the curve = %.2e\n', R.maxDeviation);

NN = fr;
b_rec  = kB * B(n0 : n0+NN-1);
Bup1   = my_up(B(n0-M : n0+NN-1+M), L);
s_fine1 = kB * Bup1(M*L+1 : M*L+NN*L);
clear Bup1;

w_rec  = 0.5*(1 - cos(2*pi*(0:NN-1)'/(NN-1)));
w_fine = 0.5*(1 - cos(2*pi*(0:NN*L-1)'/(NN*L-1)));

X_rec  = abs(fft(b_rec   .* w_rec )) / fr;
X_fine = abs(fft(s_fine1 .* w_fine)) / Fa;
X_rec_tiled = repmat(X_rec, L, 1);

f  = (0:NN*L-1)' * Fa / (NN*L);
hh = NN*L/2;

figure;
plot(f(1:hh)/1e3, 20*log10(X_rec_tiled(1:hh) + eps), 'r'); hold on;
plot(f(1:hh)/1e3, 20*log10(X_fine(1:hh)      + eps), 'b');
plot([fr/2e3 fr/2e3], [-200 0], 'k--');
xlabel('f (kHz)'); ylabel('Magnitude (dB)'); grid on;
ylim([-160 -20]);
legend('recorded B (x kB)', 's_c(t)', 'fr/2');
title('Spectra of B: recorded vs s_c(t)');
saveas(gcf, results_file('Q6_spectra.png'));

low  = f(1:hh) <  fr/2;
high = f(1:hh) >= fr/2;
R.specDiffBelow = max(abs(X_rec_tiled(low) - X_fine(low)));
R.specMaxRecAbove = max(X_rec_tiled(high));
R.specMaxScAbove  = max(X_fine(high));
fprintf('Below fr/2: max |difference| = %.2e\n', R.specDiffBelow);
fprintf('Above fr/2: max recorded = %.2e,  max s_c = %.2e\n', R.specMaxRecAbove, R.specMaxScAbove);

E_fine1 = sum(s_fine1.^2) / Fa;
E_rec1  = sum(b_rec.^2)  / fr;
fprintf('\n1 s piece:   E fine grid = %.10f, E recorded = %.10f, relative difference = %.2e\n', ...
        E_fine1, E_rec1, abs(E_fine1 - E_rec1)/E_rec1);

E_fine = sum(sc.^2) / Fa;
E_rec  = sum((kB*B).^2) / fr;
fprintf('Whole voice: E fine grid = %.10f, E recorded = %.10f, relative difference = %.2e\n', ...
        E_fine, E_rec, abs(E_fine - E_rec)/E_rec);
clear sc;
R.E_fine = E_fine;  R.E_rec = E_rec;  R.E_fine1 = E_fine1;  R.E_rec1 = E_rec1;

Sw = fft(s_fine1 .* w_fine);
P6 = abs(Sw).^2;
fb = (0:NN*L-1)' * Fa / (NN*L);
fb(fb > Fa/2) = fb(fb > Fa/2) - Fa;
frac = sum(P6(abs(fb) > fr/2)) / sum(P6);
fprintf('Energy of s_c(t) above fr/2 = %.2e  (%.1f dB)\n', frac, 10*log10(frac));
R.fracAbove = frac;  R.fracAboveDB = 10*log10(frac);

%% ---------------- save results ----------------
save(results_file('phase0_results.mat'), 'R');
diary off;
fprintf('All results of phase 0 are in: %s\n', resDir);

function y = linear_up(x, L)
    x  = x(:);
    N  = length(x);
    y  = zeros(N*L, 1);
    dx = diff(x);
    for j = 0:L-1
        y(1+j : L : (N-1)*L) = x(1:N-1) + (j/L) * dx;
    end
    y((N-1)*L+1 : end) = x(N);
end