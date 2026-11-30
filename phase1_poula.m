% Phase 1: Q11 and Q13
clear; 
close all; 
clc;
addpath(fullfile(fileparts(mfilename('fullpath')), 'functions'));
%% Q11: Design lowpass filters for different sampling frequencies
Fa = 192000;
fp = 7200;                                   % your fp from Q5
fsList = [8 12 16 24] * 1000;
fpList = [fp 3400];
types  = {'butter', 'ellip'};

for j = 1:2
    fprintf('\nfp = %d Hz\n  fs (kHz) | Butterworth | Elliptic\n', fpList(j));
    for i = 1:numel(fsList)
        fst = fsList(i) - fpList(j);
        s = {'-', '-'};                      % a dash where fs - fp <= fp
        if fst > fpList(j)
            for t = 1:2
                [~, n] = design_lowpass(types{t}, fpList(j), fst, Fa);
                s{t} = sprintf('%d', n);
            end
        end
        fprintf('  %8g | %11s | %8s\n', fsList(i)/1000, s{1}, s{2});
    end
end

%% plot the frequency response of the two filters for fs = 16 kHz
fs = 16000;  fst = fs - fp;  f = (0:5:24000)';
[sosB, nB] = design_lowpass('butter', fp, fst, Fa);
[sosE, nE] = design_lowpass('ellip',  fp, fst, Fa);
dbB = 20*log10(abs(sos_response(sosB, f, Fa)) + eps);
dbE = 20*log10(abs(sos_response(sosE, f, Fa)) + eps);

figure;
subplot(2,1,1); hold on; grid on;                          % full response
plot(f/1e3, dbB, 'b', f/1e3, dbE, 'r', 'LineWidth', 1.3);
plot([0 fp]/1e3, [-1 -1], 'k--', 'LineWidth', 1.5);        % specification: passband
plot([fst 24000]/1e3, [-40 -40], 'k--', 'LineWidth', 1.5); % specification: stopband
plot([fp fp]/1e3, [-100 5], 'k:');  plot([fst fst]/1e3, [-100 5], 'k:');
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)'); ylim([-100 5]);
title('Magnitude responses, fs = 16 kHz'); legend('Butterworth', 'Elliptic', 'specification');

subplot(2,1,2); hold on; grid on;                          % zoom of the passband
k = f <= fp;
plot(f(k)/1e3, dbB(k), 'b', f(k)/1e3, dbE(k), 'r', 'LineWidth', 1.3);
plot([0 fp]/1e3, [-1 -1], 'k--', 'LineWidth', 1.5);
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)'); ylim([-1.5 0.3]);
title('Zoom of the passband, 0 to fp');
theme(gcf, "light")

saveas(gcf, results_file('Q11_responses.png'));

%% ---------------- Setup shared by the Phase 1 questions ----------------
[ac, sc, fr, Fa] = get_voices();      % ac: far-end voice (peak 0.9) on the 192 kHz grid
clear sc;                             % Q13 only needs ac (saves ~290 MB)

% fp of Q9: smallest cut-off, rounded up to 100 Hz, that keeps >= 99 % of the energy of each voice
fp = 0;
for name = {'ResearcherA.wav', 'ResearcherB.wav'}
    v  = audioread(data_file(name{1}));   v = v(:,1);
    N  = length(v);
    Pk = abs(fft(v)).^2;
    half = floor(N/2) + 1;
    wt = 2*ones(half,1);  wt(1) = 1;  if mod(N,2) == 0, wt(end) = 1; end
    E  = cumsum(wt .* Pk(1:half)) / sum(Pk);          % cumulative energy, 0 ... 1
    f99 = (find(E >= 0.99, 1) - 1) * fr / N;          % frequency below which 99 % lies
    fp  = max(fp, ceil(f99/100) * 100);
end
clear v Pk wt E;
fprintf('fp (Q9) = %d Hz\n', fp);

%% ---------------- Q13: images and sinc droop of the DAC ----------------
listen = true;                         % false = skip the sound playback
fsList = [16000 24000];
nfft   = 36864;                        % Welch segment on the fine grid: divisible by 12 and 8, 5.208 Hz resolution
sincf  = @(u) sin(pi*u + eps) ./ (pi*u + eps);       % sinc(u) = sin(pi u)/(pi u)
exA    = (60*Fa + 1) : (75*Fa);        % listening excerpt of Researcher A: 60 s to 75 s
flt    = design_lowpass('ellip', 20000, fr - 20000, Fa);    % only used to bring signals to fr for listening
bandpow = @(f, P, lo, hi) sum(P(f >= lo & f <= hi)) * (f(2) - f(1));

res = struct();
for c = 1:numel(fsList)
    fs  = fsList(c);
    OSR = Fa / fs;
    fprintf('\n===== fs = %d kHz (OSR = %d) =====\n', fs/1000, OSR);

    % --- anti-aliasing filter and reconstruction filter: same elliptic design (4) ---
    [sos, n] = design_lowpass('ellip', fp, fs - fp, Fa);
    fprintf('elliptic order %d, %d sections\n', n, size(sos,1));

    % --- far-end ADC: ac(t) -> x[n]  (no quantiser, G = 1) ---
    x = adc_model(ac, OSR, sos, Inf, 1);

    % --- DAC: hold output (= no reconstruction filter) and filtered output ---
    [xc, xs] = dac_model(x, OSR, sos, Inf, 1);       % xs: hold staircase, xc: after reconstruction filter

    % --- PSDs (fine grid, V^2/Hz) ---
    [f,  Ps] = psd_welch(xs, Fa, nfft);              % hold output
    [~,  Pc] = psd_welch(xc, Fa, nfft);              % DAC output with reconstruction filter
    [fx, Px] = psd_welch(x, fs, nfft/OSR);           % the samples themselves (same resolution)

    % --- droop at fp ---
    droopTheory = 20*log10(abs(sincf(fp/fs)));
    mH = f  >= fp-200 & f  <= fp;
    mX = fx >= fp-200 & fx <= fp;
    droopMeas = 10*log10(sum(Ps(mH)) / sum(Px(mX)));  % hold PSD / PSD of x[n] just below fp (check of the theory)

    % --- first image band relative to the band 0..fp ---
    imgHold = 10*log10(bandpow(f, Ps, fs-fp, fs+fp) / bandpow(f, Ps, 0, fp));
    imgFilt = 10*log10(bandpow(f, Pc, fs-fp, fs+fp) / bandpow(f, Pc, 0, fp));

    fprintf('droop at fp = %.0f Hz:  theory 20log10|sinc(fp/fs)| = %.2f dB   (measured %.2f dB)\n', fp, droopTheory, droopMeas);
    fprintf('first image band %d..%d Hz relative to 0..fp:  hold only = %.1f dB,  with reconstruction filter = %.1f dB\n', ...
            fs-fp, fs+fp, imgHold, imgFilt);
    res(c).fs = fs;  res(c).droop = droopTheory;  res(c).imgHold = imgHold;  res(c).imgFilt = imgFilt;

    % --- figure: PSDs + |sinc|^2 ---
    dB     = @(P) 10*log10(P + 1e-30);
    anchor = max(dB(Ps(f <= 1000)));                 % sinc^2 is drawn through the peak of the hold PSD (sinc(0)=1)
    sincdB = anchor + 20*log10(abs(sincf(f/fs)) + 1e-12);
    figure('Name', sprintf('Q13 fs = %d kHz', fs/1000));
    for k = 1:2
        subplot(2,1,k); hold on; grid on;
        plot(f/1000, dB(Ps),  'b');
        plot(f/1000, dB(Pc),  'r');
        plot(f/1000, sincdB,  'k--', 'LineWidth', 1.2);
        for xl = [fp fs-fp fs+fp]/1000, plot([xl xl], [anchor-140 anchor+10], ':', 'Color', [0.4 0.4 0.4]); end
        ylim([anchor-140, anchor+10]);
        xlabel('Frequency (kHz)'); ylabel('PSD (dB re 1 V^2/Hz)');
        if k == 1
            xlim([0 Fa/2000]);  title(sprintf('f_s = %d kHz: PSD of the DAC output, 0 to F_a/2', fs/1000));
            legend('hold output (no filter)', 'DAC output (elliptic filter)', '|sinc(f/f_s)|^2 (anchored at the peak)', 'Location', 'northeast');
        else
            xlim([0 3*fs/1000]);  title('zoom: dotted lines at f_p, f_s - f_p, f_s + f_p');
        end
    end
    theme(gcf, "light");
    saveas(gcf, results_file(sprintf('Q13_psd_%dk.png', fs/1000)));

    % --- the four outputs for listening: bring the 15 s excerpt to fr with the ADC as ideal sampler ---
    yH = adc_model(xs(exA), Fa/fr, flt, Inf, 1);
    yF = adc_model(xc(exA), Fa/fr, flt, Inf, 1);
    pk = max([abs(yH); abs(yF); 1]);                 % divide by the peak only if it exceeds 1
    audiowrite(results_file(sprintf('Q13_%dk_hold.wav', fs/1000)),     yH/pk, fr);
    audiowrite(results_file(sprintf('Q13_%dk_filtered.wav', fs/1000)), yF/pk, fr);
    out{2*c-1} = yH/pk;  out{2*c} = yF/pk;
    clear x xs xc Ps Pc Px yH yF;
end

% --- summary table ---
fprintf('\n   fs      droop@fp   image band (hold)   image band (filtered)\n');
for c = 1:numel(res)
    fprintf('%5d Hz  %6.2f dB   %8.1f dB        %8.1f dB\n', res(c).fs, res(c).droop, res(c).imgHold, res(c).imgFilt);
end

% --- listening: 16k hold, 16k filtered, 24k hold, 24k filtered ---
if listen
    lbl = {'16 kHz, hold only', '16 kHz, with reconstruction filter', '24 kHz, hold only', '24 kHz, with reconstruction filter'};
    for k = 1:4
        fprintf('Playing: %s\n', lbl{k});
        sound(out{k}, fr);  pause(length(out{k})/fr + 1);
    end
end



%% ============================================================
%  Q14: delay at 1 kHz of  reconstruction filter + hold + anti-aliasing filter
%% ============================================================
fprintf('\n========== Q14: converter chain delay at 1 kHz ==========\n');

cfg14   = [8000 3400; 16000 fp; 24000 fp];   % [fs fp] of the three configurations of Q12
types14 = {'butter', 'ellip'};
f0      = 1000;                                  % test frequency (Hz)
df      = 5;                                     % half-step for the numerical derivative (Hz)
w       = 2*pi*[f0-df, f0+df] / Fa;              % rad/sample on the fine grid

D = zeros(size(cfg14,1), 2, 3);                  % [config, type, (filter | hold | total)] in ms

for i = 1:size(cfg14,1)
    fs  = cfg14(i,1);
    fpi = cfg14(i,2);
    tHold = 1/(2*fs);                            % hold: a rectangle of width Ts -> delay Ts/2 at every frequency
    fprintf('\nfs = %g kHz, fp = %g kHz\n', fs/1000, fpi/1000);

    for t = 1:2
        % reconstruction and anti-aliasing filter are the same design (spec (4))
        [sos, n] = design_lowpass(types14{t}, fpi, fs - fpi, Fa);

        % group delay = -dphi/domega: add the phase change of every section
        % (angle of H(w2)/H(w1), so there is no 2*pi unwrapping problem)
        dphi = 0;
        for k = 1:size(sos,1)
            h    = freqz(sos(k,1:3), sos(k,4:6), w);
            dphi = dphi + angle(h(2) * conj(h(1)));
        end
        tFilt = -dphi / (2*pi*2*df);             % seconds, one filter

        total = 2*tFilt + tHold;
        D(i,t,:) = 1000 * [tFilt, tHold, total];

        fprintf('  %-6s order %2d | one filter %.4f ms | hold %.4f ms | chain (2 filters + hold) %.4f ms\n', ...
                types14{t}, n, 1000*tFilt, 1000*tHold, 1000*total);
    end
end

figure;
bar(D(:,:,3)); grid on;
set(gca, 'XTickLabel', {'8 kHz','16 kHz','24 kHz'});
xlabel('Converter rate f_s'); ylabel('Chain delay at 1 kHz (ms)');
title('Reconstruction filter + hold + anti-aliasing filter');
legend(types14, 'Location', 'best');
saveas(gcf, results_file('Q14_delay.png'));

%% ============================================================
%  Q15: AGC, clipping and quantisation (fs = 16 kHz, elliptic AA filter)
%% ============================================================
fprintf('\n========== Q15: AGC and resolution ==========\n');

fs  = 16000;
OSR = Fa / fs;
aa  = design_lowpass('ellip', fp, fs - fp, Fa);
x   = adc_model(ac, OSR, aa, Inf, 1);            % reference: no quantiser
Px  = sum(x.^2);

% gainless quantiser of the project models: G x rounded, clipped, divided by G
% (same as the third output of dac_model(x,1,[],B,G), written inline so it is fast)
quant = @(B, G) min(max(round(G*x*2^B/2) * (2/2^B), -1), 1 - 2/2^B) / G;
snr   = @(xq) 10*log10(Px / sum((xq - x).^2));

pList = [10.^(-1:-1:-6), 0];
BList = 8:2:16;
SNR   = zeros(numel(pList), numel(BList));
Gp    = zeros(size(pList));

for ip = 1:numel(pList)
    Gp(ip) = agc_gain(x, pList(ip));
    for ib = 1:numel(BList)
        SNR(ip,ib) = snr(quant(BList(ib), Gp(ip)));
    end
end

fprintf('\nSNR (dB); rows: p, columns: BA = %s\n', mat2str(BList));
for ip = 1:numel(pList)
    fprintf('p = %-7g G = %-8.4f ', pList(ip), Gp(ip));
    fprintf('%8.2f', SNR(ip,:));  fprintf('\n');
end

% --- SNR against p, one curve per BA (p = 0 is not on a log axis: drawn at 1e-7) ---
pPlot = pList;  pPlot(pPlot == 0) = 1e-7;
figure; hold on; grid on;
for ib = 1:numel(BList)
    semilogx(pPlot, SNR(:,ib), '-o', 'LineWidth', 1.2, 'DisplayName', sprintf('B_A = %d', BList(ib)));
end
set(gca, 'XScale', 'log');
xlabel('p (last point: p = 0)'); ylabel('SNR (dB)');
title('SNR against the clipped fraction p'); legend('Location', 'best');
saveas(gcf, results_file('Q15_SNR_vs_p.png'));

% --- best p for every BA ---
[bestSNR, ibest] = max(SNR, [], 1);
fprintf('\nBest p for every BA:\n');
for ib = 1:numel(BList)
    fprintf('  BA = %2d: best p = %-7g (SNR = %.2f dB)\n', BList(ib), pList(ibest(ib)), bestSNR(ib));
end

% --- choice of p and of the minimum BA: first BA whose best p reaches 60 dB ---
ibA = find(bestSNR >= 60, 1);
pChosen = pList(ibest(ibA));                     % <- overwrite by hand if you prefer another p
GChosen = agc_gain(x, pChosen);
% minimum BA at the chosen p, searched on a fine list
BAll = 4:16;
SNRb = zeros(size(BAll));
for ib = 1:numel(BAll)
    SNRb(ib) = snr(quant(BAll(ib), GChosen));
end
BA = BAll(find(SNRb >= 60, 1));
fprintf('\nChosen p = %g (G = %.4f);  minimum BA with SNR >= 60 dB: %d bits (SNR = %.2f dB)\n', ...
        pChosen, GChosen, BA, SNRb(BAll == BA));

figure; hold on; grid on;
plot(BAll, SNRb, '-o', 'LineWidth', 1.5);
plot(BAll, 6.02*BAll + 1.76, '--s', 'LineWidth', 1.5);
plot([BAll(1) BAll(end)], [60 60], 'r:');
xlabel('B_A (bits)'); ylabel('SNR (dB)');
title(sprintf('SNR against B_A for p = %g', pChosen));
legend('measured (clipping + quantisation)', '6.02 B_A + 1.76 dB', '60 dB', 'Location', 'northwest');
saveas(gcf, results_file('Q15_SNR_vs_BA.png'));

% --- DAC: same analysis; it quantises the floating-point far-end signal x[n] ---
SNRd = zeros(size(BAll));
for ib = 1:numel(BAll)
    SNRd(ib) = snr(quant(BAll(ib), GChosen));    % same quantiser as dac_model(x,1,[],B,G)
end
BD = BAll(find(SNRd >= 60, 1));
fprintf('Minimum BD with SNR >= 60 dB: %d bits (SNR = %.2f dB)\n', BD, SNRd(BAll == BD));

%% ---------------- listening (15 s excerpt of Researcher A, 60 s to 75 s) ----------------
listen = false;                                  % true = play the signals
ex = (60*fs + 1) : (75*fs);

G1    = agc_gain(x, 0.01);                       % 1 % of the samples clipped
x1    = quant(BA, G1);          x1 = x1(ex);
xSel  = quant(BA, GChosen);     xSel = xSel(ex);
x8    = quant(8, GChosen);      x8 = x8(ex);
x4    = quant(4, GChosen);      x4 = x4(ex);
e4    = x4 - x(ex);                              % 4-bit error alone

audiowrite(results_file('Q15_clip1pct.wav'),  x1,   fs);
audiowrite(results_file('Q15_pchosen.wav'),   xSel, fs);
audiowrite(results_file('Q15_8bit.wav'),      x8,   fs);
audiowrite(results_file('Q15_4bit.wav'),      x4,   fs);
audiowrite(results_file('Q15_4bit_error.wav'), e4 / max(abs(e4)) * 0.9, fs);   % scaled up to be audible

if listen
    for s = {x1, xSel, x8, x4, e4/max(abs(e4))*0.9}
        sound(s{1}, fs);  pause(15 + 1);
    end
end

% --- is the 4-bit error noise-like?  correlation with the signal and spectrum ---
xe = x(ex);
rho = corr(e4, xe);
fprintf('\n4-bit error: correlation with the signal = %.3f, error power = %.1f dB re signal\n', ...
        rho, 10*log10(sum(e4.^2)/sum(xe.^2)));
[fq, Pe] = psd_welch(e4, fs, 1024);
[~,  Ps] = psd_welch(xe, fs, 1024);
figure; hold on; grid on;
plot(fq/1000, 10*log10(Ps + 1e-30), 'b');
plot(fq/1000, 10*log10(Pe + 1e-30), 'r');
xlabel('Frequency (kHz)'); ylabel('PSD (dB)');
title('Signal and 4-bit quantisation error'); legend('signal', '4-bit error');
saveas(gcf, results_file('Q15_4bit_error_psd.png'));

%% ---------------- summary ----------------
fprintf('\n===== Q15 summary =====\n');
fprintf('p = %g, G = %.4f, BA = %d bits, BD = %d bits\n', pChosen, GChosen, BA, BD);
