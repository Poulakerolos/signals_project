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

