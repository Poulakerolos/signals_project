% Phase 1: Questions 7-16
% Integrated script for the Phase 1 questions.
% Run this script from the project root, where the functions and data folders are located.
% Everything this script prints is copied to results/phase1_log.txt, every figure and audio
% file is saved in results/, the tables are saved as .csv and the key numbers in results/phase1_results.mat.
% If the script stops with an error, type "diary off" in the Command Window to close the log.
clear;
close all;
clc;
addpath(fullfile(fileparts(mfilename('fullpath')), 'functions'));

% ---- results folder, log file and a structure R for the key numbers ----
resDir  = fileparts(results_file('dummy.txt'));
if ~exist(resDir, 'dir'), mkdir(resDir); end
logFile = results_file('phase1_log.txt');
if exist(logFile, 'file'), delete(logFile); end
diary(logFile);                                % copy of the Command Window output
R = struct();

%% Q7: Verification of the ADC, DAC and AGC models
% Compare the model outputs with the expected values in the supplied test vectors.
fprintf('\n========== Q7: converter model test vectors ==========\n');

sos = [0.5 0.5 0 1 0 0];
mc  = [0.30 0.71 -0.42 0.95 -1.30 0.06 0.90 1.20]';
w   = [0.1 -0.5 0.2 0.4 -0.3 0.05 0.25 -0.15 0.35 0.45]';

% --- DAC test cases ---
[xc, xs] = dac_model([1; -0.5; 0.25], 3, [], Inf, 1);
check_value('dac: xc (no filter)', xc, [1 1 1 -0.5 -0.5 -0.5 0.25 0.25 0.25]);
check_value('dac: xs (no filter)', xs, [1 1 1 -0.5 -0.5 -0.5 0.25 0.25 0.25]);

xc = dac_model([1; -0.5; 0.25], 3, sos, Inf, 1);
check_value('dac: xc (with sos)', xc, [0.5 1 1 0.25 -0.5 -0.5 -0.125 0.25 0.25]);

[~, ~, xq] = dac_model([0.3; -0.71; 1.2], 1, [], 3, 1.5);
check_value('dac: xq (3 bits, G = 1.5)', xq, [0.3333 -0.6667 0.5]);

% --- ADC test cases ---
check_value('adc: no filter, no quantiser', adc_model(mc, 2, [], Inf, 1), [0.30 -0.42 -1.30 0.90]);
check_value('adc: no filter, 3 bits',       adc_model(mc, 2, [], 3, 1),   [0.25 -0.50 -1.00 0.75]);
check_value('adc: sos, no quantiser',       adc_model(mc, 2, sos, Inf, 1), [0.15 0.145 -0.175 0.48]);
check_value('adc: sos, 4 bits',             adc_model(mc, 2, sos, 4, 1),  [0.125 0.125 -0.125 0.5]);
check_value('adc: no filter, 3 bits, G=2',  adc_model(mc, 2, [], 3, 2),   [0.25 -0.375 -0.5 0.375]);

% --- AGC test cases ---
check_value('agc_gain', [agc_gain(w, 0.1), agc_gain(w, 0.3), agc_gain(w, 0)], [2.2222 2.8571 2]);

%% Q8: Sampling and aliasing of five sinusoidal signals at 8 kHz
% Examine the sampled waveforms, alias frequencies, phase dependence and periodicity.
fprintf('\n========== Q8: sampling and aliasing of tones ==========\n');
Fa = 192000;
fs = 8000;
T  = 0.5;
f0 = [1 3 5 7 9] * 1000;
OSR = Fa/fs;
t = (0:round(T*Fa)-1)' / Fa;
xFine = zeros(length(f0), length(t));
for k = 1:length(f0)
    xFine(k,:) = 0.5*cos(2*pi*f0(k)*t).';
end
sample_indices = 1:OSR:length(t);
t_sample = t(sample_indices);
xSample = xFine(:,sample_indices);

Nplot = round(2e-3 * Fa);
figure;
for k = 1:length(f0)
    subplot(5,1,k);
    plot(t(1:Nplot)*1000, xFine(k,1:Nplot), 'b');
    hold on;
    idx = t_sample <= 2e-3;
    stem(t_sample(idx)*1000, xSample(k,idx), 'r', 'filled');
    title(['f0 = ', num2str(f0(k)/1000), ' kHz']);
    xlabel('Time (ms)'); ylabel('Amplitude'); grid on;
end
saveas(gcf, results_file('Q8_sampling.png'));

fprintf('Same-phase comparisons (maximum absolute difference):\n');
fprintf('  1 kHz vs 7 kHz: %.3e\n', max(abs(xSample(1,:) - xSample(4,:))));
fprintf('  1 kHz vs 9 kHz: %.3e\n', max(abs(xSample(1,:) - xSample(5,:))));
fprintf('  3 kHz vs 5 kHz: %.3e\n', max(abs(xSample(2,:) - xSample(3,:))));

% Repeat the comparison with a non-zero phase. The 1 kHz and 9 kHz samples
% remain identical; the 7 kHz tone is frequency-reversed and does not generally match.
phi = pi/3;
n = (0:fs*T-1)';
y1 = 0.5*cos(2*pi*1000*n/fs + phi);
y7 = 0.5*cos(2*pi*7000*n/fs + phi);
y9 = 0.5*cos(2*pi*9000*n/fs + phi);
fprintf('Different phase (phi = pi/3): 1 vs 9 kHz = %.3e; 1 vs 7 kHz = %.3e\n', ...
        max(abs(y1-y9)), max(abs(y1-y7)));

alias_freq = abs(mod(f0,fs));
alias_freq = min(alias_freq, fs-alias_freq);
fprintf('Alias frequencies in [0, fs/2] (kHz): %s\n', mat2str(alias_freq/1000));
for ftest = [1000 1100]
    Nper = fs / gcd(ftest, fs);
    fprintf('f0 = %d Hz: period = %d samples = %.1f ms\n', ...
            ftest, Nper, Nper/fs*1e3);
end
R.aliasFreq = alias_freq;
listenQ8 = false;                 % Set to true to play the five sampled tones.
if listenQ8
    for k = 1:length(f0)
        fprintf('Playing sampled tone: %g kHz\n', f0(k)/1000);
        sound(xSample(k,:), fs);
        pause(0.6);
    end
end
clear xFine xSample t t_sample sample_indices;

%% Load the supplied voice recordings
[ac, sc, fr, Fa] = get_voices();  % ac and sc are the two voice signals sampled on the Fa grid.

%% Q9: Determine the common audio bandwidth that retains at least 99% of each voice
% Find the smallest 100 Hz-aligned cut-off frequency that satisfies the energy requirement.
fprintf('\n========== Q9: common audio bandwidth ==========\n');
voiceFiles = {'ResearcherA.wav', 'ResearcherB.wav'};
fpVoice = zeros(1,2);
frac99  = zeros(1,2);
Evoice  = cell(1,2);
Nvoice  = zeros(1,2);

% --- Calculate the 99% energy cut-off for each supplied voice recording ---
for iv = 1:2
    v = audioread(data_file(voiceFiles{iv}));
    v = v(:,1);
    N = length(v);
    Pk = abs(fft(v)).^2;
    half = floor(N/2) + 1;
    wt = 2*ones(half,1);
    wt(1) = 1;
    if mod(N,2) == 0, wt(end) = 1; end
    E = cumsum(wt .* Pk(1:half)) / sum(Pk);

    candidates = 100:100:fr/2;
    kCandidates = floor(candidates*N/fr + 1e-9) + 1;
    fracCandidates = E(kCandidates);
    i99 = find(fracCandidates >= 0.99, 1);
    if isempty(i99)
        error('Q9: no cutoff up to Nyquist retains 99%% of %s.', voiceFiles{iv});
    end
    fpVoice(iv) = candidates(i99);
    frac99(iv) = fracCandidates(i99);
    Evoice{iv} = E;
    Nvoice(iv) = N;
    fprintf('%s: fp = %g Hz, retained energy = %.5f %%\n', ...
            voiceFiles{iv}, fpVoice(iv), 100*frac99(iv));
    clear v Pk wt E;
end
fp = max(fpVoice);                 % Use one common passband edge that meets the requirement for both voices.
fprintf('Selected common fp (Q9) = %g Hz\n', fp);
R.fpVoice = fpVoice;  R.fp = fp;  R.frac99 = frac99;

% --- Store the energy fractions needed for the Q16 configuration comparison ---
fpListQ16 = [3400 fp fp];
energyA_Q16 = zeros(1,3);
energyB_Q16 = zeros(1,3);
for iv = 1:2
    idx = floor(fpListQ16*Nvoice(iv)/fr + 1e-9) + 1;
    idx = min(idx, numel(Evoice{iv}));
    fractions = Evoice{iv}(idx);
    if iv == 1
        energyA_Q16 = fractions;
    else
        energyB_Q16 = fractions;
    end
end
clear Evoice Nvoice;

% --- Create Researcher B listening examples at the selected cut-off frequencies ---
i1 = round(122*Fa) + 1;
i2 = round(137*Fa);
B_orig = sc(i1:i2);
cuts = [3400 5000 fp];
Bf = cell(1,3);
lostQ9 = zeros(1,3);
fprintf('\nQ9 energy removed from the 15 s Researcher B excerpt:\n');
for k = 1:3
    Bf{k} = brickwall_lp(B_orig, Fa, cuts(k));
    lostQ9(k) = 100*(1 - sum(Bf{k}.^2)/sum(B_orig.^2));
    fprintf('  Cutoff %g Hz: energy removed = %.3f %%\n', cuts(k), lostQ9(k));
end
R.cutsQ9 = cuts;  R.lostQ9 = lostQ9;
B_orig_48k = adc_model(B_orig, Fa/fr, [], Inf, 1);
audiowrite(results_file('Q9_B_original.wav'), B_orig_48k/max(abs(B_orig_48k)), fr);
for k = 1:3
    Bf_48k = adc_model(Bf{k}, Fa/fr, [], Inf, 1);
    audiowrite(results_file(sprintf('Q9_B_%gHz.wav', cuts(k))), ...
               Bf_48k/max(abs(Bf_48k)), fr);
end
listenQ9 = false;                 % Set to true to play the original and filtered excerpts.
if listenQ9
    play_safe(B_orig_48k, fr);
    for k = 1:3
        fprintf('Playing Q9 cutoff %g Hz\n', cuts(k));
        play_safe(adc_model(Bf{k}, Fa/fr, [], Inf, 1), fr);
    end
end
clear B_orig Bf B_orig_48k Bf_48k;

%% Q10: Calculate the alias-to-signal ratio without an anti-aliasing filter
% Evaluate the aliasing level for both voices at the candidate sampling frequencies.
% compute_asr_db returns one output (ASR in dB); calculate the in-band
% energy fraction from that ratio for comparison with the Q5 cumulative energy.
fprintf('\n========== Q10: ASR without anti-aliasing filter ==========\n');
fsListQ10 = [8000 12000 16000 24000];
asr10_A = zeros(size(fsListQ10));
asr10_B = zeros(size(fsListQ10));
Ebelow10_A = zeros(size(fsListQ10));
Ebelow10_B = zeros(size(fsListQ10));
for k = 1:numel(fsListQ10)
    fsTest = fsListQ10(k);
    asr10_A(k) = compute_asr_db(ac, Fa, fsTest);
    asr10_B(k) = compute_asr_db(sc, Fa, fsTest);
    Ebelow10_A(k) = 1 / (1 + 10^(asr10_A(k)/10));
    Ebelow10_B(k) = 1 / (1 + 10^(asr10_B(k)/10));
    fprintf('fs = %5d Hz | A: ASR = %7.2f dB, E(fs/2) = %.6f | B: ASR = %7.2f dB, E(fs/2) = %.6f\n', ...
            fsTest, asr10_A(k), Ebelow10_A(k), asr10_B(k), Ebelow10_B(k));
end
T10 = table(fsListQ10(:)/1000, asr10_A(:), Ebelow10_A(:), asr10_B(:), Ebelow10_B(:), ...
    'VariableNames', {'fs_kHz','ASR_A_dB','E_below_A','ASR_B_dB','E_below_B'});
writetable(T10, results_file('Q10_asr.csv'));
R.fsListQ10 = fsListQ10;  R.asr10_A = asr10_A;  R.asr10_B = asr10_B;

% Compare the mean-square energy of Researcher B on the fine grid and after 8 kHz sampling.
sc_8k = adc_model(sc, Fa/8000, [], Inf, 1);
E_sc_cont = sum(sc.^2)/Fa;
E_sc_8k = sum(sc_8k.^2)/8000;
rel_diff_E = abs(E_sc_8k-E_sc_cont)/E_sc_cont*100;
fprintf('Researcher B energy: fine grid = %.6e, 8 kHz samples = %.6e, difference = %.4f %%\n', ...
        E_sc_cont, E_sc_8k, rel_diff_E);
R.E_sc_cont = E_sc_cont;  R.E_sc_8k = E_sc_8k;  R.relDiffE = rel_diff_E;

% Save an 8 kHz listening excerpt obtained without anti-aliasing filtering.
B8 = adc_model(sc(i1:i2), Fa/8000, [], Inf, 1);
audiowrite(results_file('Q10_B_8k_no_filter.wav'), B8/max(abs(B8)), 8000);
listenQ10 = false;
if listenQ10
    play_safe(B8, 8000);
end
clear sc_8k B8;

%% Q11: Design Butterworth and elliptic low-pass filters for the candidate sampling frequencies
fprintf('\n========== Q11: minimum filter orders ==========\n');
Fa = 192000;
% Use the common passband edge calculated in Q9.
fsList = [8 12 16 24] * 1000;
fpList = [fp 3400];
types  = {'butter', 'ellip'};
ordQ11 = nan(numel(fsList), 4);    % columns: butter fp, ellip fp, butter 3.4k, ellip 3.4k (NaN = dash)

for j = 1:2
    fprintf('\nfp = %d Hz\n  fs (kHz) | Butterworth | Elliptic\n', fpList(j));
    for i = 1:numel(fsList)
        fst = fsList(i) - fpList(j);
        s = {'-', '-'};                      % A dash indicates that the required stopband edge is not above the passband edge.
        if fst > fpList(j)
            for t = 1:2
                [~, n] = design_lowpass(types{t}, fpList(j), fst, Fa);
                s{t} = sprintf('%d', n);
                ordQ11(i, 2*(j-1)+t) = n;
            end
        end
        fprintf('  %8g | %11s | %8s\n', fsList(i)/1000, s{1}, s{2});
    end
end
T11 = array2table([fsList(:)/1000 ordQ11], 'VariableNames', ...
      {'fs_kHz','Butter_fpQ9','Ellip_fpQ9','Butter_3k4','Ellip_3k4'});
writetable(T11, results_file('Q11_orders.csv'));
R.ordQ11 = ordQ11;

%% ---------------- Frequency responses for the 16 kHz configuration ----------------
fs = 16000;  fst = fs - fp;  f = (0:5:24000)';
[sosB, nB] = design_lowpass('butter', fp, fst, Fa);
[sosE, nE] = design_lowpass('ellip',  fp, fst, Fa);
fprintf('\nfs = 16 kHz, fp = %d Hz: Butterworth order %d (%d sections), elliptic order %d (%d sections)\n', ...
        fp, nB, size(sosB,1), nE, size(sosE,1));
dbB = 20*log10(abs(sos_response(sosB, f, Fa)) + eps);
dbE = 20*log10(abs(sos_response(sosE, f, Fa)) + eps);

figure;
subplot(2,1,1); hold on; grid on;                          % Full frequency range.
plot(f/1e3, dbB, 'b', f/1e3, dbE, 'r', 'LineWidth', 1.3);
plot([0 fp]/1e3, [-1 -1], 'k--', 'LineWidth', 1.5);        % 1 dB passband limit.
plot([fst 24000]/1e3, [-40 -40], 'k--', 'LineWidth', 1.5); % 40 dB stopband limit.
plot([fp fp]/1e3, [-100 5], 'k:');  plot([fst fst]/1e3, [-100 5], 'k:');
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)'); ylim([-100 5]);
title('Magnitude responses, fs = 16 kHz'); legend('Butterworth', 'Elliptic', 'specification');

subplot(2,1,2); hold on; grid on;                          % Enlarged view of the passband.
k = f <= fp;
plot(f(k)/1e3, dbB(k), 'b', f(k)/1e3, dbE(k), 'r', 'LineWidth', 1.3);
plot([0 fp]/1e3, [-1 -1], 'k--', 'LineWidth', 1.5);
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)'); ylim([-1.5 0.3]);
title('Zoom of the passband, 0 to fp');
theme(gcf, "light")

saveas(gcf, results_file('Q11_responses.png'));
R.orderB16 = nB;  R.orderE16 = nE;

%% Q12: Calculate the alias-to-signal ratio after elliptic anti-aliasing filtering
% Evaluate the three configurations and compare their ASR values with the unfiltered results from Q10.
fprintf('\n========== Q12: ASR with elliptic anti-aliasing filter ==========\n');
fsListQ12 = [8000 16000 24000];
fpListQ12 = [3400 fp fp];
labelsQ12 = {'8 kHz, 3.4 kHz (telephone)', ...
             '16 kHz, Q9 band', ...
             '24 kHz, Q9 band'};
nEllipQ12 = zeros(1,3);
sectionsQ12 = zeros(1,3);
asr12_A = zeros(1,3);
asr12_B = zeros(1,3);
sosQ12 = cell(1,3);

for c = 1:3
    fs = fsListQ12(c);
    fpC = fpListQ12(c);
    fst = fs-fpC;
    [sosQ12{c}, nEllipQ12(c)] = design_lowpass('ellip', fpC, fst, Fa);
    sectionsQ12(c) = size(sosQ12{c},1);

    ac_filt = sosfilt(sosQ12{c}, ac);
    asr12_A(c) = compute_asr_db(ac_filt, Fa, fs);
    clear ac_filt;

    sc_filt = sosfilt(sosQ12{c}, sc);
    asr12_B(c) = compute_asr_db(sc_filt, Fa, fs);
    clear sc_filt;

    i10 = find(fsListQ10 == fs, 1);
    fprintf('%s | fp = %d Hz, fst = %d Hz, elliptic order = %d (%d SOS)\n', ...
            labelsQ12{c}, fpC, fst, nEllipQ12(c), sectionsQ12(c));
    fprintf('  Researcher A: Q10 = %.2f dB -> Q12 = %.2f dB (change = %+.2f dB)\n', ...
            asr10_A(i10), asr12_A(c), asr12_A(c)-asr10_A(i10));
    fprintf('  Researcher B: Q10 = %.2f dB -> Q12 = %.2f dB (change = %+.2f dB)\n', ...
            asr10_B(i10), asr12_B(c), asr12_B(c)-asr10_B(i10));
end

% Save the Q12 table (with the Q10 values next to it for comparison).
[~, ix] = ismember(fsListQ12, fsListQ10);
T12 = table(labelsQ12(:), fsListQ12(:)/1000, fpListQ12(:), fsListQ12(:)-fpListQ12(:), ...
    nEllipQ12(:), sectionsQ12(:), asr10_A(ix)', asr12_A(:), asr10_B(ix)', asr12_B(:), ...
    'VariableNames', {'Config','fs_kHz','fp_Hz','fst_Hz','EllipOrder','Sections', ...
                      'ASR_A_Q10','ASR_A_Q12','ASR_B_Q10','ASR_B_Q12'});
writetable(T12, results_file('Q12_asr.csv'));
R.asr12_A = asr12_A;  R.asr12_B = asr12_B;  R.nEllipQ12 = nEllipQ12;

% Save a 15 second excerpt of Researcher B for the fine-grid signal and each Q12 configuration.
Bex_fine = sc(i1:i2);
Bfine_48k = adc_model(Bex_fine, Fa/fr, [], Inf, 1);
audiowrite(results_file('Q12_B_fine_48k.wav'), Bfine_48k/max(abs(Bfine_48k)), fr);
for c = 1:3
    Bout = adc_model(Bex_fine, Fa/fsListQ12(c), sosQ12{c}, Inf, 1);
    audiowrite(results_file(sprintf('Q12_B_%dk.wav', fsListQ12(c)/1000)), ...
               Bout/max(abs(Bout)), fsListQ12(c));
end
listenQ12 = false;                % Set to true to play the fine-grid and filtered versions.
if listenQ12
    play_safe(Bfine_48k, fr);
    for c = 1:3
        Bout = adc_model(Bex_fine, Fa/fsListQ12(c), sosQ12{c}, Inf, 1);
        play_safe(Bout, fsListQ12(c));
    end
end
clear Bex_fine Bfine_48k Bout;


%% ---------------- Prepare the signals for Q13-Q16 ----------------
clear sc;   % Q13 and Q15 use Researcher A; release Researcher B's signal to reduce memory use.

%% Q13: Examine the DAC output images and zero-order-hold sinc droop
listenQ13 = false;                     % Set to true to play the four DAC output examples.
fsList = [16000 24000];
nfft   = 36864;                        % Welch segment length on the fine grid; gives approximately 5.208 Hz resolution.
sincf  = @(u) sin(pi*u + eps) ./ (pi*u + eps);       % Normalized sinc function used for the theoretical hold response.
exA    = (60*Fa + 1) : (75*Fa);        % Researcher A excerpt used for the listening examples (60 s to 75 s).
flt    = design_lowpass('ellip', 20000, fr - 20000, Fa);    % Filter used to prepare the listening signals at sampling rate fr.
bandpow = @(f, P, lo, hi) sum(P(f >= lo & f <= hi)) * (f(2) - f(1));

res = struct();
for c = 1:numel(fsList)
    fs  = fsList(c);
    OSR = Fa / fs;
    fprintf('\n===== Q13: fs = %d kHz (OSR = %d) =====\n', fs/1000, OSR);

    % --- Design the elliptic anti-aliasing and reconstruction filters ---
    [sos, n] = design_lowpass('ellip', fp, fs - fp, Fa);
    fprintf('elliptic order %d, %d sections\n', n, size(sos,1));

    % --- Sample the far-end voice using the ADC model ---
    x = adc_model(ac, OSR, sos, Inf, 1);

    % --- Reconstruct the samples using the zero-order hold and reconstruction filter ---
    [xc, xs] = dac_model(x, OSR, sos, Inf, 1);       % xs is the hold output; xc is the filtered DAC output.

    % --- Estimate the power spectral densities of the signals ---
    [f,  Ps] = psd_welch(xs, Fa, nfft);              % PSD of the zero-order-hold output.
    [~,  Pc] = psd_welch(xc, Fa, nfft);              % PSD of the filtered DAC output.
    [fx, Px] = psd_welch(x, fs, nfft/OSR);           % PSD of the discrete-time samples.

    % --- Calculate the theoretical and measured sinc droop at fp ---
    droopTheory = 20*log10(abs(sincf(fp/fs)));
    mH = f  >= fp-200 & f  <= fp;
    mX = fx >= fp-200 & fx <= fp;
    droopMeas = 10*log10(sum(Ps(mH)) / sum(Px(mX)));  % Compare the hold-output PSD with the sampled-signal PSD near fp.

    % --- Measure the first DAC image band relative to the 0-to-fp band ---
    imgHold = 10*log10(bandpow(f, Ps, fs-fp, fs+fp) / bandpow(f, Ps, 0, fp));
    imgFilt = 10*log10(bandpow(f, Pc, fs-fp, fs+fp) / bandpow(f, Pc, 0, fp));

    fprintf('droop at fp = %.0f Hz:  theory 20log10|sinc(fp/fs)| = %.2f dB   (measured %.2f dB)\n', fp, droopTheory, droopMeas);
    fprintf('first image band %d..%d Hz relative to 0..fp:  hold only = %.1f dB,  with reconstruction filter = %.1f dB\n', ...
            fs-fp, fs+fp, imgHold, imgFilt);
    res(c).fs = fs;  res(c).droop = droopTheory;  res(c).droopMeas = droopMeas;
    res(c).imgHold = imgHold;  res(c).imgFilt = imgFilt;

    % --- Plot the PSDs together with the theoretical sinc-squared response ---
    dB     = @(P) 10*log10(P + 1e-30);
    anchor = max(dB(Ps(f <= 1000)));                 % Align the theoretical sinc response with the low-frequency hold-output level.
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

    % --- Prepare the hold-only and filtered outputs for listening at rate fr ---
    yH = adc_model(xs(exA), Fa/fr, flt, Inf, 1);
    yF = adc_model(xc(exA), Fa/fr, flt, Inf, 1);
    pk = max([abs(yH); abs(yF); 1]);                 % Normalize only when the peak amplitude exceeds 1.
    audiowrite(results_file(sprintf('Q13_%dk_hold.wav', fs/1000)),     yH/pk, fr);
    audiowrite(results_file(sprintf('Q13_%dk_filtered.wav', fs/1000)), yF/pk, fr);
    out{2*c-1} = yH/pk;  out{2*c} = yF/pk;
    clear x xs xc Ps Pc Px yH yF;
end

% --- Summary of the measured DAC droop and image-band levels ---
fprintf('\n   fs      droop@fp   image band (hold)   image band (filtered)\n');
for c = 1:numel(res)
    fprintf('%5d Hz  %6.2f dB   %8.1f dB        %8.1f dB\n', res(c).fs, res(c).droop, res(c).imgHold, res(c).imgFilt);
end
writetable(struct2table(res), results_file('Q13_summary.csv'));
R.res13 = res;

% --- Optional playback of the four DAC output examples ---
if listenQ13
    lbl = {'16 kHz, hold only', '16 kHz, with reconstruction filter', '24 kHz, hold only', '24 kHz, with reconstruction filter'};
    for k = 1:4
        fprintf('Playing: %s\n', lbl{k});
        sound(out{k}, fr);  pause(length(out{k})/fr + 1);
    end
end



%% Q14: Calculate the converter-chain delay at 1 kHz
% Include the reconstruction filter, zero-order hold and anti-aliasing filter.
fprintf('\n========== Q14: converter chain delay at 1 kHz ==========\n');

cfg14   = [8000 3400; 16000 fp; 24000 fp];   % Sampling frequency and passband edge for each Q12 configuration.
types14 = {'butter', 'ellip'};
f0      = 1000;                                  % Frequency used to evaluate the converter-chain delay (Hz).
df      = 5;                                     % Frequency offset used for the numerical phase derivative (Hz).
w       = 2*pi*[f0-df, f0+df] / Fa;              % Angular frequencies in radians per fine-grid sample.

D = zeros(size(cfg14,1), 2, 3);                  % Delay results for each configuration and filter type: filter, hold and total (ms).

for i = 1:size(cfg14,1)
    fs  = cfg14(i,1);
    fpi = cfg14(i,2);
    tHold = 1/(2*fs);                            % A zero-order hold contributes half the sampling period as delay.
    fprintf('\nfs = %g kHz, fp = %g kHz\n', fs/1000, fpi/1000);

    for t = 1:2
        % Use the same filter design for the reconstruction and anti-aliasing filters.
        [sos, n] = design_lowpass(types14{t}, fpi, fs - fpi, Fa);

        % Calculate group delay from the phase change across the two nearby frequencies.
        % Summing the section phase changes avoids phase-unwrapping across 2*pi.
        dphi = 0;
        for k = 1:size(sos,1)
            h    = freqz(sos(k,1:3), sos(k,4:6), w);
            dphi = dphi + angle(h(2) * conj(h(1)));
        end
        tFilt = -dphi / (2*pi*2*df);             % Group delay contributed by one filter (seconds).

        total = 2*tFilt + tHold;
        D(i,t,:) = 1000 * [tFilt, tHold, total];

        fprintf('  %-6s order %2d | one filter %.4f ms | hold %.4f ms | chain (2 filters + hold) %.4f ms\n', ...
                types14{t}, n, 1000*tFilt, 1000*tHold, 1000*total);
    end
end

T14 = table(cfg14(:,1)/1000, squeeze(D(:,1,3)), squeeze(D(:,2,3)), ...
    'VariableNames', {'fs_kHz','Butter_chain_ms','Ellip_chain_ms'});
writetable(T14, results_file('Q14_delay.csv'));
R.D14 = D;

figure;
bar(D(:,:,3)); grid on;
set(gca, 'XTickLabel', {'8 kHz','16 kHz','24 kHz'});
xlabel('Converter rate f_s'); ylabel('Chain delay at 1 kHz (ms)');
title('Reconstruction filter + hold + anti-aliasing filter');
legend(types14, 'Location', 'best');
saveas(gcf, results_file('Q14_delay.png'));

%% Q15: Evaluate AGC, clipping and quantisation for the 16 kHz configuration
% Measure the SNR and determine the ADC and DAC resolutions required to reach 60 dB.
fprintf('\n========== Q15: AGC and resolution ==========\n');

% --- Prepare the 16 kHz ADC output used for the quantisation analysis ---
fs  = 16000;
OSR = Fa / fs;
aa  = design_lowpass('ellip', fp, fs - fp, Fa);
x   = adc_model(ac, OSR, aa, Inf, 1);            % Reference ADC output with quantisation disabled.
Px  = sum(x.^2);

% --- Define the gainless quantiser and the resulting signal-to-noise ratio ---
% The project quantiser applies the AGC gain before quantisation and removes it afterwards.
% The calculation is written inline here to evaluate the different settings in the SNR sweep.
quant = @(B, G) min(max(round(G*x*2^B/2) * (2/2^B), -1), 1 - 2/2^B) / G;
snr   = @(xq) 10*log10(Px / sum((xq - x).^2));

% --- Evaluate SNR over the specified clipping fractions and ADC bit depths ---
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
T15 = array2table([pList(:) Gp(:) SNR], 'VariableNames', ...
    [{'p','G'} cellstr(strcat("BA", string(BList)))]);
writetable(T15, results_file('Q15_snr.csv'));
R.pList = pList;  R.BList = BList;  R.SNR = SNR;

% --- Plot SNR against the clipped fraction for each ADC bit depth ---
pPlot = pList;  pPlot(pPlot == 0) = 1e-7;
figure; hold on; grid on;
for ib = 1:numel(BList)
    semilogx(pPlot, SNR(:,ib), '-o', 'LineWidth', 1.2, 'DisplayName', sprintf('B_A = %d', BList(ib)));
end
set(gca, 'XScale', 'log');
xlabel('p (last point: p = 0)'); ylabel('SNR (dB)');
title('SNR against the clipped fraction p'); legend('Location', 'best');
saveas(gcf, results_file('Q15_SNR_vs_p.png'));

% --- Find the clipping fraction that gives the highest SNR at each bit depth ---
[bestSNR, ibest] = max(SNR, [], 1);
fprintf('\nBest p for every BA:\n');
for ib = 1:numel(BList)
    fprintf('  BA = %2d: best p = %-7g (SNR = %.2f dB)\n', BList(ib), pList(ibest(ib)), bestSNR(ib));
end

% --- Select the clipping fraction and minimum ADC bit depth that meet the 60 dB SNR target ---
ibA = find(bestSNR >= 60, 1);
pChosen = pList(ibest(ibA));                     % Select the clipping fraction associated with the first bit depth meeting the target.
GChosen = agc_gain(x, pChosen);
% Search a finer range of bit depths at the selected clipping fraction.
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
writetable(table(BAll(:), SNRb(:), 6.02*BAll(:) + 1.76, 'VariableNames', {'BA','SNR_dB','Ideal_dB'}), ...
           results_file('Q15_SNR_vs_BA.csv'));

% --- Determine the minimum DAC bit depth using the same quantiser model ---
SNRd = zeros(size(BAll));
for ib = 1:numel(BAll)
    SNRd(ib) = snr(quant(BAll(ib), GChosen));    % Evaluate the DAC quantisation SNR at this bit depth.
end
BD = BAll(find(SNRd >= 60, 1));
fprintf('Minimum BD with SNR >= 60 dB: %d bits (SNR = %.2f dB)\n', BD, SNRd(BAll == BD));

%% ---------------- Listening examples (Researcher A, 60 s to 75 s) ----------------
listenQ15 = false;                              % Set to true to play the saved listening examples.
ex = (60*fs + 1) : (75*fs);

G1    = agc_gain(x, 0.01);                       % AGC gain for a clipping fraction of 1%.
x1    = quant(BA, G1);          x1 = x1(ex);
xSel  = quant(BA, GChosen);     xSel = xSel(ex);
x8    = quant(8, GChosen);      x8 = x8(ex);
x4    = quant(4, GChosen);      x4 = x4(ex);
e4    = x4 - x(ex);                              % Quantisation error for the 4-bit example.

audiowrite(results_file('Q15_clip1pct.wav'),  x1,   fs);
audiowrite(results_file('Q15_pchosen.wav'),   xSel, fs);
audiowrite(results_file('Q15_8bit.wav'),      x8,   fs);
audiowrite(results_file('Q15_4bit.wav'),      x4,   fs);
audiowrite(results_file('Q15_4bit_error.wav'), e4 / max(abs(e4)) * 0.9, fs);   % Increase the error level so it can be heard.

if listenQ15
    for s = {x1, xSel, x8, x4, e4/max(abs(e4))*0.9}
        sound(s{1}, fs);  pause(15 + 1);
    end
end

% --- Examine the 4-bit quantisation error using correlation and spectral analysis ---
xe = x(ex);

% Calculate the Pearson correlation coefficient without requiring corr().
e4c = e4(:) - mean(e4(:));
xec = xe(:) - mean(xe(:));
corrDenominator = sqrt(sum(e4c.^2) * sum(xec.^2));
if corrDenominator > 0
    rho = sum(e4c .* xec) / corrDenominator;
else
    rho = NaN;
end

fprintf('\n4-bit error: correlation with the signal = %.3f, error power = %.1f dB re signal\n', ...
        rho, 10*log10(sum(e4.^2)/sum(xe.^2)));
R.rho4bit = rho;
[fq, Pe] = psd_welch(e4, fs, 1024);
[~,  Ps] = psd_welch(xe, fs, 1024);
figure; hold on; grid on;
plot(fq/1000, 10*log10(Ps + 1e-30), 'b');
plot(fq/1000, 10*log10(Pe + 1e-30), 'r');
xlabel('Frequency (kHz)'); ylabel('PSD (dB)');
title('Signal and 4-bit quantisation error'); legend('signal', '4-bit error');
saveas(gcf, results_file('Q15_4bit_error_psd.png'));

%% ---------------- Q15 summary ----------------
fprintf('\n===== Q15 summary =====\n');
fprintf('p = %g, G = %.4f, BA = %d bits, BD = %d bits\n', pChosen, GChosen, BA, BD);
R.pChosen = pChosen;  R.GChosen = GChosen;  R.BA = BA;  R.BD = BD;

%% Q16: Compare the three system configurations
% Assemble the Phase 1 results required for the configuration comparison.
fprintf('\n========== Q16: three-configuration comparison ==========\n');

% --- Identify the three configurations and reuse their Q12 results ---
fsList16 = fsListQ12(:);
fpList16 = fpListQ12(:);
configLabels16 = {'Telephone'; '16 kHz Q9 band'; '24 kHz Q9 band'};

% Retrieve the elliptic-filter delay results calculated in Q14.
% The total includes the reconstruction filter, zero-order hold and anti-aliasing filter.
ellipDelay_ms = squeeze(D(:,2,3));
ellipDelay_ms = ellipDelay_ms(:);

% Report the bit depth obtained in Q15 and the fixed bit-depth baseline specified for Phase 2.
% Keep the Q15 result separate from the Phase 2 baseline, where BA and BD are both 14 bits.
BA_Q15 = BA;
BA_phase2 = 14;
dataRate_Q15_bps = fsList16 * BA_Q15;
dataRate_phase2_bps = fsList16 * BA_phase2;

% --- Estimate the echo-canceller tap count and multiplication rate for 64 ms ---
echoTaps = round(0.064*fsList16);       % Number of taps needed to represent 64 ms of echo.
multPerSecond = echoTaps .* fsList16;   % Multiplications per second for one multiply per tap per output sample.

% --- Assemble and save the Q16 comparison table ---
% Convert values to convenient display units; the calculations above remain unchanged.
Q16 = table(configLabels16, fsList16/1000, fpList16/1000, ...
    100*energyA_Q16(:), 100*energyB_Q16(:), nEllipQ12(:), ...
    ellipDelay_ms, asr12_A(:), asr12_B(:), dataRate_Q15_bps/1000, ...
    echoTaps, multPerSecond/1e6, ...
    'VariableNames', {'Configuration','fs_kHz','fp_kHz','EnergyA_pct', ...
    'EnergyB_pct','MinEllipticOrder','ChainDelay_ms','ASR_A_dB','ASR_B_dB', ...
    'DataRate_Q15_kbit_s','EchoCancellerTaps','MultiplicationsPerSecond_M'});

% Display the comparison as three compact command-window tables.
% The Q16 table itself is retained unchanged for CSV export below.
fprintf('\nQ16 SUMMARY 1: AUDIO BAND AND FILTER\n');
fprintf('%-18s %8s %8s %11s %11s %10s\n', ...
    'Configuration', 'fs (kHz)', 'fp (kHz)', 'Energy A (%)', ...
    'Energy B (%)', 'Ellip order');
fprintf('%s\n', repmat('-', 1, 80));
for q = 1:height(Q16)
    fprintf('%-18s %8.1f %8.1f %10.2f%% %10.2f%% %10d\n', ...
        Q16.Configuration{q}, Q16.fs_kHz(q), Q16.fp_kHz(q), ...
        Q16.EnergyA_pct(q), Q16.EnergyB_pct(q), Q16.MinEllipticOrder(q));
end

fprintf('\nQ16 SUMMARY 2: ECHO PERFORMANCE\n');
fprintf('%-18s %12s %12s %12s\n', ...
    'Configuration', 'Delay (ms)', 'ASR A (dB)', 'ASR B (dB)');
fprintf('%s\n', repmat('-', 1, 59));
for q = 1:height(Q16)
    fprintf('%-18s %12.3f %12.2f %12.2f\n', ...
        Q16.Configuration{q}, Q16.ChainDelay_ms(q), ...
        Q16.ASR_A_dB(q), Q16.ASR_B_dB(q));
end

fprintf('\nQ16 SUMMARY 3: DATA RATE AND ECHO-CANCELLER COST\n');
fprintf('%-18s %15s %12s %15s\n', ...
    'Configuration', 'Data rate (kbit/s)', 'Taps', 'Mults/s (M)');
fprintf('%s\n', repmat('-', 1, 66));
for q = 1:height(Q16)
    fprintf('%-18s %15.1f %12d %15.3f\n', ...
        Q16.Configuration{q}, Q16.DataRate_Q15_kbit_s(q), ...
        Q16.EchoCancellerTaps(q), Q16.MultiplicationsPerSecond_M(q));
end

outCsv = results_file('Q16_comparison.csv');
writetable(Q16, outCsv);
fprintf('\nSaved Q16 comparison table to:\n%s\n', outCsv);
fprintf('Data rate uses the Q15-selected BA = %d bits/sample.\n', BA_Q15);
fprintf('Q15 choice: p = %g, BA = %d bits, BD = %d bits.\n', pChosen, BA_Q15, BD);
fprintf('Phase 2 baseline specified by the handout: fs = 16 kHz, fp = 7.2 kHz, p = 0, BA = BD = 14.\n');
R.Q16 = Q16;

%% ---------------- save the key numbers and close the log ----------------
save(results_file('phase1_results.mat'), 'R');
fprintf('All results of phase 1 are in: %s\n', resDir);
diary off;