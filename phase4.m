%% =========================================================
% Phase 4: Q31-Q37
% Integrated channel estimation, ERLE, speech training, and near-end speech tests.
%
% Required functions:
%   ls_channel, sound_system, dac_model, adc_model, agc_gain,
%   design_lowpass, get_voices, data_file
%
% Required files:
%   results/phase3_channel.mat
%   room_A.txt
%   Any speech files required by get_voices()
%
% Run this script from the project directory or place it beside the
% project folder. All generated figures are saved in results/.
%% =========================================================

clear;
clc;
close all;
%pkg load signal;

%% ===================== PATH SETUP =========================
here = fileparts(mfilename('fullpath'));

if exist(fullfile(here, 'functions'), 'dir')
    root = here;
elseif exist(fullfile(here, 'signals_project', 'functions'), 'dir')
    root = fullfile(here, 'signals_project');
else
    root = here;
end

if exist(fullfile(root, 'functions'), 'dir')
    addpath(fullfile(root, 'functions'));
end

if ~exist(fullfile(root, 'results'), 'dir')
    mkdir(fullfile(root, 'results'));
end

% Add the project root so project-level helper functions can be found.
addpath(root);

%% ===================== Q31: MANUAL AND FUNCTION LS =====================
x31 = [2; 1; -1; 2];
h31 = [0.5; 0.25];
N31 = 2;

X31 = toeplitz(x31, [x31(1) 0]);
d31 = X31 * h31;

fprintf('\n===================== Q31: NOISE-FREE CASE =====================\n');
disp('X =');    disp(X31);
disp('d =');    disp(d31');
disp('X''X ='); disp(X31' * X31);
disp('X''d ='); disp((X31' * d31)');

hHand = (X31' * X31) \ (X31' * d31);
fprintf('Manual solution: h = [%.6f  %.6f]\n', hHand);
hFun = ls_channel(x31, d31, N31, 0);
fprintf('ls_channel:      h = [%.6f  %.6f]\n', hFun);

v31 = [0.1; -0.1; 0.1; -0.1];
dn31 = d31 + v31;

fprintf('\n===================== Q31: NOISY CASE =====================\n');
disp('d =');    disp(dn31');
disp('X''d ='); disp((X31' * dn31)');

hHandN = (X31' * X31) \ (X31' * dn31);
fprintf('Manual solution: h = [%.6f  %.6f]\n', hHandN);
hFunN = ls_channel(x31, dn31, N31, 0);
fprintf('ls_channel:      h = [%.6f  %.6f]\n', hFunN);

e31 = dn31 - X31 * hHandN;
fprintf('Error vector e = [%.6f  %.6f  %.6f  %.6f]\n', e31);
fprintf('X''e = [%.2e  %.2e] (should be zero)\n', X31' * e31);
fprintf('Error energy = %.5f, noise energy = %.5f\n', ...
    sum(e31.^2), sum(v31.^2));
fprintf('Misalignment = %.1f dB\n', ...
    10 * log10(sum((h31 - hHandN).^2) / sum(h31.^2)));

%% ===================== Q32: BASELINE CHANNEL ESTIMATE =====================
fprintf('\n===================== Q32: BASELINE CHANNEL ESTIMATION =====================\n');

phase3File = fullfile(root, 'results', 'phase3_channel.mat');
if ~exist(phase3File, 'file')
    error('phase4:MissingPhase3File', ...
        'Required file not found: %s', phase3File);
end

roomScale = [];
sigma_v_q32 = [];

S = load(phase3File);
fs = S.fs;
Fa = S.Fa;
OSR = S.OSR;
hc = S.hc;
P = S.P;
P.BD = Inf;
P.BA = Inf;

N = 1024;
M = 32000;
rng(1);
x = 0.25 * randn(M, 1);

if isempty(roomScale)
    h0 = measure_h(4096, hc, P);
    roomScale = 10^(-6/20) / norm(h0);
end

hcs_q32 = roomScale * hc;
hLong = measure_h(4096, hcs_q32, P);
hTrue = hLong(1:N);

dClean = sound_system(x, hcs_q32, [], 0, P);
dClean = dClean(1:M);

GD_q32 = agc_gain(x, 0);
GA_q32 = agc_gain(dClean, 0);

Py = mean(dClean.^2);
if isempty(sigma_v_q32)
    f = linspace(0, Fa/2, 2^16)';
    g = mean(abs(sos_resp(P.aa, f, Fa)).^2);
    sigma_v_q32 = sqrt(Py / (10^(30/10) * g));
end

P2_q32 = P;
P2_q32.BD = 14;
P2_q32.BA = 14;
P2_q32.GD = GD_q32;
P2_q32.GA = GA_q32;

[~, ~, xq] = dac_model(x, OSR, P2_q32.rec, P2_q32.BD, P2_q32.GD);
d = sound_system(x, hcs_q32, [], sigma_v_q32, P2_q32);
d = d(1:M);

hHat = ls_channel(xq, d, N, 0);

dN = sound_system(x, hcs_q32, [], sigma_v_q32, P);
ENR = 10 * log10(Py / mean((dN(1:M) - dClean).^2));
ERL = 10 * log10(mean(x.^2) / Py);

fprintf('Q32 setup:\n');
fprintf('  Room factor = %.4f, ERL = %.2f dB\n', roomScale, ERL);
fprintf('  GD = %.4f, GA = %.4f\n', GD_q32, GA_q32);
fprintf('  sigma_v = %.5f, ENR = %.2f dB\n', sigma_v_q32, ENR);

mis = 10 * log10(sum((hTrue - hHat).^2) / sum(hTrue.^2));
fprintf('Q32 misalignment = %.1f dB\n', mis);
fprintf('Expected from (N/M)/ENR = %.1f dB\n', ...
    10 * log10((N/M) / 10^(ENR/10)));

t = (0:N-1)' / fs * 1000;
figQ32 = figure('Name', 'Q32 - Baseline channel estimate');
subplot(3,1,1);
plot(t, hTrue, 'b');
hold on;
grid on;
plot(t, hHat, 'r--');
xlabel('Time (ms)');
ylabel('Amplitude');
title(sprintf('Estimate and channel, N = %d, M = %d, misalignment = %.1f dB', N, M, mis));
legend('h[n]', 'Estimate', 'Location', 'northeast');

subplot(3,1,2);
kZoom = t <= 10;
plot(t(kZoom), hTrue(kZoom), 'b-o', 'MarkerSize', 3);
hold on;
grid on;
plot(t(kZoom), hHat(kZoom), 'r--x', 'MarkerSize', 4);
xlabel('Time (ms)');
ylabel('Amplitude');
title('Zoom: first 10 ms');

subplot(3,1,3);
plot(t, hTrue - hHat, 'k');
grid on;
xlabel('Time (ms)');
ylabel('h[n] - estimate');
title('Estimation error');

print(figQ32, fullfile(root, 'results', 'Q32_estimate.png'), '-dpng', '-r300');

save(fullfile(root, 'results', 'phase4_baseline.mat'), ...
    'x', 'xq', 'd', 'hTrue', 'hHat', 'roomScale', ...
    'sigma_v_q32', 'GD_q32', 'GA_q32', 'N', 'M');

%% ===================== Q33: LS SOLVERS AND CROSS-CORRELATION =====================
fprintf('\n===================== Q33: LS SOLVERS AND CROSS-CORRELATION =====================\n');

ENR_base_dB = 30;
misalign_dB = @(h_ref, h_est) ...
    10 * log10(sum((h_ref(:) - h_est(:)).^2) / sum(h_ref(:).^2));

sigma_x2 = mean(xq.^2);

tic;
X_q33 = toeplitz(xq, [xq(1), zeros(1, N-1)]);
t_buildX = toc;

% Warm-up calls are excluded from the timing measurements.
h_tmp = pinv(X_q33) * d; %#ok<NASGU>
h_tmp = (X_q33' * X_q33) \ (X_q33' * d); %#ok<NASGU>
h_tmp = X_q33 \ d; %#ok<NASGU>
h_tmp = (X_q33' * d) / (M * sigma_x2); %#ok<NASGU>
Lfft_q33 = 2^nextpow2(M + N - 1);
h_tmp = real(ifft(fft(d, Lfft_q33) .* conj(fft(xq, Lfft_q33)))); %#ok<NASGU>
clear h_tmp;

nTiming = 3;
t_pinv_vec = zeros(nTiming, 1);
t_norm_vec = zeros(nTiming, 1);
t_bs_vec = zeros(nTiming, 1);
t_xcorr_mat_vec = zeros(nTiming, 1);
t_xcorr_fft_vec = zeros(nTiming, 1);

for r = 1:nTiming
    tic;
    h_pinv = pinv(X_q33) * d;
    t_pinv_vec(r) = toc;

    tic;
    h_norm = (X_q33' * X_q33) \ (X_q33' * d);
    t_norm_vec(r) = toc;

    tic;
    h_bs = X_q33 \ d;
    t_bs_vec(r) = toc;

    tic;
    p_hat_mat = (X_q33' * d) / M;
    h_xcorr_mat = p_hat_mat / sigma_x2;
    t_xcorr_mat_vec(r) = toc;

    tic;
    r_dx = real(ifft(fft(d, Lfft_q33) .* conj(fft(xq, Lfft_q33))));
    h_xcorr_fft = r_dx(1:N) / (M * sigma_x2);
    t_xcorr_fft_vec(r) = toc;
end

t_pinv = median(t_pinv_vec);
t_norm = median(t_norm_vec);
t_bs = median(t_bs_vec);
t_xcorr_mat = median(t_xcorr_mat_vec);
t_xcorr_fft = median(t_xcorr_fft_vec);

M_pinv_dB = misalign_dB(hTrue, h_pinv);
M_norm_dB = misalign_dB(hTrue, h_norm);
M_bs_dB = misalign_dB(hTrue, h_bs);
M_xcorr_dB = misalign_dB(hTrue, h_xcorr_mat);

M_theory_LS_q33_dB = 10 * log10(N / (M-N)) - ENR_base_dB;
M_theory_xcorr_q33_dB = ...
    10 * log10((N/M) * (1 + 10^(-ENR_base_dB/10)));

fprintf('Data matrix construction time: %.4f s\n', t_buildX);
fprintf('Max |hHat_Q32 - (X\\d)| = %.2e\n', max(abs(hHat - h_bs)));
fprintf('Max |xcorr_mat - xcorr_fft| = %.2e\n\n', ...
    max(abs(h_xcorr_mat - h_xcorr_fft)));

fprintf('%-30s | %12s | %12s | %10s | %10s\n', ...
    'Method', 'Misalign (dB)', 'Max|diff-X\\d|', 'Time (s)', 'Speedup');
fprintf('%s\n', repmat('-', 1, 86));
fprintf('%-30s | %12.3f | %12.2e | %10.4f | %9.1fx\n', ...
    'pinv(X) * d', M_pinv_dB, max(abs(h_pinv-h_bs)), t_pinv, 1);
fprintf('%-30s | %12.3f | %12.2e | %10.4f | %9.1fx\n', ...
    'Normal equations', M_norm_dB, max(abs(h_norm-h_bs)), t_norm, t_pinv/t_norm);
fprintf('%-30s | %12.3f | %12.2e | %10.4f | %9.1fx\n', ...
    'Backslash: X \\ d', M_bs_dB, 0, t_bs, t_pinv/t_bs);
fprintf('%-30s | %12.3f | %12.2e | %10.4f | %9.1fx\n', ...
    'Cross-correlation matrix', M_xcorr_dB, ...
    max(abs(h_xcorr_mat-h_bs)), t_xcorr_mat, t_pinv/t_xcorr_mat);
fprintf('%-30s | %12.3f | %12.2e | %10.4f | %9.1fx\n', ...
    'Cross-correlation FFT', M_xcorr_dB, ...
    max(abs(h_xcorr_fft-h_bs)), t_xcorr_fft, t_pinv/t_xcorr_fft);

fprintf('\nQ33 theoretical predictions:\n');
fprintf('  LS theory: %.2f dB (measured: %.2f dB)\n', ...
    M_theory_LS_q33_dB, M_bs_dB);
fprintf('  Cross-correlation theory: %.2f dB (measured: %.2f dB)\n', ...
    M_theory_xcorr_q33_dB, M_xcorr_dB);

figQ33 = figure('Name', 'Q33 - Cross-correlation estimate');
tapIndex = 0:N-1;
subplot(2,1,1);
plot(tapIndex, hTrue, 'LineWidth', 1.1);
hold on;
grid on;
plot(tapIndex, h_xcorr_fft, '--', 'LineWidth', 1.0);
xlabel('Tap index, k');
ylabel('Amplitude');
title(sprintf('Q33: True channel and cross-correlation estimate (misalignment = %.2f dB)', M_xcorr_dB));
legend('True channel h[k]', 'Cross-correlation estimate', 'Location', 'best');

subplot(2,1,2);
plot(tapIndex, hTrue - h_xcorr_fft, 'LineWidth', 1.0);
grid on;
xlabel('Tap index, k');
ylabel('Estimation error');
title('Tap-by-tap estimation error');

print(figQ33, fullfile(root, 'results', 'Q33_cross_correlation_estimate.png'), '-dpng', '-r300');

%% ===================== Q34: MISALIGNMENT VS M/N AND ENR =====================
fprintf('\n===================== Q34 PART A: MISALIGNMENT VS M/N =====================\n');

ratios = [1.1, 1.15, 1.2, 1.3, 1.5, 1.75, 2, 3, 4, 6, 8, 12, 16, 24, 32]';
M_list = round(ratios * N);
M_max = M_list(end);
nRatios = numel(ratios);
nTrialsMN = 5;

rms_train = 0.25;
mis_MN_lin = zeros(nRatios, nTrialsMN);
mis_MN_trials_dB = zeros(nRatios, nTrialsMN);
condX_MN = zeros(nRatios, 1);
M_trace_pred_dB = zeros(nRatios, 1);

for tr = 1:nTrialsMN
    rng(100 + tr);
    x_raw_max = rms_train * randn(M_max, 1);
    [~, ~, x_max] = dac_model(x_raw_max, OSR, P2_q32.rec, P2_q32.BD, P2_q32.GD);
    d_max = sound_system(x_raw_max, hcs_q32, [], sigma_v_q32, P2_q32);
    d_max = d_max(1:M_max);

    for i = 1:nRatios
        Mi = M_list(i);
        x_sub = x_max(1:Mi);
        d_sub = d_max(1:Mi);
        h_hat = ls_channel(x_sub, d_sub, N, 0);

        rel_err_lin = sum((hTrue-h_hat).^2) / sum(hTrue.^2);
        mis_MN_lin(i,tr) = rel_err_lin;
        mis_MN_trials_dB(i,tr) = 10 * log10(rel_err_lin);

        if tr == 1
            X_sub = toeplitz(x_sub, [x_sub(1), zeros(1,N-1)]);
            s_vals = svd(X_sub, 'econ');
            condX_MN(i) = s_vals(1) / max(s_vals(end), realmin);
            tr_inv = sum(1 ./ max(s_vals.^2, realmin));
            M_trace_pred_dB(i) = ...
                10 * log10((rms_train^2) * tr_inv) - ENR_base_dB;
        end
    end
end

M_meas_MN_dB = 10 * log10(mean(mis_MN_lin, 2));
M_med_MN_dB = median(mis_MN_trials_dB, 2);
M_asymp_MN_dB = 10 * log10(N ./ M_list) - ENR_base_dB;
M_MP_MN_dB = 10 * log10(N ./ (M_list-N)) - ENR_base_dB;

fprintf('%5s | %5s | %10s | %10s | %12s | %10s | %11s | %10s\n', ...
    'M/N', 'M', 'Meas(mean)', 'Meas(med)', 'N/(M-N)/ENR', ...
    'N/M/ENR', 'TracePred1', 'cond(X)');
fprintf('%s\n', repmat('-', 1, 95));
for i = 1:nRatios
    fprintf('%5.2f | %5d | %7.2f dB | %7.2f dB | %9.2f dB | %7.2f dB | %8.2f dB | %10.2e\n', ...
        ratios(i), M_list(i), M_meas_MN_dB(i), M_med_MN_dB(i), ...
        M_MP_MN_dB(i), M_asymp_MN_dB(i), M_trace_pred_dB(i), condX_MN(i));
end

figQ34A = figure('Name', 'Q34 - Misalignment versus M/N');
[ax, hLeft, hRight] = plotyy(ratios, ...
    [M_meas_MN_dB, M_med_MN_dB, M_MP_MN_dB, M_asymp_MN_dB, M_trace_pred_dB], ...
    ratios, condX_MN, @plot, @semilogy);
axes(ax(1));
grid on;
xlabel('M/N');
ylabel('Misalignment (dB)');
title('Q34 Figure 1: Misalignment versus M/N at ENR = 30 dB');
set(hLeft(1), 'LineStyle', '-', 'Marker', 'o', 'LineWidth', 1.4);
set(hLeft(2), 'LineStyle', '--', 'Marker', 's', 'LineWidth', 1.1);
set(hLeft(3), 'LineStyle', '-', 'Color', 'k', 'LineWidth', 1.3);
set(hLeft(4), 'LineStyle', ':', 'Color', 'k', 'LineWidth', 1.3);
set(hLeft(5), 'LineStyle', '-.', 'Marker', 'd', 'LineWidth', 1.0);
set(hRight, 'LineStyle', '-', 'Marker', '^', 'LineWidth', 1.1);
ylabel(ax(2), 'Condition number, kappa(X)');
legend([hLeft(:); hRight], ...
    {'Measured mean', 'Measured median', ...
     'Finite-sample prediction N/(M-N)/ENR', ...
     'Asymptotic prediction N/M/ENR', ...
     'Trace prediction (trial 1)', 'Condition number'}, ...
    'Location', 'best');
print(figQ34A, fullfile(root, 'results', 'Q34_Figure1_misalignment_vs_MN.png'), '-dpng', '-r300');

fprintf('\n===================== Q34 PART B: MISALIGNMENT VS ENR =====================\n');

sigma_v_from_enr = @(enr_dB) sigma_v_q32 * 10^((ENR_base_dB-enr_dB)/20);
ENR_dB_list = (0:5:60)';
nENR = numel(ENR_dB_list);
nTrialsENR = 5;

mis_ENR_lin = zeros(nENR, nTrialsENR);
mis_ENR_trials_dB = zeros(nENR, nTrialsENR);

lastFineIndex = (M-1) * OSR + 1;
downsampleIdx = 1:OSR:lastFineIndex;
assert(numel(downsampleIdx) == M, 'Unexpected ADC downsampling length.');
Lfft_q34 = 2^nextpow2(M + N - 1);

for tr = 1:nTrialsENR
    fprintf('\nQ34 Part B trial %d/%d\n', tr, nTrialsENR);
    rng(200 + tr);
    x_raw = rms_train * randn(M, 1);
    [xc, ~, x_ref] = dac_model(x_raw, OSR, P2_q32.rec, P2_q32.BD, P2_q32.GD);
    x_ref = x_ref(:);
    mc_echo = conv(xc(:), hcs_q32(:), 'full');
    v_unit = randn(size(mc_echo));

    if isempty(P2_q32.aa)
        echo_filt = mc_echo(1:lastFineIndex);
        noise_filt = v_unit(1:lastFineIndex);
    else
        echo_filt = sosfilt(P2_q32.aa, mc_echo(1:lastFineIndex));
        noise_filt = sosfilt(P2_q32.aa, v_unit(1:lastFineIndex));
    end

    echo_ds = echo_filt(downsampleIdx);
    noise_ds = noise_filt(downsampleIdx);

    X_q34 = toeplitz(x_ref, [x_ref(1), zeros(1,N-1)]);
    G_q34 = X_q34' * X_q34;
    G_q34 = (G_q34 + G_q34') / 2;
    [R_q34, cholFlag] = chol(G_q34);
    clear X_q34 G_q34;

    if cholFlag ~= 0
        error('phase4:Q34CholeskyFailed', ...
            'X''*X was not positive definite in trial %d.', tr);
    end

    Xfft_q34 = fft(x_ref, Lfft_q34);

    for i = 1:nENR
        sigma_v_i = sigma_v_from_enr(ENR_dB_list(i));
        d_pre = echo_ds + sigma_v_i * noise_ds;

        if ~isinf(P2_q32.BA)
            q_adc = 2 / 2^P2_q32.BA;
            v_adc = round(P2_q32.GA * d_pre / q_adc) * q_adc;
            v_adc = min(max(v_adc, -1), 1-q_adc);
            d_used = v_adc / P2_q32.GA;
        else
            d_used = d_pre;
        end

        corr_q34 = real(ifft(fft(d_used, Lfft_q34) .* conj(Xfft_q34)));
        rhs_q34 = corr_q34(1:N);
        h_hat = R_q34 \ (R_q34' \ rhs_q34);

        if tr == 1 && i == 1
            d_reference = adc_model(mc_echo + sigma_v_i*v_unit, ...
                OSR, P2_q32.aa, P2_q32.BA, P2_q32.GA);
            adc_diff = max(abs(d_reference(1:M)-d_used));
            h_reference = ls_channel(x_ref, d_used, N, 0);
            ls_diff = max(abs(h_reference(:)-h_hat(:)));
            fprintf('  Validation: ADC difference = %.3g, LS difference = %.3g\n', ...
                adc_diff, ls_diff);
            if adc_diff > 1e-10
                warning('phase4:ADCOptimizationDifference', ...
                    'Optimized ADC path differs from adc_model by %.3g.', adc_diff);
            end
            if ls_diff > 1e-8 * max(1, norm(h_reference, inf))
                warning('phase4:LSOptimizationDifference', ...
                    'Optimized LS solution differs from ls_channel by %.3g.', ls_diff);
            end
        end

        rel_err_lin = sum((hTrue-h_hat).^2) / sum(hTrue.^2);
        mis_ENR_lin(i,tr) = rel_err_lin;
        mis_ENR_trials_dB(i,tr) = 10 * log10(rel_err_lin);
    end
end

M_meas_ENR_dB = 10 * log10(mean(mis_ENR_lin, 2));
M_med_ENR_dB = median(mis_ENR_trials_dB, 2);
M_asymp_ENR_dB = 10 * log10(N/M) - ENR_dB_list;
M_MP_ENR_dB = 10 * log10(N/(M-N)) - ENR_dB_list;

fprintf('%8s | %10s | %10s | %10s | %12s | %10s | %10s\n', ...
    'ENR (dB)', 'sigma_v', 'Meas(mean)', 'Meas(med)', ...
    'N/(M-N)/ENR', 'N/M/ENR', 'Meas - MP');
fprintf('%s\n', repmat('-', 1, 86));
for i = 1:nENR
    fprintf('%8.1f | %10.6f | %7.2f dB | %7.2f dB | %9.2f dB | %7.2f dB | %+7.2f dB\n', ...
        ENR_dB_list(i), sigma_v_from_enr(ENR_dB_list(i)), ...
        M_meas_ENR_dB(i), M_med_ENR_dB(i), ...
        M_MP_ENR_dB(i), M_asymp_ENR_dB(i), ...
        M_meas_ENR_dB(i)-M_MP_ENR_dB(i));
end

figQ34B = figure('Name', 'Q34 - Misalignment versus ENR');
plot(ENR_dB_list, M_meas_ENR_dB, 'o-', 'LineWidth', 1.4);
hold on;
grid on;
plot(ENR_dB_list, M_med_ENR_dB, 's--', 'LineWidth', 1.1);
plot(ENR_dB_list, M_MP_ENR_dB, 'k-', 'LineWidth', 1.3);
plot(ENR_dB_list, M_asymp_ENR_dB, 'k:', 'LineWidth', 1.3);
xlabel('ENR (dB)');
ylabel('Misalignment (dB)');
title(sprintf('Q34 Figure 2: Misalignment versus ENR (M = %d, N = %d)', M, N));
legend('Measured mean', 'Measured median', ...
    'Finite-sample prediction N/(M-N)/ENR', ...
    'Asymptotic prediction N/M/ENR', 'Location', 'best');
print(figQ34B, fullfile(root, 'results', 'Q34_Figure2_misalignment_vs_ENR.png'), '-dpng', '-r300');

%% ===================== COMMON SETUP FOR Q35-Q37 =====================
% Q35, Q36, and Q37 use the same room, ERL, AGC, noise, and true-channel setup.
fprintf('\n===================== COMMON SETUP FOR Q35-Q37 =====================\n');

fs = 16000;
Fa = 192000;
OSR = Fa/fs;
fp = 7200;
N = 1024;
M = 32000;
sk = 1001:M;

[sos, ~] = design_lowpass('ellip', fp, fs-fp, Fa);

P0.OSR = OSR;
P0.rec = sos;
P0.aa = sos;
P0.BD = Inf;
P0.BA = Inf;
P0.GD = 1;
P0.GA = 1;

roomFile = data_file('room_A.txt');
Rroom = load(roomFile);
tau = Rroom(:,1);
a = Rroom(:,2);
hcA = accumarray(round(tau*Fa)+1, a);

rng(1);
wCal = randn(M,1);
wCal = 0.25*wCal/sqrt(mean(wCal.^2));

d0Cal = sound_system(wCal, hcA, [], 0, P0);
d0Cal = d0Cal(1:M);

kRoom = 10^(-6/20) * ...
    sqrt(mean(wCal(sk).^2)/mean(d0Cal(sk).^2));
hcs = kRoom * hcA;

d1Cal = sound_system(wCal, hcs, [], 0, P0);
d1Cal = d1Cal(1:M);

GD = agc_gain(wCal, 0);
GA = agc_gain(d1Cal, 0);

P2 = P0;
P2.GD = GD;
P2.GA = GA;
P2.BD = 14;
P2.BA = 14;

rng(3);
vt = sound_system(zeros(20000,1), hcs, [], 1, P0);
Pv1 = mean(vt(2000:end).^2);
sigma_v = sqrt(mean(d1Cal(sk).^2)/1000/Pv1);

dh = sound_system([1; zeros(N-1,1)], hcs, [], 0, P0);
h_true = dh(1:N);

mis = @(hh) 10*log10(sum((h_true-hh).^2)/sum(h_true.^2));

fprintf('Common calibration:\n');
fprintf('  Room scale k = %.4f\n', kRoom);
fprintf('  GD = %.4f, GA = %.4f\n', GD, GA);
fprintf('  sigma_v = %.5f\n', sigma_v);

%% ===================== Q35: ERLE ON TRAINING AND NEW NOISE =====================
fprintf('\n===================== Q35: ERLE GENERALIZATION =====================\n');

erle = @(dSig, xSig, hh) ...
    10*log10(sum(dSig.^2) / sum((dSig-filter(hh,1,xSig)).^2));

Mnew = 32000;
rng(99);
xn = randn(Mnew,1);
xn = 0.25*xn/sqrt(mean(xn.^2));

rng(98);
dn = sound_system(xn, hcs, [], sigma_v, P2);
dn = dn(1:Mnew);

fprintf('ERLE on new white noise with the true channel = %.1f dB\n', ...
    erle(dn, xn, h_true));

Ms = [round(1.5*N), 32*N];
trials = [20, 4];
res35 = zeros(numel(Ms), 3);

fprintf('\n     M     M/N  trials  ERLE train (dB)  ERLE new noise (dB)  misalignment (dB)\n');

for i = 1:numel(Ms)
    Mi = Ms(i);
    T = trials(i);
    et = zeros(T,1);
    en = zeros(T,1);
    mm = zeros(T,1);

    for tr = 1:T
        rng(1000*i+tr);
        xTrain = randn(Mi,1);
        xTrain = 0.25*xTrain/sqrt(mean(xTrain.^2));

        dTrain = sound_system(xTrain, hcs, [], sigma_v, P2);
        dTrain = dTrain(1:Mi);

        h_est = ls_channel(xTrain, dTrain, N, 0);
        et(tr) = erle(dTrain, xTrain, h_est);
        en(tr) = erle(dn, xn, h_est);
        mm(tr) = mis(h_est);
    end

    res35(i,:) = [mean(et), mean(en), mean(mm)];
    fprintf('%6d  %5.1f  %6d  %15.1f  %19.1f  %17.1f\n', ...
        Mi, Mi/N, T, res35(i,1), res35(i,2), res35(i,3));
end

fprintf('\nQ35 theoretical predictions (ENR = 30 dB):\n');
for i = 1:numel(Ms)
    Mi = Ms(i);
    Etr = 10*log10(1001/(1-N/Mi));
    Ene = 10*log10(1001/(1+N/(Mi-N-1)));
    fprintf('  M/N = %4.1f: ERLE train ~ %.1f dB, ERLE new ~ %.1f dB\n', ...
        Mi/N, Etr, Ene);
end

figQ35 = figure('Name', 'Q35 - ERLE generalization');
bar([res35(:,1), res35(:,2)]);
set(gca, 'XTick', 1:numel(Ms), ...
    'XTickLabel', {'M = 1.5N', 'M = 32N'});
ylabel('ERLE (dB)');
grid on;
legend('On training data', 'On new white noise', 'Location', 'southwest');
title('Q35: ERLE on training data and new white noise');
print(figQ35, fullfile(root, 'results', 'Q35_erle.png'), '-dpng', '-r200');

%% ===================== Q36: SPEECH TRAINING =====================
fprintf('\n===================== Q36: CHANNEL ESTIMATION USING SPEECH =====================\n');

% Load the far-end and near-end speech signals.
[ac, sc, fr, FaVoice] = get_voices();
clear sc;

exA = ac(60*FaVoice+1:75*FaVoice);
clear ac;

GF = agc_gain(adc_model(exA, OSR, sos, Inf, 1), 0);
xsp = adc_model(exA, OSR, sos, 14, GF);
clear exA;

step = fs/2;
starts = 1:step:length(xsp)-M+1;
if isempty(starts)
    error('phase4:SpeechExcerptTooShort', ...
        'The selected speech excerpt is shorter than the required training window.');
end

En = arrayfun(@(s) sum(xsp(s:s+M-1).^2), starts);
[~, i1] = max(En);
s_tr = starts(i1);

En2 = En;
En2(abs(starts-s_tr) < M) = -inf;
[~, i2] = max(En2);
if isinf(En2(i2))
    error('phase4:NoIndependentSpeechTestWindow', ...
        'Could not find a non-overlapping speech test window.');
end
s_te = starts(i2);

x_tr = xsp(s_tr:s_tr+M-1);
x_te = xsp(s_te:s_te+M-1);

fprintf('Speech windows:\n');
fprintf('  Training: %.1f - %.1f s\n', ...
    60+(s_tr-1)/fs, 60+(s_tr+M-1)/fs);
fprintf('  Testing:  %.1f - %.1f s\n', ...
    60+(s_te-1)/fs, 60+(s_te+M-1)/fs);

rng(10);
d_tr = sound_system(x_tr, hcs, [], sigma_v, P2);
d_tr = d_tr(1:M);

rng(11);
d_te = sound_system(x_te, hcs, [], sigma_v, P2);
d_te = d_te(1:M);

rng(12);
xw = randn(M,1);
xw = 0.25*xw/sqrt(mean(xw.^2));

rng(13);
dw = sound_system(xw, hcs, [], sigma_v, P2);
dw = dw(1:M);

yt = sound_system(x_tr, hcs, [], 0, P2);
yt = yt(1:M);
ENR_speech = 10*log10(mean(yt.^2)/(sigma_v^2*Pv1));

fprintf('ENR with speech training = %.1f dB\n', ENR_speech);
fprintf('White noise reference ENR = 30 dB\n');

Xs = toeplitz(x_tr, [x_tr(1), zeros(1,N-1)]);
sv = svd(Xs);
clear Xs;
cond_sp = (sv(1)/sv(end))^2;
lambda_q36 = 1e-4 * sv(1)^2;

Xn = toeplitz(xw, [xw(1), zeros(1,N-1)]);
sn = svd(Xn);
clear Xn;
cond_wn = (sn(1)/sn(end))^2;

erle_test = @(hh) 10*log10(sum(d_te.^2) / ...
    sum((d_te-filter(hh,1,x_te)).^2));

h_wn = ls_channel(xw, dw, N, 0);
h_sp = ls_channel(x_tr, d_tr, N, 0);
h_spr = ls_channel(x_tr, d_tr, N, lambda_q36);

fprintf('\nTraining Method          cond(X''X)   Misalignment(dB)   ERLE(dB)\n');
fprintf('-------------------------------------------------------------------\n');
fprintf('White noise, lambda=0    %10.2e   %12.1f   %12.1f\n', ...
    cond_wn, mis(h_wn), erle_test(h_wn));
fprintf('Speech, lambda=0         %10.2e   %12.1f   %12.1f\n', ...
    cond_sp, mis(h_sp), erle_test(h_sp));
fprintf('Speech, lambda=1e-4      %10.2e   %12.1f   %12.1f\n', ...
    cond_sp, mis(h_spr), erle_test(h_spr));
fprintf('Lambda = %.3e\n', lambda_q36);
fprintf('ERLE with true channel = %.1f dB\n', erle_test(h_true));

idx = 1:round(0.012*fs);
tm = (0:N-1)/fs*1000;

figQ36A = figure('Name', 'Q36 - Channel estimate zoom');
hold on;
grid on;
plot(tm(idx), h_true(idx), 'k', 'LineWidth', 2.5);
plot(tm(idx), h_sp(idx), 'r--', 'LineWidth', 1);
plot(tm(idx), h_spr(idx), 'b:', 'LineWidth', 1.5);
xlabel('Time (ms)');
ylabel('h[n]');
title('Q36: True channel and speech-trained estimates');
legend('True h', 'Speech, lambda = 0', ...
    'Speech, lambda = 10^{-4} lambda_{max}');
print(figQ36A, fullfile(root, 'results', 'Q36_h_zoom.png'), '-dpng', '-r300');

f = (0:N/2)'*fs/N;
Ht = abs(fft(h_true));
Es = abs(fft(h_true-h_sp));
Er = abs(fft(h_true-h_spr));

figQ36B = figure('Name', 'Q36 - Frequency-domain error');
hold on;
grid on;
plot(f, 20*log10(Ht(1:N/2+1)+1e-12), 'k', 'LineWidth', 1.5);
plot(f, 20*log10(Es(1:N/2+1)+1e-12), 'r');
plot(f, 20*log10(Er(1:N/2+1)+1e-12), 'b');
xlabel('Frequency (Hz)');
ylabel('Magnitude (dB)');
title('Q36: Channel and estimation error');
legend('|H| true', 'Error, lambda = 0', ...
    'Error, lambda = 10^{-4} lambda_{max}');
print(figQ36B, fullfile(root, 'results', 'Q36_err_freq.png'), '-dpng', '-r300');

fprintf('\nQ36 regularization analysis:\n');
for e = [-9 -8 -7 -6 -5 -4]
    lambda_i = 10^e * sv(1)^2;
    h_i = ls_channel(x_tr, d_tr, N, lambda_i);
    fprintf('lambda = 1e%d * lambda_max: mis = %.1f dB, ERLE = %.1f dB\n', ...
        e, mis(h_i), erle_test(h_i));
end

L = 512;
win = 0.5 - 0.5*cos(2*pi*(0:L-1)'/(L-1));
K = floor(M/L);
psd = @(xx) mean(abs(fft( ...
    reshape(xx(1:K*L), L, K).*repmat(win,1,K))).^2, 2);

Psp = psd(x_tr);
Pwn = psd(xw);
fL = (0:L/2)'*fs/L;

sm = @(v) conv(v, ones(15,1)/15, 'same');
fH = (0:N/2)'*fs/N;

H2 = abs(fft(h_true)).^2;
E2s = abs(fft(h_true-h_sp)).^2;
E2r = abs(fft(h_true-h_spr)).^2;

H2 = sm(H2(1:N/2+1));
E2s = sm(E2s(1:N/2+1));
E2r = sm(E2r(1:N/2+1));

figQ36C = figure('Name', 'Q36 - Training spectrum and channel error');
subplot(2,1,1);
hold on;
grid on;
plot(fL, 10*log10(Pwn(1:L/2+1)+1e-12), ...
    'Color', [0.5 0.5 0.5], 'LineWidth', 1.5);
plot(fL, 10*log10(Psp(1:L/2+1)+1e-12), ...
    'r', 'LineWidth', 1.5);
xlabel('Frequency (Hz)');
ylabel('Power (dB)');
title('Training signal: energy at each frequency');
legend('White noise', 'Speech', 'Location', 'southwest');

subplot(2,1,2);
hold on;
grid on;
plot(fH, 10*log10(H2+1e-12), 'k', 'LineWidth', 1.5);
plot(fH, 10*log10(E2s+1e-12), 'r', 'LineWidth', 1.2);
plot(fH, 10*log10(E2r+1e-12), 'b', 'LineWidth', 1.2);
xlabel('Frequency (Hz)');
ylabel('Power (dB)');
title('Channel power and estimation error');
legend('|H|^2 true', 'Error, lambda = 0', ...
    'Error, lambda = 10^{-4} lambda_{max}', 'Location', 'southwest');
print(figQ36C, fullfile(root, 'results', 'Q36_explain.png'), '-dpng', '-r300');

%% ===================== Q37: NEAR-END SPEECH DURING TRAINING =====================
fprintf('\n===================== Q37: NEAR-END SPEECH DURING TRAINING =====================\n');

rng(12);
xw37 = randn(M,1);
xw37 = 0.25*xw37/sqrt(mean(xw37.^2));

[ac37, sc37, fr37, FaVoice37] = get_voices();
clear ac37;

exB = sc37(122*FaVoice37+1:137*FaVoice37);
clear sc37;

Lw = M*OSR;
stepFine = FaVoice37/2;
startsB = 1:stepFine:length(exB)-Lw+1;

if isempty(startsB)
    error('phase4:NearEndExcerptTooShort', ...
        'The selected near-end speech excerpt is shorter than the required window.');
end

EnB = arrayfun(@(s) sum(exB(s:s+Lw-1).^2), startsB);
[~, ib] = max(EnB);
sB = exB(startsB(ib):startsB(ib)+Lw-1);
clear exB;

fprintf('Near-end speech window: %.1f - %.1f s\n', ...
    122+(startsB(ib)-1)/FaVoice37, ...
    122+(startsB(ib)-1+Lw)/FaVoice37);

yt37 = sound_system(xw37, hcs, [], 0, P0);
yt37 = yt37(1:M);
Py = mean(yt37(sk).^2);

ds = sound_system(zeros(M,1), hcs, sB, 0, P0);
ds = ds(1:M);
Ps1 = mean(ds(sk).^2);

g0 = sqrt(Py/Ps1);
Pv = sigma_v^2*Pv1;

fprintf('Py = %.3e, Pv = %.3e, ENR = %.1f dB\n', ...
    Py, Pv, 10*log10(Py/Pv));

pred = @(ENRvalue) 10*log10((N/M)/ENRvalue);
rel = [-Inf -20 -10 0 10];

fprintf('\n speech/echo (dB)   ENR_eff (dB)   predicted (dB)   measured (dB)   clipped samples\n');
res37 = zeros(numel(rel), 3);

for i = 1:numel(rel)
    if isinf(rel(i))
        sc_i = [];
        Ps = 0;
    else
        gi = g0*10^(rel(i)/20);
        sc_i = gi*sB;
        Ps = Py*10^(rel(i)/10);
    end

    rng(21);
    di = sound_system(xw37, hcs, sc_i, sigma_v, P2);
    di = di(1:M);

    P3 = P2;
    P3.BA = Inf;
    rng(21);
    dinf = sound_system(xw37, hcs, sc_i, sigma_v, P3);
    dinf = dinf(1:M);

    clipfrac = mean(abs(dinf)*GA > 1);
    h_est = ls_channel(xw37, di, N, 0);
    ENReff = Py/(Ps+Pv);

    res37(i,:) = [10*log10(ENReff), pred(ENReff), mis(h_est)];

    fprintf(' %12.0f   %12.1f   %14.1f   %13.1f   %10.2f %%\n', ...
        rel(i), res37(i,1), res37(i,2), res37(i,3), 100*clipfrac);
end

% Keep the clearer explanatory plot; the simpler plot from the original
% Q37 script displayed the same prediction-versus-measurement relationship.
enr = res37(:,1);
prd = res37(:,2);
msr = res37(:,3);
dif = msr-prd;

lab = arrayfun(@(r) sprintf('%d', r), rel, 'UniformOutput', false);
lab{1} = 'none';

figQ37A = figure('Name', 'Q37 - Prediction and measurement');
subplot(2,1,1);
hold on;
grid on;
plot(enr, prd, 'k-', 'LineWidth', 1.2);
plot(enr, msr, 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);
xlabel('Effective ENR during training (dB)');
ylabel('Misalignment (dB)');
title('Q37: Prediction and measured misalignment');
legend('Prediction', 'Measured', 'Location', 'northeast');

for i = 1:numel(enr)
    text(enr(i), msr(i)+2.5, ['Speech ' lab{i} ' dB'], ...
        'HorizontalAlignment', 'center', 'FontSize', 8);
end

subplot(2,1,2);
hold on;
grid on;
bar(enr, dif, 0.4);
plot([min(enr)-5, max(enr)+5], [0, 0], 'k-');
xlabel('Effective ENR during training (dB)');
ylabel('Measured - predicted (dB)');
title('Difference between measurement and prediction');
print(figQ37A, fullfile(root, 'results', 'Q37_clear.png'), '-dpng', '-r200');

% Estimate the channel at the 0 dB near-end speech level.
rng(21);
d0s = sound_system(xw37, hcs, g0*sB, sigma_v, P2);
d0s = d0s(1:M);
h_s = ls_channel(xw37, d0s, N, 0);

tm = (0:N-1)'/fs*1000;
idx = 1:round(0.015*fs);

figQ37B = figure('Name', 'Q37 - Channel estimate with near-end speech');
hold on;
grid on;
plot(tm(idx), h_true(idx), 'k', 'LineWidth', 2.5);
plot(tm(idx), h_s(idx), 'r--', 'LineWidth', 1);
xlabel('Time (ms)');
ylabel('h[n]');
title('Q37: First 15 ms of the true channel and estimate with near-end speech');
legend('True h', 'Estimate with near-end speech');
print(figQ37B, fullfile(root, 'results', 'Q37_h.png'), '-dpng', '-r200');

%% ===================== COMPLETION =====================
fprintf('\n============================================================\n');
fprintf('Phase 4 Q31-Q37 completed.\n');
fprintf('All figures were saved in: %s\n', fullfile(root, 'results'));
fprintf('============================================================\n');

%% ===================== LOCAL FUNCTIONS =====================
function h = measure_h(Nh, hc, P)
    impulse = [1; zeros(Nh-1,1)];
    d = sound_system(impulse, hc, [], 0, P);
    h = d(1:Nh);
end

function H = sos_resp(sos, f, Fa)
    w = 2*pi*f(:)/Fa;
    H = ones(size(w));
    for k = 1:size(sos,1)
        H = H .* freqz(sos(k,1:3), sos(k,4:6), w);
    end
end
