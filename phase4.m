% phase4.m  -  Phase 4, Q31 to Q34 (channel estimation)
% Integrated script combining Q31-Q32 (from signals_project/phase4.m) and Q33-Q34.
% Needs: ls_channel.m (in signals_project/functions/), sound_system, dac_model,
%        adc_model, agc_gain, and results/phase3_channel.mat from Q24-Q25.
% Works both from signals_project_all/ and if copied directly into signals_project/.
clear; close all; clc;

here = fileparts(mfilename('fullpath'));
if exist(fullfile(here, 'functions'), 'dir')
    root = here;
elseif exist(fullfile(here, 'signals_project', 'functions'), 'dir')
    root = fullfile(here, 'signals_project');
else
    error('phase4:MissingFunctions', 'Cannot locate signals_project/functions.');
end
addpath(fullfile(root, 'functions'));
if ~exist(fullfile(root, 'results'), 'dir'), mkdir(fullfile(root, 'results')); end

%% ================= Q31: by hand and with the function =================
x31 = [2; 1; -1; 2];
h31 = [0.5; 0.25];
N31 = 2;

X31 = toeplitz(x31, [x31(1) 0]);               % 4 x 2 data matrix
d31 = X31 * h31;                               % no noise

fprintf('Q31, no noise\n');
disp('X ='),    disp(X31);
disp('d ='),    disp(d31');
disp('X''X ='), disp(X31' * X31);
disp('X''d ='), disp((X31' * d31)');
hHand = (X31' * X31) \ (X31' * d31);
fprintf('solution of X''X h = X''d:     h = [%.6f  %.6f]\n', hHand);
hFun  = ls_channel(x31, d31, N31, 0);
fprintf('ls_channel:                    h = [%.6f  %.6f]\n', hFun);

v31  = [0.1; -0.1; 0.1; -0.1];                 % with noise
dn31 = d31 + v31;

fprintf('\nQ31, with noise\n');
disp('d ='),    disp(dn31');
disp('X''d ='), disp((X31' * dn31)');
hHandN = (X31' * X31) \ (X31' * dn31);
fprintf('solution of X''X h = X''d:     h = [%.6f  %.6f]\n', hHandN);
hFunN  = ls_channel(x31, dn31, N31, 0);
fprintf('ls_channel:                    h = [%.6f  %.6f]\n', hFunN);

e31 = dn31 - X31 * hHandN;                     % error vector
fprintf('error vector e = d - X h:      e = [%.6f  %.6f  %.6f  %.6f]\n', e31);
fprintf('X''e = [%.2e  %.2e]   (should be zero)\n', X31' * e31);
fprintf('energy of e = %.5f,  energy of the noise v = %.5f\n', sum(e31.^2), sum(v31.^2));
fprintf('misalignment = %.1f dB\n', 10*log10(sum((h31 - hHandN).^2) / sum(h31.^2)));

%% ================= Q32: baseline channel estimate =================
% Baseline of Table 3: ERL 6 dB, ENR 30 dB, BD = BA = 14 bits, p = 0,
% training noise r.m.s. 0.25, M = 32000, N = 1024.
% If you already have the values of Phase 2 / Q29, put them here (empty = compute them).
roomScale = [];                                % common factor of the room gains
sigma_v   = [];                                % standard deviation of the noise on the fine grid

S   = load(fullfile(root, 'results', 'phase3_channel.mat'));
fs  = S.fs;  Fa = S.Fa;  OSR = S.OSR;  hc = S.hc;
P   = S.P;
P.BD = Inf;  P.BA = Inf;                       % ideal converters for the set-up

N = 1024;
M = 32000;
rng(1);
x = 0.25 * randn(M, 1);                        % training signal

% --- room level: echo return loss of 6 dB ---
if isempty(roomScale)
    h0 = measure_h(4096, hc, P);               % channel of the unscaled room
    roomScale = 10^(-6/20) / norm(h0);         % ERL = -20 log10 ||h|| = 6 dB
end
hcs   = roomScale * hc;
hLong = measure_h(4096, hcs, P);               % channel of the scaled room (long)
hTrue = hLong(1:N);                            % the N taps that the model can represent

% --- AGC gains, calibrated once with the training noise, p = 0 ---
dClean = sound_system(x, hcs, [], 0, P);       % echo only, no quantisers, no noise
dClean = dClean(1:M);
GD = agc_gain(x, 0);
GA = agc_gain(dClean, 0);

% --- microphone noise: ENR = 30 dB at the ADC output ---
Py = mean(dClean.^2);                          % power of the echo at the ADC output
if isempty(sigma_v)
    f  = linspace(0, Fa/2, 2^16)';
    g  = mean(abs(sos_resp(P.aa, f, Fa)).^2);  % power gain of the anti-aliasing filter for white noise
    sigma_v = sqrt(Py / (10^(30/10) * g));
end

% --- baseline converters and the experiment ---
P2 = P;  P2.BD = 14;  P2.BA = 14;  P2.GD = GD;  P2.GA = GA;

[~, ~, xq] = dac_model(x, OSR, P2.rec, P2.BD, P2.GD);   % samples that are really converted = reference
d = sound_system(x, hcs, [], sigma_v, P2);
d = d(1:M);

hHat = ls_channel(xq, d, N, 0);

% --- checks of the set-up ---
dN   = sound_system(x, hcs, [], sigma_v, P);   % noise only added (no quantisers)
ENR  = 10*log10(Py / mean((dN(1:M) - dClean).^2));
ERL  = 10*log10(mean(x.^2) / Py);
fprintf('\nQ32 set-up\n');
fprintf('  room factor = %.4f, ERL = %.2f dB\n', roomScale, ERL);
fprintf('  GD = %.4f, GA = %.4f\n', GD, GA);
fprintf('  sigma_v = %.5f, ENR = %.2f dB\n', sigma_v, ENR);

% --- result ---
mis = 10*log10(sum((hTrue - hHat).^2) / sum(hTrue.^2));
fprintf('\nQ32 result\n');
fprintf('  misalignment = %.1f dB\n', mis);
fprintf('  expected from (N/M)/ENR = %.1f dB\n', 10*log10((N/M) / 10^(ENR/10)));

t = (0:N-1)' / fs * 1000;                      % ms
figure;
subplot(3,1,1);
plot(t, hTrue, 'b'); hold on; grid on;
plot(t, hHat, 'r--');
xlabel('Time (ms)'); ylabel('Amplitude');
title(sprintf('Estimate and channel, N = %d, M = %d, misalignment = %.1f dB', N, M, mis));
legend('h[n]', 'estimate', 'Location', 'northeast');
subplot(3,1,2);
k = t <= 10;
plot(t(k), hTrue(k), 'b-o', 'MarkerSize', 3); hold on; grid on;
plot(t(k), hHat(k), 'r--x', 'MarkerSize', 4);
xlabel('Time (ms)'); ylabel('Amplitude');
title('Zoom: first 10 ms');
subplot(3,1,3);
plot(t, hTrue - hHat, 'k'); grid on;
xlabel('Time (ms)'); ylabel('h[n] - estimate');
title('Estimation error');
saveas(gcf, fullfile(root, 'results', 'Q32_estimate.png'));

% save for the next questions
save(fullfile(root, 'results', 'phase4_baseline.mat'), ...
     'x', 'xq', 'd', 'hTrue', 'hHat', 'roomScale', 'sigma_v', 'GD', 'GA', 'N', 'M');

%% ================= Q33: four estimators - misalignment and run time =================
% Uses Q32 baseline signals (xq, d, hTrue, N, M) directly so results align with Q32.
% Note: No plotting code is included in Q33 or Q34; arrays remain in the workspace.
ENR_base_dB = 30;
rms_train   = 0.25;
misalign_dB = @(h_ref, h_est) 10 * log10(sum((h_ref(:) - h_est(:)).^2) / sum(h_ref(:).^2));

fprintf('\n================================================================\n');
fprintf('Q33: LS Solvers vs Cross-Correlation (M = %d, N = %d, ENR = %g dB)\n', ...
    M, N, ENR_base_dB);
fprintf('================================================================\n');

sigma_x2 = mean(xq.^2);

t0 = tic;
X_q33 = toeplitz(xq, [xq(1), zeros(1, N-1)]);
t_buildX = toc(t0);

% Warm-up pass so first-call overhead does not skew timings.
h_tmp = pinv(X_q33) * d; %#ok<NASGU>
h_tmp = (X_q33' * X_q33) \ (X_q33' * d); %#ok<NASGU>
h_tmp = X_q33 \ d; %#ok<NASGU>
h_tmp = (X_q33' * d) / (M * sigma_x2); %#ok<NASGU>
Lfft_q33 = 2^nextpow2(M + N - 1);
h_tmp = real(ifft(fft(d, Lfft_q33) .* conj(fft(xq, Lfft_q33)))); %#ok<NASGU>
clear h_tmp;

nTiming         = 3;
t_pinv_vec      = zeros(nTiming, 1);
t_norm_vec      = zeros(nTiming, 1);
t_bs_vec        = zeros(nTiming, 1);
t_xcorr_mat_vec = zeros(nTiming, 1);
t_xcorr_fft_vec = zeros(nTiming, 1);

for r = 1:nTiming
    t0 = tic;
    h_pinv = pinv(X_q33) * d;
    t_pinv_vec(r) = toc(t0);

    t0 = tic;
    h_norm = (X_q33' * X_q33) \ (X_q33' * d);
    t_norm_vec(r) = toc(t0);

    t0 = tic;
    h_bs = X_q33 \ d;
    t_bs_vec(r) = toc(t0);

    t0 = tic;
    p_hat_mat   = (X_q33' * d) / M;
    h_xcorr_mat = p_hat_mat / sigma_x2;
    t_xcorr_mat_vec(r) = toc(t0);

    t0 = tic;
    r_dx        = real(ifft(fft(d, Lfft_q33) .* conj(fft(xq, Lfft_q33))));
    h_xcorr_fft = r_dx(1:N) / (M * sigma_x2);
    t_xcorr_fft_vec(r) = toc(t0);
end

t_pinv      = median(t_pinv_vec);
t_norm      = median(t_norm_vec);
t_bs        = median(t_bs_vec);
t_xcorr_mat = median(t_xcorr_mat_vec);
t_xcorr_fft = median(t_xcorr_fft_vec);

M_pinv_dB  = misalign_dB(hTrue, h_pinv);
M_norm_dB  = misalign_dB(hTrue, h_norm);
M_bs_dB    = misalign_dB(hTrue, h_bs);
M_xcorr_dB = misalign_dB(hTrue, h_xcorr_mat);

M_theory_LS_q33_dB    = 10 * log10(N / (M - N)) - ENR_base_dB;
M_theory_xcorr_q33_dB = 10 * log10((N / M) * (1 + 10^(-ENR_base_dB / 10)));

fprintf('Data matrix X construction time: %.4f s\n', t_buildX);
fprintf('Max |hHat_Q32 - (X\\d)|        : %.2e\n', max(abs(hHat - h_bs)));
fprintf('Max |xcorr_mat - xcorr_fft|    : %.2e\n\n', max(abs(h_xcorr_mat - h_xcorr_fft)));

fprintf('%-30s | %12s | %12s | %10s | %10s\n', ...
    'Method', 'Misalign (dB)', 'Max|diff-X\\d|', 'Time (s)', 'Speedup');
fprintf('%s\n', repmat('-', 1, 86));
fprintf('%-30s | %12.3f | %12.2e | %10.4f | %9.1fx\n', ...
    'pinv(X) * d', M_pinv_dB, max(abs(h_pinv - h_bs)), t_pinv, 1.0);
fprintf('%-30s | %12.3f | %12.2e | %10.4f | %9.1fx\n', ...
    'Normal eq: (X''X)\\(X''d)', M_norm_dB, max(abs(h_norm - h_bs)), t_norm, t_pinv / t_norm);
fprintf('%-30s | %12.3f | %12.2e | %10.4f | %9.1fx\n', ...
    'Backslash: X \\ d', M_bs_dB, 0, t_bs, t_pinv / t_bs);
fprintf('%-30s | %12.3f | %12.2e | %10.4f | %9.1fx\n', ...
    'Cross-corr (X''d)/(M*sx^2)', M_xcorr_dB, max(abs(h_xcorr_mat - h_bs)), t_xcorr_mat, t_pinv / t_xcorr_mat);
fprintf('%-30s | %12.3f | %12.2e | %10.4f | %9.1fx\n', ...
    'Cross-corr (FFT, no X needed)', M_xcorr_dB, max(abs(h_xcorr_fft - h_bs)), t_xcorr_fft, t_pinv / t_xcorr_fft);

fprintf('\nTheoretical predictions for Q33:\n');
fprintf('  LS theory (N/(M-N)/ENR)            : %.2f dB  (measured: %.2f dB)\n', ...
    M_theory_LS_q33_dB, M_bs_dB);
fprintf('  Cross-corr theory ((N/M)*(1+1/ENR)): %.2f dB  (measured: %.2f dB)\n', ...
    M_theory_xcorr_q33_dB, M_xcorr_dB);

%% ================= Q34: misalignment against M/N and against ENR =================
% ---- Part A: Misalignment vs M/N (from 1.1 to 32) at baseline ENR = 30 dB ----
fprintf('\n================================================================\n');
fprintf('Q34 Part A: Misalignment vs M/N (from 1.1 to 32, ENR = %g dB)\n', ENR_base_dB);
fprintf('================================================================\n');

ratios    = [1.1, 1.15, 1.2, 1.3, 1.5, 1.75, 2, 3, 4, 6, 8, 12, 16, 24, 32]';
M_list    = round(ratios * N);
M_max     = M_list(end);
nRatios   = numel(ratios);
nTrialsMN = 5;

mis_MN_lin       = zeros(nRatios, nTrialsMN);
mis_MN_trials_dB = zeros(nRatios, nTrialsMN);
condX_MN         = zeros(nRatios, 1);
M_trace_pred_dB  = zeros(nRatios, 1);

for tr = 1:nTrialsMN
    rng(100 + tr);
    x_raw_max = rms_train * randn(M_max, 1);
    [~, ~, x_max] = dac_model(x_raw_max, OSR, P2.rec, P2.BD, P2.GD);
    % sound_system starts from rest and is causal, so d_max(1:Mi) equals
    % the ADC output for x_raw_max(1:Mi) with the same noise prefix.
    d_max = sound_system(x_raw_max, hcs, [], sigma_v, P2);
    d_max = d_max(1:M_max);

    for i = 1:nRatios
        Mi    = M_list(i);
        x_sub = x_max(1:Mi);
        d_sub = d_max(1:Mi);
        h_hat = ls_channel(x_sub, d_sub, N, 0);

        rel_err_lin             = sum((hTrue - h_hat).^2) / sum(hTrue.^2);
        mis_MN_lin(i, tr)       = rel_err_lin;
        mis_MN_trials_dB(i, tr) = 10 * log10(rel_err_lin);

        % On trial 1, evaluate singular values of causal X_sub for near-(M=N) diagnostics.
        if tr == 1
            X_sub  = toeplitz(x_sub, [x_sub(1), zeros(1, N-1)]);
            s_vals = svd(X_sub, 'econ');
            condX_MN(i)        = s_vals(1) / max(s_vals(end), realmin);
            tr_inv             = sum(1 ./ max(s_vals.^2, realmin));
            M_trace_pred_dB(i) = 10 * log10((rms_train^2) * tr_inv) - ENR_base_dB;
        end
    end
end

M_meas_MN_dB  = 10 * log10(mean(mis_MN_lin, 2));
M_med_MN_dB   = median(mis_MN_trials_dB, 2);
M_asymp_MN_dB = 10 * log10(N ./ M_list) - ENR_base_dB;
M_MP_MN_dB    = 10 * log10(N ./ (M_list - N)) - ENR_base_dB;

fprintf('%5s | %5s | %10s | %10s | %12s | %10s | %11s | %10s\n', ...
    'M/N', 'M', 'Meas(mean)', 'Meas(med)', 'N/(M-N)/ENR', 'N/M/ENR', 'TracePred1', 'cond(X)');
fprintf('%s\n', repmat('-', 1, 95));
for i = 1:nRatios
    fprintf('%5.2f | %5d | %7.2f dB | %7.2f dB | %9.2f dB | %7.2f dB | %8.2f dB | %10.2e\n', ...
        ratios(i), M_list(i), M_meas_MN_dB(i), M_med_MN_dB(i), ...
        M_MP_MN_dB(i), M_asymp_MN_dB(i), M_trace_pred_dB(i), condX_MN(i));
end

% ---- Part B: Misalignment vs ENR (at baseline M = 32000) ----
fprintf('\n================================================================\n');
fprintf('Q34 Part B: Misalignment vs ENR (M = %d, N = %d, M/N = %.2f)\n', ...
    M, N, M / N);
fprintf('================================================================\n');

sigma_v_from_enr = @(enr_dB) sigma_v * 10^((ENR_base_dB - enr_dB) / 20);
ENR_dB_list      = (0 : 5 : 60)';
nENR             = numel(ENR_dB_list);
nTrialsENR       = 5;

mis_ENR_lin       = zeros(nENR, nTrialsENR);
mis_ENR_trials_dB = zeros(nENR, nTrialsENR);

for tr = 1:nTrialsENR
    rng(200 + tr);
    x_raw = rms_train * randn(M, 1);
    [xc, ~, x_ref] = dac_model(x_raw, OSR, P2.rec, P2.BD, P2.GD);
    mc_echo = conv(xc(:), hcs(:), 'full');
    v_unit  = randn(size(mc_echo));

    for i = 1:nENR
        sigma_v_i = sigma_v_from_enr(ENR_dB_list(i));
        d_full    = adc_model(mc_echo + sigma_v_i * v_unit, OSR, P2.aa, P2.BA, P2.GA);
        h_hat     = ls_channel(x_ref, d_full(1:M), N, 0);

        rel_err_lin              = sum((hTrue - h_hat).^2) / sum(hTrue.^2);
        mis_ENR_lin(i, tr)       = rel_err_lin;
        mis_ENR_trials_dB(i, tr) = 10 * log10(rel_err_lin);
    end
end

M_meas_ENR_dB  = 10 * log10(mean(mis_ENR_lin, 2));
M_med_ENR_dB   = median(mis_ENR_trials_dB, 2);
M_asymp_ENR_dB = 10 * log10(N / M) - ENR_dB_list;
M_MP_ENR_dB    = 10 * log10(N / (M - N)) - ENR_dB_list;

fprintf('%8s | %10s | %10s | %10s | %12s | %10s | %10s\n', ...
    'ENR (dB)', 'sigma_v', 'Meas(mean)', 'Meas(med)', 'N/(M-N)/ENR', 'N/M/ENR', 'Meas - MP');
fprintf('%s\n', repmat('-', 1, 86));
for i = 1:nENR
    fprintf('%8.1f | %10.6f | %7.2f dB | %7.2f dB | %9.2f dB | %7.2f dB | %+7.2f dB\n', ...
        ENR_dB_list(i), sigma_v_from_enr(ENR_dB_list(i)), ...
        M_meas_ENR_dB(i), M_med_ENR_dB(i), ...
        M_MP_ENR_dB(i), M_asymp_ENR_dB(i), M_meas_ENR_dB(i) - M_MP_ENR_dB(i));
end

fprintf('\nPhase 4 Q31-Q34 completed.\n');

%% ================= local functions =================
function h = measure_h(Nh, hc, P)
% channel h[n] from a digital unit impulse (no noise, no quantisers)
    d = sound_system([1; zeros(Nh-1, 1)], hc, [], 0, P);
    h = d(1:Nh);
end

function H = sos_resp(sos, f, Fa)
% complex frequency response of a filter in sos form that runs on the fine grid
    w = 2*pi*f(:)/Fa;
    H = ones(size(w));
    for k = 1:size(sos, 1)
        H = H .* freqz(sos(k,1:3), sos(k,4:6), w);
    end
end
