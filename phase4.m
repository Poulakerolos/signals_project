% phase4_q31_q32.m  -  Phase 4, Q31 and Q32 (channel estimation)
% Needs: ls_channel.m (put it in the functions folder), your functions
%        sound_system, dac_model, agc_gain, and results/phase3_channel.mat from Q24-Q25.
clear; close all; clc;
root = fileparts(mfilename('fullpath'));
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