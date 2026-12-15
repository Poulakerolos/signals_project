% phase5_q38_q40.m  -  Phase 5, Q38 to Q40 (echo cancellation in a conversation)
% Needs: results/phase3_channel.mat (Q24-Q25), results/phase4_baseline.mat (Q31-Q32),
%        data/room_B.txt, and your functions: get_voices, sound_system, dac_model, adc_model,
%        agc_gain, ls_channel.
clear; close all; clc;
pkg load signal
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'functions'));
if ~exist(fullfile(root, 'results'), 'dir'), mkdir(fullfile(root, 'results')); end

%% ================= Set-up =================
S  = load(fullfile(root, 'results', 'phase3_channel.mat'));    % P, hc, fs, Fa, OSR
B0 = load(fullfile(root, 'results', 'phase4_baseline.mat'));   % x, GD, GA, sigma_v, roomScale, N

fs  = S.fs;   Fa = S.Fa;   OSR = S.OSR;
N   = B0.N;                                  % model length: 1024 taps
sigma_v = B0.sigma_v;                        % microphone noise (ENR = 30 dB)

P    = S.P;
P.BD = 14;  P.BA = 14;                       % baseline converters
P.GD = B0.GD;  P.GA = B0.GA;                 % AGC gains calibrated on the training noise (room A)
Pinf = P;  Pinf.BD = Inf;  Pinf.BA = Inf;    % no quantisers: to measure the true channels

% rooms A and B, both scaled by the same factor (ERL = 6 dB for room A)
hcA = B0.roomScale * S.hc;
RB  = load(fullfile(root, 'data', 'room_B.txt'));
hcB = B0.roomScale * accumarray(round(RB(:,1)*Fa) + 1, RB(:,2));

hA = measure_h(4096, hcA, Pinf);             % true channels (long)
hB = measure_h(4096, hcB, Pinf);

%% ================= The 18 s conversation =================
% 0-2 s training noise | 2-7 far-end speech | 7-10 double talk | 10-13 double talk, room B
% 13-15 second training burst | 15-18 far-end speech
seg   = [0 2; 2 7; 7 10; 10 13; 13 15; 15 18];                  % limits in s
sname = {'0-2 s    training burst 1 ', '2-7 s    far-end only     ', '7-10 s   double talk      ', ...
         '10-13 s  double talk, room B', '13-15 s  training burst 2 ', '15-18 s  far-end only     '};
Ntot = 18*fs;
n10  = 10*fs;

[ac, sc, ~, ~] = get_voices();               % far-end voice ac(t) and near-end voice sc(t), fine grid

% far-end ADC: the AGC is calibrated on the whole far-end voice
xAll = adc_model(ac, OSR, P.aa, Inf, 1);     % far-end voice sampled, no quantiser
clear ac;
Gf   = agc_gain(xAll, 0);
farA = quantise(xAll(60*fs+1  : 71*fs ), 14, Gf);     % 11 s of Researcher A  -> 2 s ... 13 s
farB = quantise(xAll(100*fs+1 : 103*fs), 14, Gf);     % 3 s  of Researcher A  -> 15 s ... 18 s
clear xAll;

rng(2);
xTrain1 = B0.x(:);                           % first burst: the baseline training noise (r.m.s. 0.25)
xTrain2 = 0.25 * randn(2*fs, 1);             % second burst
xDac    = [xTrain1; farA; xTrain2; farB];    % samples sent to the DAC (18 s)

% near-end speech: 6 s of Researcher B, in the room from 7 s to 13 s (fine grid)
scFull = zeros(OSR*Ntot, 1);
scFull(7*Fa+1 : 13*Fa) = sc(122*Fa+1 : 128*Fa);
clear sc;

% microphone signal: room A until 10 s, room B afterwards (instant change of an LTI room)
dA = run_chain(xDac, hcA, scFull, sigma_v, P);
dB = run_chain(xDac, hcB, scFull, sigma_v, P);
d  = dA(1:Ntot);                      % sound_system returns more samples than Ntot (room tail): keep Ntot
d(n10+1:Ntot) = dB(n10+1:Ntot);
clear dA dB;

% samples that the DAC really converts = reference of the canceller
[~, ~, xq] = dac_model(xDac, 1, [], P.BD, P.GD);

% near-end voice alone at the ADC output (no far-end signal, no noise)
s = run_chain(zeros(Ntot, 1), hcA, scFull, 0, P);
s = s(1:Ntot);

% true echo y[n] (no noise, no near-end voice)
y = filter(hA, 1, xq);
yB = filter(hB, 1, xq);
y(n10+1:end) = yB(n10+1:end);

% estimate from the first burst only; canceller output
hHatA = ls_channel(xq(1:2*fs), d(1:2*fs), N, 0);
yhat  = filter(hHatA, 1, xq);
e     = d - yhat;

t   = (0:Ntot-1)' / fs;
pw  = @(v, i) mean(v(i).^2);
idx = @(k) (seg(k,1)*fs+1) : (seg(k,2)*fs);

%% ================= Q38: signals, ERLE and echo attenuation =================
fprintf('Q38: ERLE = 10log10(Pd/Pe) and true echo attenuation Aecho = 10log10(Py/P(y-yhat))\n');
fprintf('  segment                        ERLE (dB)   Aecho (dB)\n');
for k = 1:6
    i = idx(k);
    fprintf('  %s   %8.1f   %8.1f\n', sname{k}, 10*log10(pw(d,i)/pw(e,i)), 10*log10(pw(y,i)/pw(y-yhat,i)));
end
fprintf('  (in the double-talk segments d and e contain the near-end voice, so ERLE is not an echo measure there)\n');

figure;
sig = {xq, d, e};  lab = {'x[n] (to the loudspeaker)', 'd[n] (microphone)', 'e[n] (canceller output)'};  col = {'b', [0 0.5 0], 'r'};
for k = 1:3
    subplot(3,1,k); hold on; grid on;
    plot(t, sig{k}, 'Color', col{k});            % 288000 points: plot is used (stem would be unreadable)
    for b = unique(seg(:)'), plot([b b], [-1 1], 'k:'); end
    ylim([-1 1]); xlim([0 18]);
    ylabel(lab{k});
    if k == 1, title('Q38: conversation (dotted lines: segment limits)'); end
end
xlabel('Time (s)');
saveas(gcf, fullfile(root, 'results', 'Q38_signals.png'));

Lf = fs/10;  nF = floor(Ntot/Lf);                              % frames of 100 ms
fl = @(v) 10*log10(mean(reshape(v(1:nF*Lf), Lf, nF).^2, 1)' + 1e-20);
tl = ((0:nF-1)' + 0.5) * 0.1;

figure; hold on; grid on;
plot(tl, fl(d), 'Color', [0 0.5 0], 'LineWidth', 1.2);
plot(tl, fl(e), 'r', 'LineWidth', 1.2);
plot(tl, fl(y - yhat), 'm--');
for b = unique(seg(:)'), plot([b b], ylim, 'k:'); end
xlabel('Time (s)'); ylabel('Level (dB), frames of 100 ms');
title('Q38: level of d[n], e[n] and of the residual echo y - yhat');
legend('d[n]', 'e[n]', 'residual echo', 'Location', 'best');
saveas(gcf, fullfile(root, 'results', 'Q38_levels.png'));

%% ================= Q39: double talk =================
i3 = idx(3);
Ps = pw(s, i3);  Pr = pw(y - yhat, i3);  Py = pw(y, i3);
dist = e - (y - yhat) - s;                    % what the canceller adds to the near-end voice
fprintf('\nQ39: double talk (7-10 s, room A)\n');
fprintf('  near-end voice / residual echo         = %6.1f dB\n', 10*log10(Ps/Pr));
fprintf('  near-end voice / echo without canceller = %6.1f dB\n', 10*log10(Ps/Py));
fprintf('  near-end voice / (e - s)                = %6.1f dB   (residual echo + microphone noise)\n', 10*log10(Ps/pw(dist+(y-yhat), i3)));
fprintf('  near-end voice / (e - s - residual echo)= %6.1f dB   (what remains is the noise v)\n', 10*log10(Ps/pw(dist, i3)));

lvS = fl(s);  lvY = fl(y);  lvR = fl(y - yhat);
figure; hold on; grid on;
m3 = tl >= 7 & tl < 10;
plot(tl(m3), lvS(m3), 'b',  'LineWidth', 1.3);
plot(tl(m3), lvY(m3), 'k--');
plot(tl(m3), lvR(m3), 'r',  'LineWidth', 1.3);
xlabel('Time (s)'); ylabel('Level (dB), frames of 100 ms');
title('Q39: near-end voice, echo and residual echo in double talk');
legend('near-end voice s[n]', 'echo y[n]', 'residual echo y - yhat', 'Location', 'best');
saveas(gcf, fullfile(root, 'results', 'Q39_double_talk.png'));

%% ================= Q40: room change and retraining =================
hB1 = hB(1:N);
Mold = 10*log10(norm(hB1 - hHatA)^2 / norm(hB1)^2);
fprintf('\nQ40: after the room change (old estimate, room B)\n');
fprintf('  misalignment of the old estimate against the new channel = %.1f dB\n', Mold);
fprintf('  segment                        ERLE (dB)   Aecho (dB)\n');
for k = 4:6
    i = idx(k);
    fprintf('  %s   %8.1f   %8.1f\n', sname{k}, 10*log10(pw(d,i)/pw(e,i)), 10*log10(pw(y,i)/pw(y-yhat,i)));
end

% retrain on the second burst (13-15 s). The burst follows loud speech, so the data matrix
% uses the real input history (N-1 samples before 13 s), not zeros.
n0   = 13*fs + 1;   n1 = 15*fs;
hHatB = ls_history(xq(n0-(N-1) : n1), d(n0-(N-1) : n1), N);
yhat2 = filter(hHatB, 1, xq);
e2    = d - yhat2;
Mnew  = 10*log10(norm(hB1 - hHatB)^2 / norm(hB1)^2);

fprintf('\nQ40: retrained on the second burst\n');
fprintf('  misalignment of the new estimate = %.1f dB\n', Mnew);
fprintf('  segment                        ERLE (dB)   Aecho (dB)\n');
for k = 5:6
    i = idx(k);
    fprintf('  %s   %8.1f   %8.1f\n', sname{k}, 10*log10(pw(d,i)/pw(e2,i)), 10*log10(pw(y,i)/pw(y-yhat2,i)));
end

lvD = fl(d);  lvE = fl(e);  lvE2 = fl(e2);
figure; hold on; grid on;
m4 = tl >= 10;
plot(tl(m4), lvD(m4),  'Color', [0 0.5 0], 'LineWidth', 1.2);
plot(tl(m4), lvE(m4),  'r', 'LineWidth', 1.2);
plot(tl(m4), lvE2(m4), 'b', 'LineWidth', 1.2);
plot([13 13], ylim, 'k:');  plot([15 15], ylim, 'k:');
xlabel('Time (s)'); ylabel('Level (dB), frames of 100 ms');
title('Q40: d[n], e[n] with the old estimate and e[n] after retraining on the second burst');
legend('d[n]', 'e[n], old estimate', 'e[n], retrained', 'Location', 'best');
saveas(gcf, fullfile(root, 'results', 'Q40_retrain.png'));

%% ================= audio and data for the next questions =================
pk = 0.9 / max(abs([xDac; d; e]));          % the same factor for the three files
audiowrite(fullfile(root, 'results', 'Phase5_far_end.wav'),    xDac*pk, fs);
audiowrite(fullfile(root, 'results', 'Phase5_microphone.wav'), d*pk,    fs);
audiowrite(fullfile(root, 'results', 'Phase5_canceller.wav'),  e*pk,    fs);
save(fullfile(root, 'results', 'phase5_conversation.mat'), ...
     'xq', 'd', 'e', 'e2', 'y', 'yhat', 'yhat2', 'hA', 'hB', 'hHatA', 'hHatB', 's', 'seg', 'fs', 'N');



%% ================= Q41: ERLE vs model length N (T60 = 300 ms) =================
% This experiment uses a separately generated room and ideal converters.
fs41 = 16000;  Fa41 = 192000;  OSR41 = Fa41/fs41;  fp41 = 7200;
[sos41, ~] = design_lowpass('ellip', fp41, fs41-fp41, Fa41);
P41.OSR = OSR41;  P41.rec = sos41;  P41.aa = sos41;
P41.BD = Inf;  P41.BA = Inf;  P41.GD = 1;  P41.GA = 1;

% Generate the room impulse response.
rng(7);
dist41 = 0.5;  T60 = 0.30;  Tmax = 0.40;  K = 5000;
c = 343;  t0 = dist41/c;
tau = t0 + [0 2.4 4.4 7.0]*1e-3;
a = [1 0.55 -0.40 0.32];
tl_room = t0 + 0.010 + (Tmax - t0 - 0.010)*rand(1, K);
al = 0.18*randn(1, K).*exp(-(tl_room - t0)/(T60/(3*log(10))));
tau = [tau tl_room];  a = [a al];
hc41 = accumarray(round(tau(:)*Fa41)+1, a(:));

% Obtain the long true channel.
Nh = 8192;
dh = sound_system([1; zeros(Nh-1,1)], hc41, [], 0, P41);
h_true = dh(1:Nh);

% Training and independent test signals.
M41 = round(1.5*fs41);
rng(1);
x41 = randn(M41,1);
x41 = 0.25*x41/sqrt(mean(x41.^2));
rng(2);
xt41 = randn(32000,1);
xt41 = 0.25*xt41/sqrt(mean(xt41.^2));

d41 = sound_system(x41, hc41, [], 0, P41);
d41 = d41(1:M41);
dt41 = sound_system(xt41, hc41, [], 0, P41);
dt41 = dt41(1:length(xt41));
erle41 = @(dd, xx, hh) 10*log10(sum(dd.^2)/sum((dd-filter(hh,1,xx)).^2));

% Compare measured ERLE, truncated true-channel ERLE, and theoretical estimates.
Ns41 = [128 256 512 1024 2048];
res41 = zeros(numel(Ns41), 4);
fprintf('\nQ41: ERLE versus model length (T60 = 300 ms)\n');
fprintf('    N   memory(ms)  measured  truncated-true-h  60N/(fs*T60)  formula-estimation\n');
for i = 1:numel(Ns41)
    N41 = Ns41(i);
    hh = ls_channel(x41, d41, N41, 0);
    e_meas = erle41(dt41, xt41, hh);
    e_trunc = erle41(dt41, xt41, h_true(1:N41));
    e_form = 60*N41/(fs41*T60);
    e_th = e_form - 10*log10(1 + N41/(M41-N41-1));
    res41(i,:) = [e_meas, e_trunc, e_form, e_th];
    fprintf('%5d   %9.0f   %8.1f   %15.1f   %12.1f   %17.1f\n', ...
        N41, N41/fs41*1000, res41(i,1), res41(i,2), res41(i,3), res41(i,4));
end

figure; hold on; grid on;
plot(Ns41, res41(:,1), 'ro-', 'LineWidth', 1.5);
plot(Ns41, res41(:,2), 'bs--', 'LineWidth', 1.2);
plot(Ns41, res41(:,4), 'k:', 'LineWidth', 1.5);
set(gca, 'XScale', 'log', 'XTick', Ns41);
xlabel('Model length N (taps)');
ylabel('ERLE on new white noise (dB)');
title('Q41: ERLE vs model length, T_{60} = 300 ms');
legend('measured (LS estimate)', 'truncated true h', 'formula', 'Location', 'northwest');
print(fullfile(root, 'results', 'Q41_erle_vs_N.png'), '-dpng', '-r200');

%% ================= Q42: ERLE vs ADC resolution =================
% This experiment reuses the room-A calibration methodology from Q35.
fs42 = 16000;  Fa42 = 192000;  OSR42 = Fa42/fs42;  fp42 = 7200;
N42 = 1024;  M42 = 32000;

[sos42, ~] = design_lowpass('ellip', fp42, fs42-fp42, Fa42);
P42.OSR = OSR42;  P42.rec = sos42;  P42.aa = sos42;
P42.BD = Inf;  P42.BA = Inf;  P42.GD = 1;  P42.GA = 1;

R42 = load(fullfile(root, 'data', 'room_A.txt'));
tau42 = R42(:,1);  a42 = R42(:,2);
hcA42 = accumarray(round(tau42*Fa42)+1, a42);

rng(1);
w42 = randn(M42,1);
w42 = 0.25*w42/sqrt(mean(w42.^2));
sk42 = 1001:M42;
d042 = sound_system(w42, hcA42, [], 0, P42);
d042 = d042(1:M42);
k42 = 10^(-6/20)*sqrt(mean(w42(sk42).^2)/mean(d042(sk42).^2));
hcs42 = k42*hcA42;
d142 = sound_system(w42, hcs42, [], 0, P42);
d142 = d142(1:M42);
GD42 = agc_gain(w42, 0);
GA42 = agc_gain(d142, 0);
Py42 = mean(d142(sk42).^2);

rng(3);
vt42 = sound_system(zeros(20000,1), hcs42, [], 1, P42);
Pv142 = mean(vt42(2000:end).^2);
sigma_v42 = sqrt(Py42/1000/Pv142);
fprintf('\nQ42 calibration: k = %.4f, GD = %.4f, GA = %.4f, sigma_v = %.5f\n', ...
    k42, GD42, GA42, sigma_v42);

% Use the same training and test signals for every ADC resolution.
rng(12);
x42 = randn(M42,1);
x42 = 0.25*x42/sqrt(mean(x42.^2));
rng(99);
xt42 = randn(M42,1);
xt42 = 0.25*xt42/sqrt(mean(xt42.^2));
erle42 = @(dd, xx, hh) 10*log10(sum(dd.^2)/sum((dd-filter(hh,1,xx)).^2));

Bs42 = 4:16;
sig42 = [sigma_v42, 0];
res42 = zeros(numel(Bs42), 2);
prd42 = zeros(numel(Bs42), 2);

for j = 1:2
    Pv42 = sig42(j)^2*Pv142;
    for i = 1:numel(Bs42)
        B42 = Bs42(i);
        Ptemp = P42;
        Ptemp.GD = GD42;  Ptemp.GA = GA42;
        Ptemp.BD = 14;  Ptemp.BA = B42;

        rng(21);
        d42 = sound_system(x42, hcs42, [], sig42(j), Ptemp);
        d42 = d42(1:M42);
        rng(22);
        dt42 = sound_system(xt42, hcs42, [], sig42(j), Ptemp);
        dt42 = dt42(1:M42);

        hh42 = ls_channel(x42, d42, N42, 0);
        res42(i,j) = erle42(dt42, xt42, hh42);
        Pq42 = ((2/2^B42)/GA42)^2/12;
        prd42(i,j) = 10*log10((Py42+Pv42+Pq42)/ ...
            ((Pv42+Pq42)*(1+N42/(M42-N42-1))));
    end
end

fprintf('\nQ42: ERLE versus ADC resolution\n');
fprintf(' BA  measured(with noise)  predicted   measured(no noise)  predicted\n');
for i = 1:numel(Bs42)
    fprintf('%3d  %18.1f  %10.1f  %18.1f  %9.1f\n', ...
        Bs42(i), res42(i,1), prd42(i,1), res42(i,2), prd42(i,2));
end

figure; hold on; grid on;
plot(Bs42, res42(:,1), 'ro-', 'LineWidth', 1.5);
plot(Bs42, prd42(:,1), 'r:', 'LineWidth', 1.2);
plot(Bs42, res42(:,2), 'bs-', 'LineWidth', 1.5);
plot(Bs42, prd42(:,2), 'b:', 'LineWidth', 1.2);
yl = ylim;
plot([14 14], yl, 'k--');
xlabel('ADC resolution B_A (bits)');
ylabel('ERLE on new white noise (dB)');
title('Q42: ERLE vs ADC resolution');
legend('measured, ENR = 30 dB', 'predicted', ...
    'measured, no mic noise', 'predicted', ...
    'B_A = 14 (baseline)', 'Location', 'northwest');
print(fullfile(root, 'results', 'Q42_erle_vs_BA.png'), '-dpng', '-r200');


%% ================= local functions =================
function h = measure_h(Nh, hc, P)
% channel from a digital unit impulse (no noise, no near-end voice)
    d = sound_system([1; zeros(Nh-1, 1)], hc, [], 0, P);
    h = d(1:Nh);
end

function xq = quantise(x, B, G)
% gainless quantiser of the project: G x rounded, clipped, divided by G
    q  = 2 / 2^B;
    xq = min(max(round(G*x/q)*q, -1), 1 - q) / G;
end

function d = run_chain(x, hc, sc, sigma_v, P)
% sound_system; if the length of sc does not fit, sc is padded to the length of the microphone signal
    try
        d = sound_system(x, hc, sc, sigma_v, P);
    catch
        sc = [sc; zeros(P.OSR*length(x) + length(hc) - 1 - length(sc), 1)];
        d  = sound_system(x, hc, sc, sigma_v, P);
    end
end

function h = ls_history(x, d, N)
% least squares with the real input history: x and d start N-1 samples before the burst
    X = toeplitz(x(N:end), x(N:-1:1));          % rows [x[n] x[n-1] ... x[n-N+1]], all inside the data
    h = X \ d(N:end);
end
