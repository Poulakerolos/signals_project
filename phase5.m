% phase5_q38_q40.m  -  Phase 5, Q38 to Q40 (echo cancellation in a conversation)
% Needs: results/phase3_channel.mat (Q24-Q25), results/phase4_baseline.mat (Q31-Q32),
%        data/room_B.txt, and your functions: get_voices, sound_system, dac_model, adc_model,
%        agc_gain, ls_channel.
clear; close all; clc;
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'functions'));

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