clear; clc; close all;

%% 1) قراءة الصوتين ورفعهم لـ 192 kHz وتحجيمهم
[A, fr] = audioread('ResearcherA.wav');
[B, ~]  = audioread('ResearcherB.wav');
A = A(:, 1);
B = B(:, 1);

Fa    = 192000;
L     = Fa / fr;          % L = 4
M     = 32;               % هامش الحواف
chunk = 10 * fr;          % أجزاء 10 ثواني

% A -> ac(t), peak 0.9
ac = zeros(length(A) * L, 1);
for s = 1 : chunk : length(A)
    e  = min(length(A), s + chunk - 1);
    a  = max(1, s - M);
    b  = min(length(A), e + M);
    up = my_up(A(a:b), L);
    ac((s-1)*L + 1 : e*L) = up((s-a)*L + 1 : (e-a+1)*L);
end
ac = (0.9 / max(abs(ac))) * ac;

% B -> sc(t), peak 0.2
sc = zeros(length(B) * L, 1);
for s = 1 : chunk : length(B)
    e  = min(length(B), s + chunk - 1);
    a  = max(1, s - M);
    b  = min(length(B), e + M);
    up = my_up(B(a:b), L);
    sc((s-1)*L + 1 : e*L) = up((s-a)*L + 1 : (e-a+1)*L);
end
sc = (0.2 / max(abs(sc))) * sc;

%% 2) ASR من غير فلتر anti-aliasing
fs_list  = [8000, 12000, 16000, 24000];
asr_A_db = zeros(size(fs_list));
asr_B_db = zeros(size(fs_list));

for k = 1:length(fs_list)
    asr_A_db(k) = compute_asr_db(ac, Fa, fs_list(k));
    asr_B_db(k) = compute_asr_db(sc, Fa, fs_list(k));
end

fprintf('\n--- Q10: ASR without Anti-Aliasing Filter ---\n');
for k = 1:length(fs_list)
    fprintf('fs = %5d Hz (Nyquist = %5.1f kHz) | ASR_A = %7.2f dB | ASR_B = %7.2f dB\n', ...
        fs_list(k), fs_list(k)/2000, asr_A_db(k), asr_B_db(k));
end

%% 3) مقارنة الطاقة لـ s_c عند fs = 8 kHz
fs_8k  = 8000;
sc_8k  = adc_model(sc, Fa/fs_8k, [], Inf, 1);    % عينات 8 kHz من غير فلتر

E_sc_cont  = sum(abs(sc).^2)    / Fa;            % من الشبكة الدقيقة
E_sc_8k    = sum(abs(sc_8k).^2) / fs_8k;         % من عينات 8 kHz
rel_diff_E = abs(E_sc_8k - E_sc_cont) / E_sc_cont * 100;

fprintf('\n--- Q10: Energy Comparison for sc (fs = 8 kHz) ---\n');
fprintf('E_sc_cont (Fa = 192 kHz) = %.6e\n', E_sc_cont);
fprintf('E_sc_8k   (fs =   8 kHz) = %.6e\n', E_sc_8k);
fprintf('Relative difference      = %.4f %%\n', rel_diff_E);

%% 4) السمع: مقطع B (122 -> 137 ث) بعد عينات 8 kHz من غير فلتر
i1 = round(122*Fa) + 1;
i2 = round(137*Fa);
B8 = adc_model(sc(i1:i2), Fa/fs_8k, [], Inf, 1);

disp('Playing: B sampled at 8 kHz, NO anti-aliasing filter');
sound(B8 / max(abs(B8)), fs_8k);                 % نقسم على الـ peak عشان ما يحصلش clipping
