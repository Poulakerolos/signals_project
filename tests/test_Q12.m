clear; clc; close all;
pkg load signal;          % Octave: لـ ellip و zp2sos و sosfilt

%% 1) قراءة الصوتين ورفعهم وتحجيمهم
[A, fs_orig] = audioread('ResearcherA.wav');
[B, ~]       = audioread('ResearcherB.wav');
A = A(:);  B = B(:);

Fa    = 192000;
L     = Fa / fs_orig;
chunk = 48000;
M     = 256;

ac = zeros(length(A) * L, 1);
for s = 1 : chunk : length(A)
    e  = min(length(A), s + chunk - 1);
    a  = max(1, s - M);
    b  = min(length(A), e + M);
    up = my_up(A(a:b), L);
    ac((s-1)*L + 1 : e*L) = up((s-a)*L + 1 : (e-a+1)*L);
end
ac = (0.9 / max(abs(ac))) * ac;

sc = zeros(length(B) * L, 1);
for s = 1 : chunk : length(B)
    e  = min(length(B), s + chunk - 1);
    a  = max(1, s - M);
    b  = min(length(B), e + M);
    up = my_up(B(a:b), L);
    sc((s-1)*L + 1 : e*L) = up((s-a)*L + 1 : (e-a+1)*L);
end
sc = (0.2 / max(abs(sc))) * sc;

%% 2) التركيبات التلاتة + أرقام Q10 (من غير فلتر)
fp_Q9   = 7200;                       % fp واحد للصوتين (الأكبر من Q9)

fs_list = [8000,  16000,  24000];
fp_list = [3400,  fp_Q9,  fp_Q9];
labels  = {'fs =  8 kHz, fp = 3.4 kHz (tel)', ...
           'fs = 16 kHz, fp = Q9 band', ...
           'fs = 24 kHz, fp = Q9 band'};

q10_asr_A = [-11.20, -31.30, -68.22];
q10_asr_B = [-14.69, -43.92, -64.80];

%% 3) الفلتر الإليبتيك + الـ ASR
fprintf('\n--- Q12: ASR with elliptic anti-aliasing filter vs Q10 ---\n');
sosC = cell(1, 3);

for c = 1:3
    fs  = fs_list(c);
    fp  = fp_list(c);
    fst = fs - fp;                                  % حافة الـ stopband = fs - fp

    [sosC{c}, n] = design_lowpass('ellip', fp, fst, Fa);

    ac_filt = sosfilt(sosC{c}, ac);                 % الفلتر قبل الـ sampler
    asr_A   = compute_asr_db(ac_filt, Fa, fs);
    clear ac_filt;

    sc_filt = sosfilt(sosC{c}, sc);
    asr_B   = compute_asr_db(sc_filt, Fa, fs);
    clear sc_filt;

    fprintf('%s | fp = %d, fst = %d, order n = %d, sections = %d\n', ...
            labels{c}, fp, fst, n, size(sosC{c}, 1));
    fprintf('   A: Q10 = %7.2f dB -> Q12 = %7.2f dB (diff = %+7.2f dB)\n', ...
            q10_asr_A(c), asr_A, asr_A - q10_asr_A(c));
    fprintf('   B: Q10 = %7.2f dB -> Q12 = %7.2f dB (diff = %+7.2f dB)\n', ...
            q10_asr_B(c), asr_B, asr_B - q10_asr_B(c));
end

%% 4) السمع: مقطع B (122 -> 137 ث)
i1  = round(122 * Fa) + 1;
i2  = round(137 * Fa);
Bex = sc(i1:i2);

% الشبكة الدقيقة منزّلة لـ fr (من غير فلتر لأن sc أصلاً محدود النطاق)
Bfine = adc_model(Bex, Fa / fs_orig, [], Inf, 1);
audiowrite('B_fine_48k.wav', Bfine / max(abs(Bfine)), fs_orig);

files = {'B_8k_tel.wav', 'B_16k_Q9.wav', 'B_24k_Q9.wav'};
for c = 1:3
    d = adc_model(Bex, Fa / fs_list(c), sosC{c}, Inf, 1);   % فلتر + sampler
    audiowrite(files{c}, d / max(abs(d)), fs_list(c));
end

fprintf('\nSaved: B_fine_48k.wav, B_8k_tel.wav, B_16k_Q9.wav, B_24k_Q9.wav\n');
