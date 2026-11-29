
clear;
clc;
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'functions'));
close all;

[A, fsA] = audioread(data_file('ResearcherA.wav'));
[B, fsB] = audioread(data_file('ResearcherB.wav'));

A = A(:,1);
B = B(:,1);

assert(fsA == fsB, 'Sampling frequencies are different!');

fr = fsA;
Fa = 192000;
L = Fa/fr;

assert(L == floor(L), 'L must be an integer!');

fprintf('fr = %d Hz, Fa = %d Hz, L = %d\n', fr, Fa, L);
fprintf('A samples = %d, B samples = %d\n', length(A), length(B));
fprintf('Duration = %.3f s\n', length(A)/fr);

t0 = 173.075;
n0 = round(t0*fr) + 1;
N20 = round(0.020*fr);

seg = n0:n0+N20-1;

M = 32;
Bseg = B(n0-M:n0+N20-1+M);

Blin = my_up(Bseg, L);
Bsinc = sinc_interp(Bseg, L);

p0 = M*L + 1;

fprintf('\nB samples comparison:\n');
fprintf(' k  | type     | linear     | sinc\n');
fprintf('----+----------+------------+------------\n');

for k = 0:12
    p = p0+k;

    if mod(k,L) == 0
        tag = 'original';
    else
        tag = 'new';
    end

    fprintf('%2d  | %-8s | %10.6f | %10.6f\n', ...
        k, tag, Blin(p), Bsinc(p));
end

fprintf('\nOriginal B samples:\n');
disp(B(n0:n0+3)');

x = sin(2*pi*10000*(0:99)'/fr);

yl = my_up(x,L);
ys = sinc_interp(x,L);

t = (0:length(yl)-1)'/Fa;
yt = sin(2*pi*10000*t);

el = abs(yl-yt);
es = abs(ys - yt(1:length(ys)));

q0 = 201;

fprintf('\nError comparison:\n');
fprintf(' k | true      | linear    | sinc      | err_lin   | err_sinc\n');
fprintf('---+-----------+-----------+-----------+-----------+-----------\n');

for k = 0:12
    q = q0+k;

    fprintf('%2d | %9.6f | %9.6f | %9.6f | %9.6f | %9.6f\n', ...
        k, yt(q), yl(q), ys(q), el(q), es(q));
end

ii = 80:length(yl)-80;

fprintf('\nMaximum linear error = %.6f\n', max(el(ii)));
fprintf('Maximum sinc error = %.6f\n', max(es(ii)));
%peaks


chunk = 10*fr;           
M     = 32;               
N     = length(A);

peakA = 0;
peakB = 0;

for s = 1:chunk:N
    e = min(N, s+chunk-1);
    a = max(1, s-M);                 
    b = min(N, e+M);                 

    upA = my_up(A(a:b), L);          
    upB = my_up(B(a:b), L);

    i1 = (s-a)*L + 1;                 
    i2 = (e-a+1)*L;

    peakA = max(peakA, max(abs(upA(i1:i2))));
    peakB = max(peakB, max(abs(upB(i1:i2))));
end

kA = 0.9 / peakA;
kB = 0.2 / peakB;

fprintf('A: peak samples = %.4f, peak upsampled = %.4f, kA = %.4f\n', max(abs(A)), peakA, kA);
fprintf('B: peak samples = %.4f, peak upsampled = %.4f, kB = %.4f\n', max(abs(B)), peakB, kB);



M    = 32;
Bseg = B(n0-M : n0+N20-1+M);
Bup  = my_up(Bseg, L);


s_fine = kB * Bup(M*L+1 : M*L+N20*L);
t_fine = (0:N20*L-1)' / Fa * 1e3;


s_rec = kB * B(seg);
t_rec = (0:N20-1)' / fr * 1e3;


figure;

subplot(2,1,1);
plot(t_fine, s_fine, 'b'); hold on;
stem(t_rec, s_rec, 'r', 'filled', 'MarkerSize', 3);
xlabel('t - t0 (ms)'); ylabel('Amplitude'); grid on;
legend('s_c(t) fine grid', 'recorded samples');
title('B: 20 ms starting at t = 173.075 s');

subplot(2,1,2);
kf = 1 : Fa/1000;
kr = 1 : fr/1000;
plot(t_fine(kf), s_fine(kf), 'b'); hold on;
stem(t_rec(kr), s_rec(kr), 'r', 'filled', 'MarkerSize', 4);
xlabel('t - t0 (ms)'); ylabel('Amplitude'); grid on;
title('First 1 ms');

on_curve = s_fine(1:L:end);
fprintf('Max deviation = %.2e\n', max(abs(on_curve - s_rec)));
%% النقطة 2: الطيف

% 1) مقطع ثانية واحدة من B
N = fr;
M = 32;                              
b_rec = kB * B(n0 : n0+N-1);             
Bup    = my_up(B(n0-M : n0+N-1+M), L);
s_fine = kB * Bup(M*L+1 : M*L+N*L);

w_rec  = 0.5*(1 - cos(2*pi*(0:N-1)'/(N-1)));
w_fine = 0.5*(1 - cos(2*pi*(0:N*L-1)'/(N*L-1)));


X_rec  = abs(fft(b_rec  .* w_rec )) / fr;
X_fine = abs(fft(s_fine .* w_fine)) / Fa;


X_rec_tiled = repmat(X_rec, L, 1);


f = (0:N*L-1)' * Fa / (N*L);
h = N*L/2;                               

figure;
plot(f(1:h)/1e3, 20*log10(X_rec_tiled(1:h) + eps), 'r'); hold on;
plot(f(1:h)/1e3, 20*log10(X_fine(1:h)      + eps), 'b');
plot([fr/2e3 fr/2e3], [-200 0], 'k--');   % خط عند fr/2 = 24 kHz
xlabel('f (kHz)'); ylabel('Magnitude (dB)'); grid on;
ylim([-160 -20]);
legend('recorded B (x kB)', 's_c(t)', 'fr/2');
title('Spectra of B: recorded vs s_c(t)');


low  = f(1:h) <  fr/2;
high = f(1:h) >= fr/2;
fprintf('Below fr/2: max |difference| = %.2e\n', max(abs(X_rec_tiled(low) - X_fine(low))));
fprintf('Above fr/2: max recorded = %.2e,  max s_c = %.2e\n', ...
        max(X_rec_tiled(high)), max(X_fine(high)));
       


E_fine = sum(s_fine.^2) / Fa;
E_rec  = sum(b_rec.^2)  / fr;       

fprintf('E fine grid = %.10f\n', E_fine);
fprintf('E recorded  = %.10f\n', E_rec);
fprintf('Relative difference = %.2e\n', abs(E_fine - E_rec)/E_rec);

w = 0.5*(1 - cos(2*pi*(0:N*L-1)'/(N*L-1)));   
S = fft(s_fine .* w);
P = abs(S).^2;                               

f = (0:N*L-1)' * Fa / (N*L);
f(f > Fa/2) = f(f > Fa/2) - Fa;                

frac = sum(P(abs(f) > fr/2)) / sum(P);
fprintf('Energy above fr/2 = %.2e  (%.1f dB)\n', frac, 10*log10(frac));
