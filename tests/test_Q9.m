clear; clc; close all;

%% ==================== Setup: Upsample & Scale ac(t), sc(t) ====================
[A, fr] = audioread('ResearcherA.wav');
[B, ~]  = audioread('ResearcherB.wav');
A = A(:, 1);
B = B(:, 1);

Fa    = 192000;
L     = Fa / fr;          % L = 4
M     = 32;               % guard margin around chunk edges
chunk = 10 * fr;          % 10-second chunks

% Upsample A -> ac(t), peak 0.9
ac = zeros(length(A) * L, 1);
for s = 1 : chunk : length(A)
    e  = min(length(A), s + chunk - 1);
    a  = max(1, s - M);
    b  = min(length(A), e + M);
    up = my_up(A(a:b), L);
    ac((s-1)*L + 1 : e*L) = up((s-a)*L + 1 : (e-a+1)*L);
end
ac = (0.9 / max(abs(ac))) * ac;

% Upsample B -> sc(t), peak 0.2
sc = zeros(length(B) * L, 1);
for s = 1 : chunk : length(B)
    e  = min(length(B), s + chunk - 1);
    a  = max(1, s - M);
    b  = min(length(B), e + M);
    up = my_up(B(a:b), L);
    sc((s-1)*L + 1 : e*L) = up((s-a)*L + 1 : (e-a+1)*L);
end
sc = (0.2 / max(abs(sc))) * sc;

%% ==================== Q9: fp ====================
[fp_A, frac_A] = find_fp_99(ac, Fa);
[fp_B, frac_B] = find_fp_99(sc, Fa);

% fp must keep >= 99% of EACH voice, so take the larger one
fp = max(fp_A, fp_B);

fprintf('--- Q9: bandwidth fp ---\n');
fprintf('Researcher A: fp_A = %g Hz, energy kept = %.4f %%\n', fp_A, frac_A*100);
fprintf('Researcher B: fp_B = %g Hz, energy kept = %.4f %%\n', fp_B, frac_B*100);
fprintf('fp = max(fp_A, fp_B) = %g Hz\n', fp);

%% ==================== 15 s excerpt of B: 122 s to 137 s ====================
idx_start = round(122 * Fa) + 1;
idx_end   = round(137 * Fa);
B_orig    = sc(idx_start : idx_end);

%% ==================== Ideal low-pass at 3.4 kHz, 5 kHz, fp ====================
cuts = [3400 5000 fp];
Bf   = cell(1, 3);

fprintf('\n--- Energy removed from the excerpt ---\n');
for k = 1:3
    Bf{k} = brickwall_lp(B_orig, Fa, cuts(k));
    lost  = 100 * (1 - sum(Bf{k}.^2) / sum(B_orig.^2));
    fprintf('Cutoff %g Hz: energy removed = %.2f %%\n', cuts(k), lost);
end

%% ==================== Down to fr = 48 kHz for listening ====================
B_orig_48k = adc_model(B_orig, Fa/fr, [], Inf, 1);
Bf_48k     = cell(1, 3);
for k = 1:3
    Bf_48k{k} = adc_model(Bf{k}, Fa/fr, [], Inf, 1);
end

%% ==================== Listen (15 s each) ====================
disp('Playing: original');
sound(B_orig_48k, fr);  pause(16);
for k = 1:3
    fprintf('Playing: low-pass at %g Hz\n', cuts(k));
    sound(Bf_48k{k}, fr);  pause(16);
end

save('q9_workspace.mat', 'ac', 'sc', 'Fa', 'fp');
