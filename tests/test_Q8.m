
clear;
clc;
close all;

%% 1. Parameters

Fa = 192000;
fs = 8000;

T = 0.5;

f0 = [1 3 5 7 9] * 1000;

OSR = Fa/fs;

t = 0:1/Fa:T-1/Fa;

xFine = zeros(length(f0), length(t));

for k = 1:length(f0)

    xFine(k,:) = 0.5*cos(2*pi*f0(k)*t);

end

%% 2. Sampling

sample_indices = 1:OSR:length(t);

t_sample = t(sample_indices);

xSample = xFine(:,sample_indices);


%% 3. Plot first 2 ms

Nplot = round(2e-3 * Fa);

figure;

for k = 1:length(f0)

    subplot(5,1,k);

    plot(t(1:Nplot)*1000, xFine(k,1:Nplot), 'b');
    hold on;

    idx = t_sample <= 2e-3;

    stem(t_sample(idx)*1000, xSample(k,idx), 'r', 'filled');

    title(['f0 = ', num2str(f0(k)/1000), ' kHz']);

    xlabel('Time (ms)');
    ylabel('Amplitude');

    grid on;

end


%% 4. Compare sampled signals

disp('Compare 1 kHz, 7 kHz and 9 kHz:');

disp(max(abs(xSample(1,:) - xSample(4,:))));
disp(max(abs(xSample(1,:) - xSample(5,:))));

disp('Compare 3 kHz and 5 kHz:');

disp(max(abs(xSample(2,:) - xSample(3,:))));

%% 5. Listen to sampled signals

for k = 1:length(f0)

    disp(['Playing ', num2str(f0(k)/1000), ' kHz']);

    sound(xSample(k,:), fs);

    pause(0.6);

end


%% 6. Check dimensions and values

disp(['Fine grid points: ', num2str(length(t))]);

disp(['Samples per signal: ', num2str(size(xSample,2))]);

disp(['OSR: ', num2str(OSR)]);

disp('Alias frequencies (kHz):');

alias_freq = abs(mod(f0,fs));

alias_freq = min(alias_freq, fs-alias_freq);

disp(alias_freq/1000);
phi = pi/3;
n   = (0:fs*T-1)';

y1 = 0.5*cos(2*pi*1000*n/fs + phi);
y7 = 0.5*cos(2*pi*7000*n/fs + phi);
y9 = 0.5*cos(2*pi*9000*n/fs + phi);

fprintf('Phase pi/3:  1 vs 9 kHz: max diff = %.2e\n', max(abs(y1 - y9)));
fprintf('Phase pi/3:  1 vs 7 kHz: max diff = %.2e\n', max(abs(y1 - y7)));

%% 8. الدورية
for f = [1000 1100]
    Nper = fs / gcd(f, fs);                % عدد العينات في الدورة
    fprintf('f0 = %d Hz: period = %d samples = %.1f ms\n', f, Nper, Nper/fs*1e3);
end
