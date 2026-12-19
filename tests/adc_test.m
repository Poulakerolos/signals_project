clear;
clc;
close all;

sos = [0.5 0.5 0 1 0 0];

% Create a longer signal
n = 0:39;

mc = sin(2*pi*0.08*n)' + 0.5*sin(2*pi*0.2*n)';

OSR = 4;

% Apply the anti-aliasing filter
y = sosfilt(sos, mc);

% ADC without quantisation
d = adc_model(mc, OSR, sos, Inf, 1);

% Sampling positions
idx = 1:OSR:length(mc);

%% Display results

figure;

subplot(3,1,1);
stem(n, mc, 'filled');
title('Original Signal');
xlabel('Sample index');
ylabel('Amplitude');
grid on;

subplot(3,1,2);
plot(n, mc, 'b--');
hold on;
plot(n, y, 'r-o', 'LineWidth', 1.5);
title('Original Signal vs Filtered Signal');
xlabel('Sample index');
ylabel('Amplitude');
legend('Original', 'Filtered');
grid on;

subplot(3,1,3);
plot(n, y, 'b-', 'LineWidth', 1.2);
hold on;
stem(n(idx), d, 'r', 'filled', 'LineWidth', 1.5);
title('ADC Output: Filtered Signal and Sampled Values');
xlabel('Sample index');
ylabel('Amplitude');
legend('Filtered signal', 'ADC samples');
grid on;

%% Display numerical values

disp('Original signal:');
disp(mc');

disp('Filtered signal:');
disp(y');

disp('ADC output:');
disp(d');