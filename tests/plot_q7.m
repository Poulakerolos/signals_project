% plot_q7.m  -  graphs that show what agc_gain, dac_model and adc_model do
% Put this file in the same folder as agc_gain.m, dac_model.m and adc_model.m
clear; close all; clc;
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'functions'));

sos = [0.5 0.5 0 1 0 0];                               % two-point average filter

%% ================= Figure 1: the DAC =================
x   = [1; -0.5; 0.25];                                 % samples at fs
OSR = 3;
[xc, xs, xq] = dac_model(x, OSR, sos, Inf, 1);

m = 1:length(xs);                                      % fine-grid index
figure;
plot(m, xs, 'b-o', 'LineWidth', 1.5); hold on;         % zero-order hold (staircase)
plot(m, xc, 'g-s', 'LineWidth', 1.5);                  % after the reconstruction filter
stem(1:OSR:length(xs), xq, 'r', 'LineWidth', 2);       % the samples x[n]
grid on;
xlabel('Fine-grid index'); ylabel('Amplitude');
title('DAC: samples (red), hold staircase (blue), after filter (green)');
legend('hold output x_s', 'filter output x_c', 'samples x_q');

%% ================= Figure 2: the ADC =================
mc  = [0.30 0.71 -0.42 0.95 -1.30 0.06 0.90 1.20]';    % fine-grid signal
OSR = 2;

y  = sosfilt(sos, mc);                                 % after the anti-aliasing filter
d  = adc_model(mc, OSR, sos, Inf, 1);                  % sampled, no quantiser
dq = adc_model(mc, OSR, sos, 4, 1);                    % sampled and quantised (4 bits)
idx = 1:OSR:length(mc);                                % positions of the samples

figure;
plot(1:length(mc), mc, 'b-o', 'LineWidth', 1.5); hold on;
plot(1:length(y), y, 'g-s', 'LineWidth', 1.5);
stem(idx, d, 'r', 'LineWidth', 2);
plot(idx, dq, 'ks', 'MarkerSize', 10, 'LineWidth', 1.5);
grid on;
xlabel('Fine-grid index'); ylabel('Amplitude');
title('ADC: input (blue), filtered (green), samples (red), quantised 4 bits (black)');
legend('input m_c', 'after filter', 'samples d (no quantiser)', 'samples d (4 bits)');

%% ================= Figure 3: the gainless quantiser =================
v = linspace(-1.3, 1.3, 2000)';                        % a slow ramp as input
B = 3;

figure;
Gs = [1 2];
for i = 1:2
    [~, ~, vq] = dac_model(v, 1, [], B, Gs(i));        % quantiser only
    subplot(1,2,i);
    plot(v, v, 'k--'); hold on;                        % ideal: output = input
    plot(v, vq, 'b', 'LineWidth', 1.5);
    grid on; axis([-1.3 1.3 -1.3 1.3]);
    xlabel('Input'); ylabel('Output');
    title(sprintf('3 bits, G = %d', Gs(i)));
    legend('ideal', 'quantiser output', 'Location', 'northwest');
end

%% ================= Figure 4: the AGC gain =================
w = [0.1 -0.5 0.2 0.4 -0.3 0.05 0.25 -0.15 0.35 0.45]';
ps = [0.1 0.3 0];
cols = {'r', 'g', 'm'};

figure;
bar(sort(abs(w)), 'FaceColor', [0.8 0.8 0.8]); hold on;
for i = 1:3
    G = agc_gain(w, ps(i));
    a = 1 / G;
    plot([0 11], [a a], cols{i}, 'LineWidth', 2);
    text(0.6, a + 0.015, sprintf('p = %.1f:  a = %.2f,  G = %.4f', ps(i), a, G), 'Color', cols{i});
end
grid on;
xlabel('Position after sorting'); ylabel('|w|');
title('agc_gain: a is the value that the line crosses; G = 1/a');
ylim([0 0.6]);
