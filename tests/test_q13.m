
%% Q13: DAC Spectral Images and Sinc Droop

clear;
close all;
clc;

%% 1. Read the fine-grid signals

[ac, sc, fr, Fa] = get_voices();

fs = 16000;
OSR = Fa / fs;

fprintf('Original sampling rate: %d Hz\n', fr);
fprintf('Fine-grid sampling rate: %d Hz\n', Fa);
fprintf('Target sampling rate: %d Hz\n', fs);
fprintf('OSR: %d\n', OSR);

fprintf('Researcher B peak: %.10f\n', max(abs(sc)));

%% 2. Extract digital samples

x = sc(1:OSR:end);

fprintf('\nDigital signal:\n');
fprintf('Number of samples: %d\n', length(x));
fprintf('Digital signal peak: %.10f\n', max(abs(x)));

% Find the first meaningful sample
threshold = 1e-3 * max(abs(x));
firstNonzero = find(abs(x) > threshold, 1, 'first');

fprintf('First meaningful sample: %d\n', firstNonzero);
fprintf('Its amplitude: %.10f\n', x(firstNonzero));

%% 3. DAC: Zero-Order Hold

xs = repelem(x, OSR);

fprintf('\nZOH output:\n');
fprintf('Number of samples: %d\n', length(xs));
fprintf('ZOH output peak: %.10f\n', max(abs(xs)));

% Corresponding position in the ZOH signal
firstZOH = (firstNonzero - 1) * OSR + 1;

% Plot the ZOH output
numberOfSamples = 30 * OSR;

figure;

stairs(0:numberOfSamples-1, ...
       xs(firstZOH:firstZOH+numberOfSamples-1), ...
       'LineWidth', 1.2);

xlabel('Fine-grid sample index');
ylabel('Amplitude');
title('Zero-Order Hold Output');
grid on;

%% 4. Reconstruction Low-Pass Filter

fp = 7200;
fst = fs - fp;

filterType = 'ellip';

[sos, filterOrder] = design_lowpass(filterType, fp, fst, Fa);

fprintf('\nReconstruction filter:\n');
fprintf('Filter type: %s\n', filterType);
fprintf('Filter order: %d\n', filterOrder);
fprintf('Passband edge: %d Hz\n', fp);
fprintf('Stopband edge: %d Hz\n', fst);

% Apply the reconstruction filter
y = sosfilt(sos, xs);

fprintf('\nFiltered output peak: %.10f\n', max(abs(y)));

%% 5. Time-Domain Comparison

figure;

t = (0:numberOfSamples-1) / Fa * 1000;

plot(t, xs(firstZOH:firstZOH+numberOfSamples-1), ...
     'LineWidth', 1.2);

hold on;

plot(t, y(firstZOH:firstZOH+numberOfSamples-1), ...
     'LineWidth', 1.2);

xlabel('Time (ms)');
ylabel('Amplitude');
title('ZOH Output vs Filtered Output');

legend('ZOH Output', 'Filtered Output');
grid on;
hold off;

%% FFT Magnitude Comparison - Spectral Images

NFFT = 2^18;

startFFT = firstZOH + Fa;

segmentBefore = xs(startFFT:startFFT+NFFT-1);
segmentAfter  = y(startFFT:startFFT+NFFT-1);

% Hann window
w = hann(NFFT);

segmentBefore = segmentBefore(:) .* w;
segmentAfter  = segmentAfter(:) .* w;

% FFT
Xbefore = fft(segmentBefore);
Xafter  = fft(segmentAfter);

% Single-sided spectrum
magBefore = 2*abs(Xbefore(1:NFFT/2+1))/sum(w);
magAfter  = 2*abs(Xafter(1:NFFT/2+1))/sum(w);

f = (0:NFFT/2)' * Fa/NFFT;

% Common normalization
reference = max(magBefore);

beforeDB = 20*log10(max(magBefore/reference,1e-12));
afterDB  = 20*log10(max(magAfter/reference,1e-12));

%% Plot 1: Before filtering

figure;
plot(f/1000,beforeDB,'LineWidth',1);
xlabel('Frequency (kHz)');
ylabel('Magnitude (dB)');
title('DAC Spectrum Before Reconstruction Filtering');
grid on;
xlim([0 60]);
ylim([-100 5]);

xline(7.2,'--r','Baseband edge');
xline(8.8,'--k','Stopband edge');
xline(16,'--m','1st image centre');
xline(32,'--m','2nd image centre');

%% Plot 2: After filtering

figure;
plot(f/1000,afterDB,'LineWidth',1);
xlabel('Frequency (kHz)');
ylabel('Magnitude (dB)');
title('DAC Spectrum After Reconstruction Filtering');
grid on;
xlim([0 60]);
ylim([-100 5]);

xline(7.2,'--r','Baseband edge');
xline(8.8,'--k','Stopband edge');
xline(16,'--m','1st image centre');
xline(32,'--m','2nd image centre');

%% Plot 3: Comparison

figure;
plot(f/1000,beforeDB,'LineWidth',1);
hold on;
plot(f/1000,afterDB,'LineWidth',1);

xlabel('Frequency (kHz)');
ylabel('Magnitude (dB)');
title('DAC Spectral Images Before and After Filtering');

legend('Before filtering','After filtering');
grid on;
xlim([0 60]);
ylim([-100 5]);

xline(7.2,'--r','Baseband edge');
xline(8.8,'--k','Stopband edge');
xline(16,'--m','1st image');
xline(32,'--m','2nd image');

hold off;

%% 7. Theoretical ZOH Sinc Droop

fPlot = linspace(0, Fa/2, 5000);

zohResponse = abs(sinc(fPlot/fs));

zohResponseDB = 20*log10(max(zohResponse, 1e-12));

% Gain and droop at passband edge
zohGain = abs(sinc(fp/fs));
droopDB = 20*log10(zohGain);

fprintf('\nZOH sinc droop:\n');
fprintf('Gain at %.0f Hz: %.6f\n', fp, zohGain);
fprintf('Droop at %.0f Hz: %.3f dB\n', fp, droopDB);

figure;

plot(fPlot/1000, zohResponseDB, 'LineWidth', 1.5);

xlabel('Frequency (kHz)');
ylabel('Magnitude (dB)');
title('Theoretical ZOH Sinc Response');

grid on;
xlim([0 50]);
ylim([-50 5]);

%% 8. Display Final Results

fprintf('\n========== Q13 SUMMARY ==========\n');
fprintf('Sampling frequency: %d Hz\n', fs);
fprintf('Oversampling ratio: %d\n', OSR);
fprintf('Filter: %s\n', filterType);
fprintf('Filter order: %d\n', filterOrder);
fprintf('ZOH peak: %.6f\n', max(abs(xs)));
fprintf('Filtered peak: %.6f\n', max(abs(y)));
fprintf('Theoretical ZOH droop: %.3f dB\n', droopDB);
fprintf('=================================\n');
