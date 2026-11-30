% test_q11.m  -  checks design_lowpass
clear; clc;
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'functions'));
% (Octave: pkg load signal)

Fa = 192000;  fp = 7200;  fst = 16000 - fp;

[sosB, nB] = design_lowpass('butter', fp, fst, Fa);
[sosE, nE] = design_lowpass('ellip',  fp, fst, Fa);
check_value('butter order, fs = 16 kHz', nB, 27);
check_value('ellip order, fs = 16 kHz',  nE, 5);
check_value('number of sections (ellip)', size(sosE,1), 3);

f  = (0:5:24000)';
for t = 1:2
    sos = {sosB, sosE};  name = {'butter', 'ellip'};
    dB  = 20*log10(abs(sos_response(sos{t}, f, Fa)) + eps);
    passOK = min(dB(f <= fp))  >= -1 - 0.01;     % 0.01 dB tolerance: the design touches the limit
    stopOK = max(dB(f >= fst)) <= -40 + 0.01;
    check_value([name{t} ': passband spec met'], passOK, true);
    check_value([name{t} ': stopband spec met'], stopOK, true);
end