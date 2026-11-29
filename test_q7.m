% test_q7.m  -  checks agc_gain, dac_model and adc_model with the table of Q7
clear; clc;

sos = [0.5 0.5 0 1 0 0];
mc  = [0.30 0.71 -0.42 0.95 -1.30 0.06 0.90 1.20]';
w   = [0.1 -0.5 0.2 0.4 -0.3 0.05 0.25 -0.15 0.35 0.45]';

% ---- dac_model ----
[xc, xs] = dac_model([1; -0.5; 0.25], 3, [], Inf, 1);
check('dac: xc (no filter)', xc, [1 1 1 -0.5 -0.5 -0.5 0.25 0.25 0.25]);
check('dac: xs (no filter)', xs, [1 1 1 -0.5 -0.5 -0.5 0.25 0.25 0.25]);

xc = dac_model([1; -0.5; 0.25], 3, sos, Inf, 1);
check('dac: xc (with sos)', xc, [0.5 1 1 0.25 -0.5 -0.5 -0.125 0.25 0.25]);

[~, ~, xq] = dac_model([0.3; -0.71; 1.2], 1, [], 3, 1.5);
check('dac: xq (3 bits, G = 1.5)', xq, [0.3333 -0.6667 0.5]);

% ---- adc_model ----
check('adc: no filter, no quantiser', adc_model(mc, 2, [], Inf, 1), [0.30 -0.42 -1.30 0.90]);
check('adc: no filter, 3 bits',       adc_model(mc, 2, [], 3, 1),   [0.25 -0.50 -1.00 0.75]);
check('adc: sos, no quantiser',       adc_model(mc, 2, sos, Inf, 1), [0.15 0.145 -0.175 0.48]);
check('adc: sos, 4 bits',             adc_model(mc, 2, sos, 4, 1),  [0.125 0.125 -0.125 0.5]);
check('adc: no filter, 3 bits, G=2',  adc_model(mc, 2, [], 3, 2),   [0.25 -0.375 -0.5 0.375]);

% ---- agc_gain ----
check('agc_gain', [agc_gain(w, 0.1), agc_gain(w, 0.3), agc_gain(w, 0)], [2.2222 2.8571 2]);

function check(name, got, expected)
    ok = max(abs(got(:) - expected(:))) < 1e-4;
    if ok
        fprintf('PASS  %s\n', name);
    else
        fprintf('FAIL  %s\n', name);
        disp('  got:');      disp(got(:)');
        disp('  expected:'); disp(expected(:)');
    end
end
