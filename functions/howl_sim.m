function d = howl_sim(g, hcs, sos, OSR, BD, GD, BA, GA, mic, D, K)
% HOWL_SIM  Loop through the far end:  x[n] = clip(g*d[n-D], +-1),  d = near-end chain output.
%   g   : return gain (linear)          hcs : room impulse response ALREADY scaled by the room factor
%   mic : fine-grid microphone signal (talker sc + noise), length K*D*OSR (column)
%   D   : round trip in samples (1600)  K   : number of blocks (100 for 10 s)
%   d   : K*D samples. Block k of d = second half of the chain output for x blocks k-1 and k
%         (the chain forgets its input in less than D samples).
    d = zeros(K*D, 1);
    xprev = zeros(D,1);                          % x block k-1
    dprev = zeros(D,1);                          % d block k-1
    for k = 1:K
        xcur = min(max(g*dprev, -1), 1);         % x block k = clip(g * d block k-1)
        u  = [xprev; xcur];                      % 2D samples
        xc = dac_model(u, OSR, sos, BD, GD);     % 2*D*OSR fine samples
        yr = room_out(xc, hcs);
        i2 = k*D*OSR;                            % fine index of the end of block k
        mseg = zeros(2*D*OSR, 1);                % microphone signal over the 2-block span
        a  = i2 - 2*D*OSR + 1;
        if a < 1, mseg(D*OSR+1:end) = mic(1:i2); else, mseg = mic(a:i2); end
        y  = adc_model(yr + mseg, OSR, sos, BA, GA);
        dk = y(D+1:2*D);                         % second half
        d((k-1)*D+1:k*D) = dk;
        xprev = xcur;  dprev = dk;
    end
end
