function [ac, sc, fr, Fa] = get_voices()
% GET_VOICES  The two voices of Phase 0 Q6 on the fine grid (everything in Phase 1+ starts here).
%   ac : Researcher A on the Fa grid, scaled to a peak value of 0.9   (far-end voice)
%   sc : Researcher B on the Fa grid, scaled to a peak value of 0.2   (near-end voice)
%   fr : sampling rate of the recordings (48000),  Fa : fine-grid rate (192000)
%
%   The first call builds ac and sc with my_up (about 1-2 minutes) and saves them
%   in results/ac.bin and results/sc.bin. Later calls only read those two files.
%   Delete them to force a rebuild (for example after changing my_up).
%   They are not committed to GitHub (see .gitignore): everybody builds their own copy,
%   and the result is identical for everybody because my_up is deterministic.

    Fa  = 192000;
    fAc = results_file('ac.bin');
    fSc = results_file('sc.bin');

    [~, fr] = audioread(data_file('ResearcherA.wav'), [1 1]);   % only the sampling rate
    L = Fa / fr;
    assert(L == floor(L), 'Fa/fr must be an integer');

    if exist(fAc, 'file') == 2 && exist(fSc, 'file') == 2
        ac = read_bin(fAc);
        sc = read_bin(fSc);
        return
    end

    fprintf('Building ac and sc (about 1-2 minutes, only the first time)...\n');
    [A, frA] = audioread(data_file('ResearcherA.wav'));   A = A(:,1);
    [B, frB] = audioread(data_file('ResearcherB.wav'));   B = B(:,1);
    assert(frA == frB, 'The two recordings must have the same sampling rate');

    ac = upsample_chunked(A, L);   gA = 0.9 / max(abs(ac));   ac = gA * ac;
    sc = upsample_chunked(B, L);   gB = 0.2 / max(abs(sc));   sc = gB * sc;

    fprintf('ac: %d samples, peak %.4f   |   sc: %d samples, peak %.4f\n', ...
            length(ac), max(abs(ac)), length(sc), max(abs(sc)));
    fprintf('gA = %.4f, gB = %.4f\n', gA, gB);
    fprintf('Max deviation at the recorded samples: A %.2e, B %.2e (should be about 1e-16)\n', ...
            max(abs(ac(1:L:end) - gA*A)), max(abs(sc(1:L:end) - gB*B)));

    write_bin(fAc, ac);
    write_bin(fSc, sc);
end

function y = upsample_chunked(x, L)
% Same result as my_up(x, L) on the whole signal, but in pieces of 10 s to save memory.
    N     = length(x);
    chunk = 480000;                 % 10 s at 48 kHz
    M     = 32;                     % margin: more than the half-length of my_up (K = 16)
    y     = zeros(N*L, 1);
    for s = 1:chunk:N
        e  = min(N, s + chunk - 1);
        a  = max(1, s - M);
        b  = min(N, e + M);
        u  = my_up(x(a:b), L);
        i1 = (s - a) * L + 1;
        i2 = (e - a + 1) * L;
        y((s-1)*L + 1 : e*L) = u(i1:i2);
    end
end

function x = read_bin(f)
    fid = fopen(f, 'rb');
    x   = fread(fid, Inf, 'double');
    fclose(fid);
end

function write_bin(f, x)
    fid = fopen(f, 'wb');
    fwrite(fid, x, 'double');
    fclose(fid);
end
