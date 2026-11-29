function p = results_file(name)
% RESULTS_FILE  Full path of a file in the results/ folder (created if needed).
%   Use it for every figure or file that a script saves.
%   Example:  saveas(gcf, results_file('Q4_pitch.png'));

    root = fileparts(fileparts(mfilename('fullpath')));   % project root
    d = fullfile(root, 'results');
    if ~exist(d, 'dir')
        mkdir(d);
    end
    p = fullfile(d, name);
end
