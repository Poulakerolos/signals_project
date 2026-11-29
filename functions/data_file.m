function p = data_file(name)
% DATA_FILE  Full path of a file in the data/ folder.
%   Works from any current folder, as long as functions/ is on the path.
%   Example:  [A, fr] = audioread(data_file('ResearcherA.wav'));

    root = fileparts(fileparts(mfilename('fullpath')));   % project root
    p = fullfile(root, 'data', name);
end
