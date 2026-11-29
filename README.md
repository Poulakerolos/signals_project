# signals_project

Digital echo and howling canceller (Signals project). MATLAB / Octave.
The main purpose of this repo is to make integration easier.

## Folder structure

| Path | What goes there |
|---|---|
| `phase0.m`, `phase1.m`, ... | one script per phase, one `%% Qn` section per question; they run from a clean start |
| `functions/` | every function used by more than one script (`my_up`, `agc_gain`, `dac_model`, `adc_model`, `design_lowpass`, `get_voices`, ...) |
| `data/` | `ResearcherA.wav`, `ResearcherB.wav` (do not edit) |
| `tests/` | test and plot scripts for single functions (`test_q7.m`, ...) |
| `results/` | figures saved by the scripts (the big `.bin` files are not committed) |

## Rules

1. One function per file, and the file name equals the function name (`my_up.m` contains `function y = my_up(...)`).
2. Put shared functions in `functions/`. Do not copy a function into a script.
3. Read the WAV files with `data_file('ResearcherA.wav')` and save figures with `results_file('name.png')`.
4. Every script starts with:
   `addpath(fullfile(fileparts(mfilename('fullpath')), 'functions'));`
   (scripts inside `tests/` use `fileparts(fileparts(...))`).
5. Get the voices of Phase 0 Q6 with `[ac, sc, fr, Fa] = get_voices();` (the first call takes 1-2 minutes).
6. Names used by everybody: `Fa`, `fs`, `fp`, `OSR`, `ac`, `sc`. Column vectors only.
7. Commit small changes often, and run `git pull` before you start working.
