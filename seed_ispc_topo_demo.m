%% ========================================================================
%  DEMO: Seed-Based ISPC Topography Using ERN Sample Data
%  ========================================================================
%  Demonstrates seed_ispc_topo() on the ERN dataset from class.
%  Runs on both raw voltage and Laplacian/CSD data for comparison.
% =========================================================================

clear; close all; clc;

%% -----------------------------------------------------------------------
%  STEP 1: Load the ERN sample data
%  -----------------------------------------------------------------------

load('ERN_Data_LM_Ref.mat');   % loads EEG structure

fprintf('Dataset loaded:\n');
fprintf('  %d channels, %d time points, %d trials\n', ...
    EEG.nbchan, EEG.pnts, EEG.trials);
fprintf('  Sampling rate: %d Hz\n', EEG.srate);
fprintf('  Time range: %.0f to %.0f ms\n', EEG.times(1), EEG.times(end));

% Quick check that chanlocs have coordinates
if isempty(EEG.chanlocs(1).theta)
    error('Channel locations missing. Load locations via EEGLAB first.');
end

%% -----------------------------------------------------------------------
%  STEP 2: Run seed_ispc_topo on RAW VOLTAGE data
%  -----------------------------------------------------------------------

seed_chan        = 'FCz';
freq_band        = [4 8];          % theta band
num_frex         = 5;
time_range       = [-200 800];
baseline_window  = [-300 -100];
baseline_flag    = 0;              % no baseline correction
plot_flag        = 1;
save_flag        = 0;

fprintf('\n===== RAW VOLTAGE DATA =====\n');
[ispc_topo, frex, times_out, ispc_full, pli_topo] = seed_ispc_topo( ...
    EEG.data, EEG.srate, EEG.times, EEG.chanlocs, seed_chan, ...
    freq_band, num_frex, time_range, baseline_window, ...
    baseline_flag, plot_flag, save_flag);

% Rename the figure for clarity
set(gcf, 'Name', 'ISPC Topography - Raw Voltage');

fprintf('\nOutput sizes:\n');
fprintf('  ispc_topo : %d channels x %d time points\n', ...
    size(ispc_topo,1), size(ispc_topo,2));
fprintf('  pli_topo  : %d channels x %d time points\n', ...
    size(pli_topo,1), size(pli_topo,2));
fprintf('  frex      : %d frequencies [%.1f - %.1f Hz]\n', ...
    length(frex), frex(1), frex(end));

%% -----------------------------------------------------------------------
%  STEP 3: Compute Laplacian / CSD and run seed_ispc_topo again
%  -----------------------------------------------------------------------
%  The Laplacian acts as a spatial high-pass filter, reducing volume
%  conduction so ISPC reflects genuine inter-site synchronization
%  rather than shared signal spread across the scalp.

fprintf('\n===== LAPLACIAN / CSD DATA =====\n');
fprintf('Computing Laplacian transform...\n');

X = [EEG.chanlocs.X];
Y = [EEG.chanlocs.Y];
Z = [EEG.chanlocs.Z];

lap_data = zeros(size(EEG.data));
for tri = 1:EEG.trials
    [surf_lap, ~, ~] = laplacian_perrinX(EEG.data(:,:,tri), X, Y, Z);
    lap_data(:,:,tri) = surf_lap;
end
fprintf('Laplacian transform complete.\n');

% Run seed_ispc_topo on Laplacian data
[ispc_topo_lap, ~, ~, ~, pli_topo_lap] = seed_ispc_topo( ...
    lap_data, EEG.srate, EEG.times, EEG.chanlocs, seed_chan, ...
    freq_band, num_frex, time_range, baseline_window, ...
    baseline_flag, plot_flag, save_flag);

% Rename the figure for clarity
set(gcf, 'Name', 'ISPC Topography - Laplacian/CSD');

%% -----------------------------------------------------------------------
%  STEP 4: Side-by-side time course comparison (voltage vs. Laplacian)
%  -----------------------------------------------------------------------

chans_to_compare = {'Fz','Cz','Pz','O1'};
colors = lines(length(chans_to_compare));

figure('Color','w','Position',[50 50 1200 500], 'Name', 'Voltage vs Laplacian ISPC');

% --- Raw voltage ---
subplot(1,2,1)
hold on;
for ci = 1:length(chans_to_compare)
    ch_idx = find(strcmpi(chans_to_compare{ci}, {EEG.chanlocs.labels}));
    if ~isempty(ch_idx)
        plot(times_out, ispc_topo(ch_idx, :), '-', ...
            'Color', colors(ci,:), 'LineWidth', 1.8);
    end
end
xline(0, 'k--', 'Stimulus');
xlabel('Time (ms)');
ylabel('ISPC');
title(sprintf('Raw Voltage - ISPC with %s (theta)', seed_chan));
legend(chans_to_compare, 'Location', 'northwest');
ylim([0 1]);
set(gca, 'FontSize', 11);

% --- Laplacian ---
subplot(1,2,2)
hold on;
for ci = 1:length(chans_to_compare)
    ch_idx = find(strcmpi(chans_to_compare{ci}, {EEG.chanlocs.labels}));
    if ~isempty(ch_idx)
        plot(times_out, ispc_topo_lap(ch_idx, :), '-', ...
            'Color', colors(ci,:), 'LineWidth', 1.8);
    end
end
xline(0, 'k--', 'Stimulus');
xlabel('Time (ms)');
ylabel('ISPC');
title(sprintf('Laplacian/CSD - ISPC with %s (theta)', seed_chan));
legend(chans_to_compare, 'Location', 'northwest');
ylim([0 1]);
set(gca, 'FontSize', 11);

%% -----------------------------------------------------------------------
%  STEP 5: FCz-Cz ISPC and PLI time courses
%  -----------------------------------------------------------------------

channel2 = 'Cz';
chan2_idx = find(strcmpi(channel2, {EEG.chanlocs.labels}));

figure('Color','w','Position',[100 100 1000 500], 'Name', 'FCz-Cz Connectivity');

subplot(2,1,1)
plot(times_out, ispc_topo(chan2_idx, :), 'b-', 'LineWidth', 2);
hold on;
plot(times_out, ispc_topo_lap(chan2_idx, :), 'b--', 'LineWidth', 1.5);
xline(0, 'k--', 'Stimulus');
xlabel('Time (ms)');
ylabel('ISPC');
title(sprintf('ISPC: %s vs %s (theta %.0f-%.0f Hz)', ...
    seed_chan, channel2, freq_band(1), freq_band(2)));
legend('Raw Voltage', 'Laplacian', 'Location', 'southwest');
ylim([0 1]);
set(gca, 'FontSize', 12);

subplot(2,1,2)
plot(times_out, pli_topo(chan2_idx, :), 'r-', 'LineWidth', 2);
hold on;
plot(times_out, pli_topo_lap(chan2_idx, :), 'r--', 'LineWidth', 1.5);
xline(0, 'k--', 'Stimulus');
xlabel('Time (ms)');
ylabel('PLI');
title(sprintf('PLI: %s vs %s (theta %.0f-%.0f Hz)', ...
    seed_chan, channel2, freq_band(1), freq_band(2)));
legend('Raw Voltage', 'Laplacian', 'Location', 'southwest');
ylim([0 1]);
set(gca, 'FontSize', 12);

fprintf('\n=== Demo complete ===\n');
fprintf('Compare the Raw Voltage and Laplacian figures:\n');
fprintf('  - Laplacian should show sharper spatial patterns (less spread)\n');
fprintf('  - Nearby-channel ISPC should be lower with Laplacian\n');
fprintf('    (volume conduction removed)\n');
fprintf('  - PLI should be more similar between the two\n');
fprintf('    (PLI already ignores zero-lag/volume-conducted sync)\n');