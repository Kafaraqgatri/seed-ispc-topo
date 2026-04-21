function [ispc_topo, frex, times_out, varargout] = seed_ispc_topo( ...
    data, srate, times, chanlocs, seed_chan, freq_band, num_frex, ...
    time_range, baseline_window, baseline_flag, plot_flag, save_flag, range_cycles)
% seed_ispc_topo  Compute seed-based ISPC topography across trials over time.
%
%   Computes inter-site phase clustering (ISPC) between a seed channel and
%   all other EEG channels. ISPC is computed ACROSS TRIALS at each time
%   point, yielding a time-varying measure of phase synchronization between
%   the seed and the rest of the scalp.
%   At each frequency, wavelet convolution extracts instantaneous phase.
%   The phase difference (seed minus each channel) is computed, and the
%   magnitude of the mean Euler-transformed phase differences across trials
%   gives the ISPC at that channel, frequency, and time point. Results are
%   then averaged across frequencies within the specified band.
%
% USAGE:
%   [ispc_topo, frex, times_out] = seed_ispc_topo(data, srate, times, ...
%       chanlocs, seed_chan, freq_band, num_frex, time_range, ...
%       baseline_window, baseline_flag, plot_flag, save_flag)
%
%   [ispc_topo, frex, times_out] = seed_ispc_topo(..., range_cycles)
%       Optional 13th input: [min_cycles max_cycles] for wavelet width.
%       Default is [3 10].
%
%   [ispc_topo, frex, times_out, ispc_full] = seed_ispc_topo(...)
%       4th output: full frequency-resolved ISPC [channels x frequencies x time]
%
%   [ispc_topo, frex, times_out, ispc_full, pli_topo] = seed_ispc_topo(...)
%       5th output: PLI topography [channels x time], band-averaged
%
% INPUTS:
%   data             - EEG data matrix [channels x time points x trials]
%                      Can be raw voltage or Laplacian/CSD-transformed data.
%                      Laplacian transformation is recommended to reduce
%                      volume conduction and improve spatial specificity
%                      of ISPC results (see NOTES below).
%   srate            - sampling rate in Hz
%   times            - time vector in ms (1 x time points)
%   chanlocs         - EEGLAB channel locations structure (must have
%                        .labels, .theta, .radius fields; as returned
%                        by pop_chanedit or readlocs)
%   seed_chan        - seed channel name (string, e.g., 'FCz')
%   freq_band       - [low high] frequency range in Hz (e.g., [4 8])
%   num_frex        - number of frequencies to sample within freq_band
%                      (controls frequency resolution; e.g., 5 for [4 8]
%                       gives frequencies at 4, 5, 6, 7, 8 Hz)
%   time_range      - [start end] time window to analyze in ms (e.g., [-200 800])
%   baseline_window - [start end] baseline period in ms (e.g., [-300 -100])
%                      Only used if baseline_flag == 1.
%   baseline_flag   - 0 = no baseline correction (ISPC stays in [0,1])
%                     1 = percent-change baseline correction
%                         (Note: this shifts ISPC out of its natural range
%                          and can amplify channels with low baseline ISPC)
%   plot_flag       - 0 = no plot, 1 = generate topographic plot sequence
%   save_flag       - 0 = display figure only, 1 = also save as .tif
%   range_cycles    - (OPTIONAL) [min max] number of wavelet cycles.
%                      Default: [3 10]. Cycles are log-spaced across
%                      frequencies: fewer at low freq (better temporal
%                      resolution), more at high freq (better frequency
%                      resolution). Class code default was [4 10].
%
% OUTPUTS:
%   ispc_topo  - ISPC values [channels x time points]
%                If baseline_flag==0: values in [0, 1]
%                If baseline_flag==1: percent change from baseline
%   frex       - vector of center frequencies used in Hz
%                (length = num_frex; log-spaced across freq_band)
%   times_out  - time vector corresponding to output columns (ms)
%   ispc_full  - (optional 4th) full ISPC matrix [channels x frequencies x time points]
%   pli_topo   - (optional 5th) PLI values [channels x time points]
%                Phase Lag Index, averaged across frequencies in the band.
%                If baseline_flag==0: values in [0, 1]
%                    0 = no consistent lead/lag, 1 = perfectly consistent
%                    lead or lag direction across trials.
%                If baseline_flag==1: percent change from baseline (same
%                    scaling as ispc_topo, so the two outputs stay
%                    comparable).
%                Unlike ISPC, PLI is insensitive to volume conduction
%                (zero-lag synchronization).
%
% EXAMPLE:
%   % Basic call on raw voltage data - uses default cycle range [3 10]
%   [ispc, frex, t] = seed_ispc_topo(EEG.data, EEG.srate, EEG.times, ...
%       EEG.chanlocs, 'FCz', [4 8], 5, [-200 800], [-300 -100], 0, 1, 0);
%
%   % Using Laplacian-transformed data for sharper spatial results:
%   %   lap_data = compute_laplacian(EEG);  % see NOTES for how
%   %   [ispc, frex, t] = seed_ispc_topo(lap_data, EEG.srate, ...);
%
%   % Custom cycle range matching class code [4 10]
%   [ispc, frex, t] = seed_ispc_topo(EEG.data, EEG.srate, EEG.times, ...
%       EEG.chanlocs, 'FCz', [4 8], 5, [-200 800], [-300 -100], 0, 1, 0, [4 10]);
%
%   % With full frequency matrix and PLI
%   [ispc, frex, t, ispc_full, pli] = seed_ispc_topo(EEG.data, ...
%       EEG.srate, EEG.times, EEG.chanlocs, 'FCz', [4 8], 5, ...
%       [-200 800], [-300 -100], 0, 1, 0);
%
% NOTES:
%   - ISPC of 1 = perfect phase synchronization across all trials
%   - ISPC of 0 = completely random phase relationship across trials
%   - The seed channel's ISPC with itself is always 1 (before baseline corr.)
%   - Frequencies and wavelet cycles are logarithmically spaced (logspace)
%   - Convolution uses the reshape-all-trials approach (one FFT per channel
%     per frequency) for efficiency
%
%   LAPLACIAN / CSD PREPROCESSING (RECOMMENDED):
%     Raw voltage data suffers from volume conduction — electrical activity
%     from a single source spreads across the scalp, causing nearby channels
%     to appear highly synchronized even when they are picking up the same
%     source rather than truly communicating. This inflates ISPC between
%     neighboring channels.
%
%     Applying a surface Laplacian (Current Source Density / CSD) transform
%     before calling this function sharpens the spatial resolution by acting
%     as a spatial high-pass filter, attenuating broadly distributed shared
%     signal. This means ISPC computed on Laplacian data better reflects
%     genuine phase synchronization between distinct neural populations.
%
%     To use Laplacian data, transform your data before calling this function:
%
%       X = [EEG.chanlocs.X];
%       Y = [EEG.chanlocs.Y];
%       Z = [EEG.chanlocs.Z];
%       lap_data = zeros(size(EEG.data));
%       for tri = 1:EEG.trials
%           [surf_lap, ~, ~] = laplacian_perrinX(EEG.data(:,:,tri), X, Y, Z);
%           lap_data(:,:,tri) = surf_lap;
%       end
%
%     Then pass lap_data instead of EEG.data:
%       [ispc, frex, t] = seed_ispc_topo(lap_data, EEG.srate, ...);
%
%     Comparing raw voltage and Laplacian results side-by-side is a good
%     way to assess how much of the observed ISPC is driven by volume
%     conduction vs. true inter-site synchronization.

% ---- Handle optional range_cycles input ----
if nargin < 13 || isempty(range_cycles)
    range_cycles = [3 10];  % default
end

% ---- Get data dimensions ----
[n_chans, n_pnts, n_trials] = size(data);

% ---- Input validation ----
if length(times) ~= n_pnts
    error('seed_ispc_topo:badTimes', ...
        'Length of times vector (%d) must match data dimension 2 (%d).', ...
        length(times), n_pnts);
end

if length(freq_band) ~= 2 || freq_band(1) >= freq_band(2)
    error('seed_ispc_topo:badFreqBand', ...
        'freq_band must be a two-element vector [low high] with low < high.');
end

if num_frex < 1
    error('seed_ispc_topo:badNumFrex', ...
        'num_frex must be at least 1.');
end

if length(time_range) ~= 2 || time_range(1) >= time_range(2)
    error('seed_ispc_topo:badTimeRange', ...
        'time_range must be a two-element vector [start end] with start < end.');
end

if baseline_flag && (length(baseline_window) ~= 2 || baseline_window(1) >= baseline_window(2))
    error('seed_ispc_topo:badBaseline', ...
        'baseline_window must be a two-element vector [start end] with start < end.');
end

% ---- Find seed channel index ----
seed_idx = find(strcmpi({chanlocs.labels}, seed_chan));
if isempty(seed_idx)
    error('seed_ispc_topo:seedNotFound', ...
        'Seed channel "%s" not found in chanlocs.', seed_chan);
end
seed_idx = seed_idx(1);  % ensure scalar if duplicates exist
fprintf('Seed channel: %s (index %d)\n', seed_chan, seed_idx);

% ---- Define frequencies (logarithmically spaced) ----
if num_frex == 1
    frex = mean(freq_band);
else
    frex = logspace(log10(freq_band(1)), log10(freq_band(2)), num_frex);
end
fprintf('Frequencies: %s Hz\n', num2str(frex, '%.1f '));

% ---- Define wavelet parameters (log-spaced cycles) ----
% Fewer cycles at low frequencies (better temporal resolution),
% more cycles at high frequencies (better frequency resolution).
if num_frex == 1
    n_cycles = mean(range_cycles);  % use midpoint for a single frequency
else
    n_cycles = logspace(log10(range_cycles(1)), log10(range_cycles(2)), num_frex);
end
fprintf('Wavelet cycles: %.1f to %.1f (range_cycles = [%g %g])\n', ...
    n_cycles(1), n_cycles(end), range_cycles(1), range_cycles(2));

% ---- Wavelet and FFT sizing ----
% The wavelet time vector and convolution length are the same for all
% frequencies because the wavelet span (-2 to +2 sec) is fixed.
% All trials are concatenated into one long vector so we only need
% one FFT per channel per frequency.
wavelet_time   = -2 : 1/srate : 2;
n_wav          = length(wavelet_time);
half_wave_size = (n_wav - 1) / 2;
nData          = n_pnts * n_trials;       % total data points across all trials
nConv          = n_wav + nData - 1;       % convolution output length

% ---- Time indices for output ----
time_idx    = times >= time_range(1) & times <= time_range(2);
times_out   = times(time_idx);
n_times_out = sum(time_idx);

if n_times_out == 0
    error('seed_ispc_topo:noTimePoints', ...
        'No time points fall within time_range [%.1f %.1f] ms.', ...
        time_range(1), time_range(2));
end

% ---- Baseline indices (relative to times_out) ----
if baseline_flag
    base_idx = times_out >= baseline_window(1) & times_out <= baseline_window(2);
    if sum(base_idx) == 0
        warning('seed_ispc_topo:noBaseline', ...
            'No time points in baseline window [%.1f %.1f] ms. Skipping baseline correction.', ...
            baseline_window(1), baseline_window(2));
        baseline_flag = 0;
    end
end

% ---- Preallocate output ----
ispc_full = zeros(n_chans, num_frex, n_times_out);
pli_full  = zeros(n_chans, num_frex, n_times_out);

% ---- Main computation loop ----
fprintf('Computing ISPC and PLI across %d trials...\n', n_trials);

for fi = 1:num_frex

    % --- Create complex Morlet wavelet for this frequency ---
    s = n_cycles(fi) / (2 * pi * frex(fi));  % Gaussian width (std dev)

    cmw = exp(2*1i*pi*frex(fi) .* wavelet_time) .* ...
          exp(-wavelet_time.^2 ./ (2*s^2));

    % Normalize to unit peak amplitude
    cmw = cmw ./ max(abs(cmw));

    % FFT of wavelet (zero-padded to convolution length)
    cmw_fft = fft(cmw, nConv);

    % --- Extract phase from seed channel (all trials at once) ---
    %     Reshape to one long vector: [1 x (n_pnts * n_trials)]
    % >>> BEGIN: reshape-all-trials FFT convolution adapted from
    %     Mike X Cohen class/book code (Ch. 13, ISPC example).
    %     The concatenate-trials-into-one-vector trick lets us run a single
    %     FFT per channel per frequency instead of one per trial.
    seed_data_cat = reshape(data(seed_idx, :, :), 1, nData);

    % Convolve via FFT multiply, trim edges, reshape back
    as = ifft(fft(seed_data_cat, nConv) .* cmw_fft, nConv);
    as = as(half_wave_size+1 : end-half_wave_size);
    seed_phase = angle(reshape(as, n_pnts, n_trials));  % [n_pnts x n_trials]
    % <<< END Cohen-adapted convolution block

    % --- Compute ISPC and PLI for each channel vs. seed ---
    for ci = 1:n_chans

        % Reshape this channel into one long vector
        % (same Cohen-adapted convolution pattern as the seed above)
        chan_data_cat = reshape(data(ci, :, :), 1, nData);

        % Convolve, trim, reshape
        as = ifft(fft(chan_data_cat, nConv) .* cmw_fft, nConv);
        as = as(half_wave_size+1 : end-half_wave_size);
        chan_phase = angle(reshape(as, n_pnts, n_trials));

        % Phase difference: seed minus channel
        phase_diff = seed_phase - chan_phase;

        % Euler-transformed phase differences (used for both ISPC and PLI)
        euler_pd = exp(1i * phase_diff);

        % ISPC = | mean across trials of exp(i * phase_diff) |
        %   Measures consistency of phase difference regardless of direction.
        %   Seed vs. itself => phase_diff=0 => ISPC=1 (by definition).
        ispc_at_time = abs(mean(euler_pd, 2));             % [n_pnts x 1]

        % PLI = | mean across trials of sign(imag(exp(i * phase_diff))) |
        %   Measures consistency of phase LEAD/LAG direction.
        %   Ignores zero-lag (volume-conducted) synchronization.
        %   Seed vs. itself => imag(1)=0 => sign(0)=0 => PLI=0 (expected
        %   dark spot at seed channel on PLI topography).
        pli_at_time = abs(mean(sign(imag(euler_pd)), 2));  % [n_pnts x 1]

        % Store only the requested time range
        ispc_full(ci, fi, :) = ispc_at_time(time_idx);
        pli_full(ci, fi, :)  = pli_at_time(time_idx);
    end

    fprintf('  Frequency %d/%d (%.1f Hz) done.\n', fi, num_frex, frex(fi));
end

% ---- Average across frequencies within the band ----
ispc_topo = squeeze(mean(ispc_full, 2));  % [channels x time points]
pli_topo  = squeeze(mean(pli_full, 2));   % [channels x time points]

% ---- Optional baseline correction ----
if baseline_flag
    fprintf('Applying percent-change baseline correction...\n');

    % Baseline-correct ISPC
    baseline_vals = mean(ispc_topo(:, base_idx), 2);
    ispc_topo = 100 * (ispc_topo - baseline_vals) ./ baseline_vals;

    % Baseline-correct PLI on the same scale so ISPC and PLI outputs
    % remain comparable when baseline_flag==1.
    pli_baseline_vals = mean(pli_topo(:, base_idx), 2);
    pli_topo = 100 * (pli_topo - pli_baseline_vals) ./ pli_baseline_vals;

    % Also baseline-correct the full ISPC matrix if requested as output
    if nargout > 3
        for fi = 1:num_frex
            base_vals_f = mean(ispc_full(:, fi, base_idx), 3);
            ispc_full(:, fi, :) = 100 * ...
                (ispc_full(:, fi, :) - base_vals_f) ./ base_vals_f;
        end
    end

    fprintf('  NOTE: Values are now in percent change (can be negative).\n');
    fprintf('  The natural [0,1] range no longer applies.\n');
else
    fprintf('No baseline correction applied. ISPC/PLI values in natural range.\n');
end

% ---- Optional outputs ----
if nargout > 3
    varargout{1} = ispc_full;   % 4th output: full freq-resolved ISPC
end
if nargout > 4
    varargout{2} = pli_topo;    % 5th output: PLI topography
end

% ---- Optional topographic plot ----
if plot_flag
    plot_ispc_topography(ispc_topo, times_out, chanlocs, seed_chan, ...
        seed_idx, freq_band, baseline_flag, save_flag);
end

fprintf('seed_ispc_topo complete.\n');

end  % end primary function


% =========================================================================
%  LOCAL FUNCTION: Topographic plot using EEGLAB topoplot()
% =========================================================================
function plot_ispc_topography(ispc_topo, times_out, chanlocs, seed_chan, ...
    seed_idx, freq_band, baseline_flag, save_flag)
% Generates a 1x8 subplot figure of topographic maps showing ISPC spatial
% distribution at evenly spaced time points, using EEGLAB's topoplot().

% Select 8 evenly spaced time points across the analysis window
n_plots   = 8;
t_indices = round(linspace(1, length(times_out), n_plots));

fig = figure('Color', 'w', 'Position', [50 50 1400 500]);
sgtitle(sprintf('Seed-Based ISPC Topography (%s, %.0f-%.0f Hz)', ...
    seed_chan, freq_band(1), freq_band(2)), 'FontSize', 14, 'FontWeight', 'bold');

% Determine consistent color limits across all subplots
if baseline_flag
    clim_val = max(abs(ispc_topo(:))) * 0.8;
    clims = [-clim_val, clim_val];
else
    clims = [0 1];
end

for pi = 1:n_plots
    subplot(1, n_plots, pi);

    ti = t_indices(pi);
    ispc_vals = ispc_topo(:, ti);

    % EEGLAB topoplot with seed channel highlighted in red
    topoplot(ispc_vals, chanlocs, ...
        'maplimits',  clims, ...
        'electrodes', 'on', ...
        'style',      'both', ...          % filled color map + contour lines
        'numcontour', 6, ...
        'emarker2',   {seed_idx, 'o', 'r', 8, 2});  % red circle on seed

    % Apply appropriate colormap
    if baseline_flag
        colormap(gca, make_diverging_cmap());
    else
        colormap(gca, parula(256));
    end

    title(sprintf('%d ms', round(times_out(ti))), 'FontSize', 10);
end

% Shared colorbar on the right edge
cb = colorbar('Position', [0.93 0.2 0.015 0.6]);
if baseline_flag
    cb.Label.String = 'ISPC (% change)';
else
    cb.Label.String = 'ISPC';
end
cb.Label.FontSize = 11;

% Save as 300-dpi .tif if requested
if save_flag
    fname = sprintf('ISPC_topo_%s_%.0f-%.0fHz.tif', ...
        seed_chan, freq_band(1), freq_band(2));
    print(fig, fname, '-dtiff', '-r300');
    fprintf('Figure saved as: %s\n', fname);
end

end  % end plot_ispc_topography


% =========================================================================
%  LOCAL FUNCTION: Blue-white-red diverging colormap
% =========================================================================
function cmap = make_diverging_cmap()
% Creates a smooth blue-white-red diverging colormap (256 entries)
% for data centered at zero (used when baseline correction is applied).
% Uses n+1 / trim to avoid duplicating the white midpoint row.
n = 128;
low  = linspace(0, 1, n+1);         % 0 -> 1 (blue -> white)
high = linspace(1, 0, n+1);         % 1 -> 0 (white -> red component for b)
r = [low(1:end-1),            ones(1, n)];    % red:   0..~1 , then 1
g = [low(1:end-1),            high(2:end)];   % green: 0..~1 , then ~1..0
b = [ones(1, n),              high(2:end)];   % blue:  1     , then ~1..0
cmap = [r(:), g(:), b(:)];
end  % end make_diverging_cmap