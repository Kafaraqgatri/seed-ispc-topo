# seed-ispc-topo

MATLAB function for **seed-based inter-site phase clustering (ISPC)** topography on EEG data. Computes time-varying phase synchronization between a seed channel and every other channel, across trials, within a specified frequency band.

Method follows Cohen, *Analyzing Neural Time Series Data* (MIT Press, 2014), Ch. 26 (ISPC).

## Usage

```matlab
[ispc_topo, frex, times_out] = seed_ispc_topo( ...
    data, srate, times, chanlocs, seed_chan, freq_band, num_frex, ...
    time_range, baseline_window, baseline_flag, plot_flag, save_flag);

% With optional wavelet cycles override and extra outputs:
[ispc_topo, frex, times_out, ispc_full, pli_topo] = seed_ispc_topo( ...
    data, srate, times, chanlocs, seed_chan, [4 8], 5, ...
    [-200 800], [-300 -100], 1, 1, 0, [3 10]);
```

### Inputs

| Name | Type | Notes |
|---|---|---|
| `data` | `[chans × time × trials]` | Laplacian/CSD-transformed data strongly recommended to suppress volume conduction |
| `srate` | Hz | sampling rate |
| `times` | `[1 × time]` | time vector in ms |
| `chanlocs` | struct | EEGLAB chanlocs with `.labels`, `.theta`, `.radius` |
| `seed_chan` | string | e.g. `'FCz'` |
| `freq_band` | `[low high]` | Hz, e.g. `[4 8]` for theta |
| `num_frex` | int | number of frequencies sampled within the band |
| `time_range` | `[start end]` | ms |
| `baseline_window` | `[start end]` | ms |
| `baseline_flag` | 0/1 | 1 = percent-change baseline correction |
| `plot_flag` | 0/1 | 1 = generate topographic plot sequence |
| `save_flag` | 0/1 | 1 = also save figure as `.tif` |
| `range_cycles` | `[min max]` | (optional) wavelet cycles, log-spaced across frequencies. Default `[3 10]` |

### Outputs

1. `ispc_topo` — band-averaged ISPC `[chans × time]`
2. `frex` — frequency vector used
3. `times_out` — time vector clipped to `time_range`
4. `ispc_full` *(optional)* — frequency-resolved ISPC `[chans × freqs × time]`
5. `pli_topo` *(optional)* — phase-lag index topography `[chans × time]`

## Implementation notes

- Morlet wavelet convolution per frequency; cycles log-spaced across the band.
- Phase is extracted from the complex analytic signal, phase differences (seed − channel) are Euler-transformed, averaged across trials, and the magnitude of the mean is ISPC.
- Baseline correction (when enabled) is percent change from the specified window — note this moves ISPC out of its natural `[0, 1]` range.

## Requirements

EEGLAB on the MATLAB path (for `topoplot` when `plot_flag = 1`). No other toolboxes required.

## Demo

[seed_ispc_topo_demo.m](seed_ispc_topo_demo.m) — runs the function on a small example.

## Used by

- [Kafaraqgatri/ISPC-vismet](https://github.com/Kafaraqgatri/ISPC-vismet) — visual-metaphor EEG connectivity analysis built on top of this function.
