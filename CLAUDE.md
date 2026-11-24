# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

MRSCloud: MATLAB code that simulates 3T (and other field strength) MRS metabolite signals with a density-matrix/spin-system approach (built on FID-A) and assembles them into basis sets (LCModel `.BASIS` + Osprey `.mat`). See `README.txt` for the metabolite list and citations. Upstream: https://github.com/shui5/MRSCloud.

There is no build system or linter. Everything is run from MATLAB (an MCP MATLAB server is available: use `run_matlab_file` / `evaluate_matlab_code`).

## Running simulations / tests

Entry point is a single function:

```matlab
basis = run_simulations_cloud(save_dir, seqDefJSON, simOptsJSON, metabSetJSON [, mmJSON])
```

The "tests" in `tests/` are not assertion-based unit tests; each `test_*.m` is a script that calls `run_simulations_cloud` with one sequence definition, a simoptions file and a metabset (small set: `Cr-CrCH2-H2O-NAA.json`), writing to `tests/save_dir`. Run one by executing the file, e.g. `tests/test_3T_Philips_STEAM_Stock_TE9TM16.m`. They assume the repo lives at `fullfile(userpath, 'mrscloud')` and do `addpath(genpath(...))`.

Notes:
- `run_simulations_cloud` **deletes everything in `save_dir`** (`delete([save_dir '/*.*'])`) before simulating, then zips it into `outputFile`.
- `buildall_linux_SH.m` compiles `run_simulations_cloud.m` with `mcc` for the cloud deployment (hard-coded Linux paths; it is a leftover template with long commented-out notes). README says to remove FID-A and Gannet from the MATLAB path when using this repo's bundled copies.
- `simMRSDefault.json` and README steps 11–13 (`simMRS.json`, `load_parameters.m`) describe the older cloud interface; the current interface is the three JSON files below.

## Architecture

Inputs are three (optionally four) JSON files, parsed with the bundled `jsonlab` (`loadjson`):

1. **`seqdef/*.json`** — sequence definition, named `<B0>_<Vendor>_<Localization>[-Editing]_<Implementation>_TE<n>.json`. Fields: `Bo`, `vendor`, `localization` (PRESS/sLASER/STEAM/PRESS-MRSI), `implementation`, `TE`, one of `pulseTimings` / `TE1` / `TM` (STEAM requires `TM`), `pulseOrder` (`r` refocusing, `e` editing), `cohPWOrder` (coherence pathway), pulse waveform file names/durations/flip angles, `mega_or_hadam` (UnEdited/MEGA/HERMES/HERCULES) and, for edited sequences, `editTarget/editFreqs/editDurations/editWaveform/editFlipAngle` (scalars are broadcast to 2 or 4 sub-experiments). To add a sequence, add a new JSON here; `run_simulations_cloud.m` has no per-sequence code.
2. **`simoptions/*.json`** — spatial grid (`voxelDimensions`, `fieldOfView`, `spatialPoints`), `samples`, `spectralWidth`, `lineBroadening`, `centreFreq`, `outputFile`. Filenames encode these.
3. **`simoptions/metabsets/*.json`** — `metablist`. `Cr`, `CrCH2`, `H2O`, `NAA` are always added.
4. **`mm_library/*.json` (+ `.lcm`)** — optional measured macromolecule basis function; checked against Bo/TE/vendor/localization/implementation and only added if Bo/TE are within 3%.

Flow in `run/run_simulations_cloud.m`:
1. Parse JSON into a flat `MRS_opt` struct.
2. For each metabolite: `setupSequences` (`functions/`) loads `spinSystems` (from FID-A), shifts by `centreFreq`, builds the spatial grid and timings; then `sim_signals` simulates and saves `outA..outD` sub-spectra `.mat` files into `save_dir`. (`sim_signals_sLASER.m` is an older separate sLASER path; the dispatch `switch` in the runner is commented out and `sim_signals` is the one used. `sim_signals.m` also holds the MEGA-PRESS/MEGA-sLASER local functions.)
3. `fit_makeBasis` (`functions/osprey_functions`) collects the per-metabolite files into a basis struct (called twice: without MM for `.BASIS`, then with MM flag for the Osprey `.mat`), `io_writelcmBASIS` writes one `.BASIS` per sub-spectrum (off/on/diff1/sum for MEGA; a–d/diff1/diff2/sum for HERMES/HERCULES), `fit_plotBasis` saves plots, then everything is zipped.

Propagators: `functions/experim_funct/` has the shaped-RF propagator calculation/application for excitation, refocusing and editing pulses (`calc_shapedRF_propagator_*`, `apply_propagator_*`, `sim_Hamiltonian_mgs`). `calc_shapedRF_propagator_refoc_steve.m` is currently untracked work in progress.

Third-party code vendored in `functions/`: `FID-A` (simulation, RF, I/O, processing tools) and `jsonlab-2.0`. Avoid editing these unless necessary.

## Gotchas

- `.gitignore` excludes `*.pta`, `*.zip`, `pulses`, `save_dir`, `generate_waveform`, `manuscript`, `misc` — RF waveform files in `pulses/` (referenced by name from seqdef JSONs) exist locally but are not versioned; the folder is also needed on the path (`buildall_linux_SH.m` bundles it).
- Simulation time scales with the number of spatial points cubed and the spin-system size (Cystat, HCar, Lys are slow); use small spatial grids (e.g. 1-pt or 41-pt simoptions variants) and the 4-metabolite set when iterating.
