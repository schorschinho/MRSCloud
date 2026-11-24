# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

MRSCloud: MATLAB code that simulates 3T (and other field strength) MRS metabolite signals with a density-matrix/spin-system approach (built on FID-A) and assembles them into basis sets (LCModel `.BASIS` + Osprey `.mat`). See `README.txt` for the metabolite list and citations. Upstream: https://github.com/shui5/MRSCloud.

There is no build system or linter. Everything is run from MATLAB (an MCP MATLAB server is available: use `run_matlab_file` / `evaluate_matlab_code`; `check_matlab_code` is the linter). Developer docs (architecture, testing guide) are a Sphinx project in `docs/` (Read the Docs config in `.readthedocs.yaml`); build with `sphinx-build -b html docs docs/_build/html`.

## Running simulations

Entry point is a single function:

```matlab
basis = run_simulations_cloud(save_dir, seqDefJSON, simOptsJSON, metabSetJSON [, mmJSON])
```

- `run_simulations_cloud` **deletes everything in `save_dir`** (with a warning) before simulating, then zips it into `outputFile`. Use a temp folder (`tempname`).
- `buildall_linux_SH.m` compiles `run_simulations_cloud.m` with `mcc` for the cloud deployment (hard-coded Linux paths; it is a leftover template with long commented-out notes). README says to remove FID-A and Gannet from the MATLAB path when using this repo's bundled copies.
- `simMRSDefault.json` and README steps 11–13 (`simMRS.json`, `load_parameters.m`) describe the older cloud interface; the current interface is the JSON files below.

## Tests

Automated tests are `matlab.unittest` classes in `tests/`; run them from `tests/` (details in `docs/testing.rst`):

```matlab
runtests('testSeqDefs')          % seconds: static checks of every seqdef/*.json
runtests('testPhysics')          % seconds: peak positions, editing behaviour on stored baselines
runtests('testTimings')          % seconds: computeTimings unit tests, timing consistency of every seqdef
runtests('testPropagators')      % seconds: apply_propagator and its wrappers
runtests('testRunnerOutputs')    % minutes: .BASIS text and Osprey basis from the full runner (4 cases)
runtests('testRegression')       % ~14 min: FIDs of 9 sequences vs tests/baseline/*.mat (rel. tol. 1e-10)
```

- One sequence only: `runtests('testRegression','ParameterName','p_3T_Philips_PRESS_Stock_TE35')` (parameter names are the seqdef names made valid: `-` and `.` become `_`, prefixed `p_`).
- Do **not** `runtests('tests')`: it would also run the old manual `test_*.m` scripts (full-size simulations, no assertions).
- Any change to the simulation that is not meant to alter results must leave `testRegression` and `testRunnerOutputs` green. Regenerate baselines (`generateBaselines`, `generateRunnerBaselines`) only for deliberate physics changes, and say so in the commit message.
- After editing `regressionSequences.m` run `clear classes` (MATLAB caches test parameters), otherwise new sequences are silently not run.
- `testSeqDefs.KnownBroken` lists the two `PRESS-MRSI` definitions (unsupported for now).

## Architecture

Inputs are three (optionally four) JSON files, parsed with the bundled `jsonlab` (`loadjson`):

1. **`seqdef/*.json`** — sequence definition, named `<B0>_<Vendor>_<Localization>[-Editing]_<Implementation>_TE<n>.json`. Fields: `Bo`, `vendor`, `localization` (PRESS/sLASER/STEAM), `implementation`, `TE`, one of `pulseTimings` / `TE1` / `TM` (STEAM requires `TM`), `pulseOrder` (`r` refocusing, `e` editing), `cohPWOrder` (coherence order after each pulse, `numel(pulseOrder)+1` entries), pulse waveform file names/durations/flip angles, `mega_or_hadam` (UnEdited/MEGA/HERMES/HERCULES) and, for edited sequences, `editTarget/editFreqs/editDurations/editWaveform/editFlipAngle` (single values are broadcast to 2 or 4 sub-experiments). To add a sequence, add a new JSON here; there is no per-sequence code.
2. **`simoptions/*.json`** — spatial grid (`voxelDimensions`, `fieldOfView`, `spatialPoints`), `samples`, `spectralWidth`, `lineBroadening`, `centreFreq`, `outputFile`. `simoptions/test_3-3-3-...json` is the tiny grid used by the tests.
3. **`simoptions/metabsets/*.json`** — `metablist`. `Cr`, `CrCH2`, `H2O`, `NAA` are always added.
4. **`mm_library/*.json` (+ `.lcm`)** — optional measured macromolecule basis function; only added if Bo/TE are within 3% and it has the same number of points and spectral width as the simulation (no resampling).

Flow (see `docs/architecture.rst`):
1. `run/run_simulations_cloud.m` parses the JSON (`functions/runner/parseSequenceDefinition`, `parseSimOptions`) into a flat `MRS_opt` struct.
2. For each metabolite, `setupSequences` (an orchestrator over `functions/setup/*`: spin system, spatial grid, RF pulses, gradients, Hamiltonian, `computeTimings`, `computePropagators`) prepares `MRS_opt`; then `sim_signals` simulates and saves a `.mat` with the sub-spectra `outA` (UnEdited), `outA..outB` (MEGA) or `outA..outD` (HERMES/HERCULES) into `save_dir`.
3. `sim_signals` is a chain of phases (excitation, first refocusing, first editing, second refocusing, second editing/readout) with the coherence pathway filters taken from `cohPWOrder` through the running index `cohPWIdx`. Sub-experiments are cell arrays `d{1..nSub}`; helpers in `functions/sim/`. Edited sLASER has two pulse orders: JHU (r-e-r-r-r-e) and CMRR (e-r-r-r-e-r).
4. `fit_makeBasis` (`functions/osprey_functions`) collects the per-metabolite files into a basis struct (called twice: without MM for `.BASIS`, then with MM flag for the Osprey `.mat`, which it also saves in the folder), `exportBasis` writes one `.BASIS` per sub-spectrum (off/on/diff1/sum for MEGA; a–d/diff1/diff2/sum for HERMES/HERCULES) and plots, then everything is zipped.

Propagators: `functions/experim_funct/` has the shaped-RF propagator calculation/application (`calc_shapedRF_propagator_{refoc,exc,edit}` genuinely differ — `_exc` is unused by the current sequences; `apply_propagator` applies a propagator and `apply_propagator_{refoc,exc,edit}` are thin named wrappers around it — plus `sim_Hamiltonian_mgs`, `sim_apply_pfilter`).

Retired code is in `legacy/` (not on any code path). Third-party code vendored in `functions/`: `FID-A` and `jsonlab-2.0`; avoid editing these.

## Gotchas

- `.gitignore` excludes `*.pta`, `*.zip`, `pulses`, `save_dir`, `generate_waveform`, `manuscript`, `misc` — RF waveform files in `pulses/` (referenced by name from seqdef JSONs) exist locally but are not versioned; a fresh clone cannot run the regression tests without them. `buildall_linux_SH.m` bundles that folder.
- Simulation time scales with the number of spatial points cubed and the spin-system size (Cystat, HCar, Lys are slow); use small spatial grids (the test simoptions or 1-pt variants) and the 4-metabolite set when iterating.
- STEAM applies the mixing-time delay (`delays(2)`) after the second 90; JHU edited sLASER baselines have no independent reference (they only guard against changes).
- The git working copies use LF with `autocrlf`; the "LF will be replaced by CRLF" warnings are harmless.
