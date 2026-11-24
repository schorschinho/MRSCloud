Architecture
============

MRSCloud simulates the signal of each metabolite with a density-matrix
calculation (built on FID-A), averages over a spatial grid to account for the
slice profile of the RF pulses, and assembles the results into basis sets
(LCModel ``.BASIS`` files and an Osprey ``.mat``).

.. contents::
   :local:
   :depth: 2

Inputs
------

A run is described by three JSON files (and optionally a fourth), read with
the bundled ``jsonlab``:

``seqdef/<B0>_<Vendor>_<Localization>[-Editing]_<Implementation>_TE<n>.json``
   The sequence: field strength ``Bo``, ``vendor``, ``localization`` (PRESS,
   sLASER, STEAM), ``implementation`` (for example Stock, JHU, CMRR),
   ``mega_or_hadam`` (UnEdited, MEGA, HERMES, HERCULES), ``TE``, timing
   (``pulseTimings``, ``TE1`` or ``TM``), ``pulseOrder`` (``r`` refocusing,
   ``e`` editing), ``cohPWOrder`` (coherence order after each pulse, one more
   entry than pulses), the refocusing pulse (``refocWaveform``,
   ``refocDuration``, ``flipAngle``) and, for edited sequences,
   ``editTarget``, ``editFreqs``, ``editDurations``, ``editWaveform`` and
   ``editFlipAngle``. A single editing value is used for all sub-experiments.
   Adding a sequence means adding a JSON file; there is no per-sequence code.

``simoptions/*.json``
   Spatial grid (``voxelDimensions``, ``fieldOfView``, ``spatialPoints`` in cm
   and points), ``samples``, ``spectralWidth``, ``lineBroadening``,
   ``centreFreq`` and ``outputFile``. A single value for a grid parameter means
   an isotropic simulation.

``simoptions/metabsets/*.json``
   ``metablist``. Cr, CrCH2, H2O and NAA are always simulated in addition.

``mm_library/*.json`` (optional)
   A measured macromolecule spectrum. It is only added if field strength and
   echo time agree within 3 % with the simulation, and it must have the same
   number of points and spectral width.

Flow of a run
-------------

``run/run_simulations_cloud.m`` is the entry point::

   basis = run_simulations_cloud(save_dir, seqDefJSON, simOptsJSON, metabSetJSON [, mmJSON])

.. code-block:: text

   run_simulations_cloud
   |-- parseSequenceDefinition, parseSimOptions     JSON -> flat MRS_opt struct
   |-- for every metabolite:
   |     |-- setupSequences                         spin system, RF pulses, timings, propagators
   |     `-- sim_signals                            simulate, save <vendor>_<seq>_..._<metab>.mat
   |-- addMeasuredMM (optional)                     scale and add a measured MM function
   |-- fit_makeBasis (no MM)  -> exportBasis        LCModel .BASIS files and plots
   |-- fit_makeBasis (with MM/lipids)               Osprey BASIS_*.mat
   `-- zip the output folder

.. warning::

   ``run_simulations_cloud`` deletes all files in ``save_dir`` before it starts
   (and warns if there were any).

Set-up of one metabolite (``functions/setup/``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``setupSequences`` is a short orchestrator, calling in order:

================================  ==========================================
``loadSpinSystem``                spin system from FID-A, shifted by the carrier
``buildSpatialGrid``              x/y/z positions of the simulation grid
``loadRefocWaveform``             refocusing RF pulse (per-waveform constants)
``loadEditPulses``                editing pulses, shifted to their frequencies
``setupGradients``                slice-selection gradient strengths
``sim_Hamiltonian_mgs``           Hamiltonian and equilibrium density matrix
``computeTimings``                taus (pulse centres), delays, sub-echo times
``printSimulationSummary``        parameter summary in the command window
``computePropagators``            propagators of all RF pulses per position
================================  ==========================================

Propagators are calculated once per spatial position and then applied to the
density matrices (``apply_propagator_*``), which is what keeps the simulation
tractable.

Simulation of one metabolite (``functions/sim_signals.m``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Every sequence is a chain of phases separated by free evolution and coherence
pathway filters (``cohPWOrder``, consumed one entry at a time through
``cohPWIdx``):

1. ideal excitation, filter, first delay;
2. first refocusing pulse (PRESS and STEAM: one; sLASER: a pair), summed over the
   x positions;
3. first editing pulse (edited sequences), which splits the density matrix
   into one per sub-experiment;
4. second refocusing pulse(s), summed over the y positions;
5. second editing pulse (edited) or final filter and delay (unedited), then readout.

Sub-experiments are carried as cell arrays ``d{1..nSub}`` with ``nSub`` = 1
(UnEdited), 2 (MEGA) or 4 (HERMES/HERCULES); one small helper applies each
operation (evolve, filter, refocus, edit) to all of them. Edited sLASER exists in
two pulse orders: JHU (refoc-edit-refoc-refoc-refoc-edit) and CMRR
(edit-refoc-refoc-refoc-edit-refoc). The ``parfor`` loops run over the spatial
positions.

Results are scaled by the number of simulated positions and the ratio of voxel
to field of view, DC-corrected and saved as ``outA`` (UnEdited), ``outA``-``outB``
(MEGA) or ``outA``-``outD`` (HERMES/HERCULES).

Folders
-------

``run/``
   The entry point ``run_simulations_cloud``.

``functions/runner/``
   Helpers of the runner: ``parseSequenceDefinition``, ``parseSimOptions``,
   ``broadcastToN``, ``addMeasuredMM``, ``exportBasis``.

``functions/setup/``
   The steps of ``setupSequences`` (above).

``functions/sim/``
   Helpers of ``sim_signals``: ``numSubSpectra``, ``readoutSubSpectra``,
   ``finalizeSubSpectrum``, ``averageDensityMatrices``.

``functions/experim_funct/``
   Density-matrix machinery: Hamiltonian, coherence pathway filter, shaped-pulse
   propagators (``calc_shapedRF_propagator_*``) and their application
   (``apply_propagator``, with the named wrappers ``apply_propagator_refoc``,
   ``_exc`` and ``_edit``).

``functions/osprey_functions/``
   Basis-set assembly and export (``fit_makeBasis``, ``io_writelcmBASIS``,
   ``fit_plotBasis``, ...), taken from Osprey and adapted.

``functions/FID-A/``, ``functions/jsonlab-2.0/``
   Bundled third-party code. Avoid editing these.

``pulses/``
   RF waveforms referenced by name from the sequence definitions (git-ignored).

``legacy/``
   Retired code kept for reference (the old ``sim_signals_sLASER``, an autosave
   file, the VAPOR water suppression block, a variant of a propagator function).
   Not used.

``tests/``
   See :doc:`testing`.
