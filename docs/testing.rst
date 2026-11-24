Testing
=======

The automated tests live in ``tests/`` and use the MATLAB unit-testing
framework (``matlab.unittest``). Their purpose is to make refactoring safe:
they check that the simulation output does not change unless you meant it to.

.. contents::
   :local:
   :depth: 2

Quick start
-----------

From the repository root, in MATLAB:

.. code-block:: matlab

   cd tests

   % Fast checks (seconds): no simulation is run
   runtests('testSeqDefs')
   runtests('testPhysics')
   runtests('testTimings')
   runtests('testPropagators')

   % Full regression check (~14 minutes, runs 9 simulations)
   runtests('testRegression')

   % Everything above
   runtests({'testSeqDefs', 'testPhysics', 'testTimings', 'testPropagators', 'testRunnerOutputs', 'testRegression'})

Do **not** call ``runtests('tests')`` on the whole folder. It would also pick up
the old ``test_*.m`` scripts, which are manual full-size simulations (41 x 41 x
41 spatial points) rather than automated tests.

Requirements
~~~~~~~~~~~~

* MATLAB with the class-based unit-testing framework. The suites were
  developed and run on R2022a; older releases have not been tried. The
  simulation uses ``parfor``: with the Parallel Computing Toolbox MATLAB starts
  a local pool the first time you run a simulation, without it the loops run
  serially (and the regression suite takes correspondingly longer).
* The RF waveform files in ``pulses/``. This folder is listed in
  ``.gitignore``, so a fresh clone does not contain it. ``testSeqDefs`` skips
  its waveform check if the folder is missing, but ``testRegression`` cannot
  run without it.

Overview of the test suites
---------------------------

.. list-table::
   :header-rows: 1
   :widths: 22 12 66

   * - File
     - Runtime
     - What it checks
   * - ``testSeqDefs.m``
     - seconds
     - Every ``seqdef/*.json`` has the required fields, ``cohPWOrder`` has one
       more entry than ``pulseOrder``, edited sequences carry all editing
       fields (and unedited ones have no editing pulses), timing information
       is present, and the refocusing waveform exists in ``pulses/``.
   * - ``testPhysics.m``
     - seconds
     - Uses the stored baseline FIDs (no simulation): FIDs are finite and
       decay; NAA, Cr, CrCH2 and water peaks sit at their expected chemical
       shifts (within 0.05 ppm); MEGA editing leaves Cr and water untouched
       but changes NAA; edited sequences produce 2 (MEGA) or 4
       (HERMES/HERCULES) sub-spectra.
   * - ``testTimings.m``
     - seconds
     - Unit tests of ``computeTimings`` (exact taus and delays for PRESS, STEAM and
       MEGA-PRESS; an error when a pulse does not fit), plus a data-driven check of
       every ``seqdef/*.json``: no negative delays, and taus and delays plus pulse
       durations add up to the echo time.
   * - ``testPropagators.m``
     - seconds
     - Unit tests of ``apply_propagator`` on a small hand-made system (applies
       ``Q' * d * Q``, identity leaves the density matrix unchanged, trace and norm
       are preserved) and that the ``apply_propagator_refoc/exc/edit`` wrappers give
       the same result.
   * - ``testRegression.m``
     - ~14 min
     - Runs ``run_simulations_cloud`` for each sequence listed in
       ``regressionSequences.m`` and compares the per-metabolite FIDs with the
       golden baseline in ``tests/baseline/`` (relative error <= 1e-10).
   * - ``testRunnerOutputs.m``
     - a few min
     - Runs the complete ``run_simulations_cloud`` for the cases in
       ``runnerCases.m`` (unedited, MEGA, HERCULES, and a 7 T sLASER with a
       measured macromolecule function) and compares what it writes: the
       LCModel ``.BASIS`` files (exact text) and the Osprey ``BASIS``
       structure (relative error <= 1e-10) against ``tests/baseline_runner/``.
       This covers ``fit_makeBasis``, ``exportBasis`` and ``addMeasuredMM``,
       which ``testRegression`` does not reach.

Reading the results
~~~~~~~~~~~~~~~~~~~

``runtests`` prints one dot per passing test. A *filtered* test (for example the
PRESS-MRSI definitions in ``testSeqDefs``) is deliberately skipped and is not a
failure. For a compact summary:

.. code-block:: matlab

   r = runtests('testSeqDefs');
   fprintf('passed %d failed %d incomplete %d\n', ...
       sum([r.Passed]), sum([r.Failed]), sum([r.Incomplete]));

How the regression test works
-----------------------------

``testRegression`` simulates each baseline sequence with a deliberately tiny
setup so that it finishes in about 1.5 minutes per sequence:

* simulation options: ``simoptions/test_3-3-3-cm_3-3-3-pts_1024-dpts_2000-hz.json``
  (3 x 3 x 3 spatial points, 1024 samples, 2000 Hz; returned by
  ``regressionSimOptions.m``),
* metabolites: ``simoptions/metabsets/Cr-CrCH2-H2O-NAA.json`` (the four
  metabolites that are always simulated),
* output goes to a temporary folder (``tempname``) that is deleted afterwards.

Because the spatial grid is so coarse, the baselines are **not** physically
accurate. They are only meant to detect *changes*.

The sequences covered are listed in ``tests/regressionSequences.m``. They were
chosen so that every localization (PRESS, STEAM, sLASER) and every editing
scheme (UnEdited, MEGA, HERMES, HERCULES) goes through the code, including
MEGA-sLASER with the CMRR implementation and HERCULES-sLASER with the JHU
implementation (a different pulse order; its baseline has no independent
reference, it only guards against changes).

A failing regression test reports the metabolite, sub-spectrum and relative
error, for example ``NAA/outB deviates from baseline (rel. error 3.2e-04)``.

If a regression test fails
~~~~~~~~~~~~~~~~~~~~~~~~~~

1. Did you intend to change the simulated signal (physics, timing, pulse
   shapes)? If not, the change introduced a bug. Fix the code, not the
   baseline.
2. If the change *is* intended, regenerate the affected baselines (below) and
   describe the reason in the commit message.
3. Tiny differences (around 1e-12) can occur because ``parfor`` changes the
   order of floating-point sums. The tolerance of 1e-10 allows for that.

Regenerating baselines
----------------------

Only do this on code that you trust, and review the change before committing.

.. code-block:: matlab

   cd tests
   generateBaselines()                                      % all sequences
   generateBaselines('3T_Philips_PRESS_Stock_TE35')         % one sequence
   generateBaselines({'3T_Philips_PRESS_Stock_TE35', ...    % several
                      '3T_Philips_STEAM_Stock_TE9TM16'})

The names are the file names in ``seqdef/`` without ``.json``. Each call
overwrites ``tests/baseline/<name>.mat``.

The baselines of ``testRunnerOutputs`` are regenerated the same way with
``generateRunnerBaselines()`` (optionally with a list of case names from
``runnerCases.m``); they are stored in ``tests/baseline_runner/``. Note that
these files are large (0.4 to 3.4 MB each, 6.8 MB in total).

Adding a sequence to the regression suite
-----------------------------------------

1. Add the ``seqdef`` name (without ``.json``) to ``tests/regressionSequences.m``.
2. Run ``generateBaselines('<name>')``.
3. Commit the new ``tests/baseline/<name>.mat``.

``testRegression`` and ``testPhysics`` pick the new sequence up from
``regressionSequences.m`` (``testPhysics`` only checks the baselines it names
explicitly, so add a line there if the new case needs physics checks).

Known exclusions in ``testSeqDefs``
-----------------------------------

``testSeqDefs.KnownBroken`` lists definitions that are deliberately skipped. At
present these are the two ``3T_Philips_PRESS-MRSI_*`` files, which are not
supported yet. Remove an entry from that list when you fix the definition, so
the test starts covering it.

Pitfalls
--------

* **Stale test parameters.** MATLAB caches class-based test parameters within a
  session. After editing ``regressionSequences.m`` run ``clear classes`` (or
  restart MATLAB) before ``runtests``, otherwise new sequences are silently not
  run.
* **Missing waveforms.** ``pulses/*.pta`` are git-ignored. If
  ``testRegression`` fails immediately with a file-not-found error, copy the
  waveform folder into the repository first.
* **The runner deletes its output folder.** ``run_simulations_cloud`` wipes
  ``save_dir`` before simulating. The tests always use temporary folders; do the
  same in your own scripts.
* **Parallel pool start-up.** The first simulation of a session is slower
  because MATLAB starts the parallel pool.

File reference
--------------

``tests/testSeqDefs.m``
   Static checks of all sequence definitions.

``tests/testPhysics.m``
   Physical sanity checks on the baseline FIDs.

``tests/testRegression.m``
   Compares fresh simulations with the baselines.

``tests/generateBaselines.m``
   Creates or refreshes the baselines.

``tests/regressionSequences.m``
   The list of sequence definitions covered by the regression suite.

``tests/regressionSimOptions.m``
   Name of the simulation-options file used by the regression suite.

``tests/testPropagators.m``
   Unit tests of the propagator application.

``tests/testTimings.m``
   Unit tests of the timing calculation and consistency of all sequence definitions.

``tests/testRunnerOutputs.m``
   Compares the basis sets written by the full runner with the baselines.

``tests/generateRunnerBaselines.m``, ``tests/runnerCases.m``, ``tests/captureRunnerOutputs.m``
   Create the runner baselines, list their cases, and run the runner to collect
   its ``.BASIS`` and Osprey outputs.

``tests/baseline_runner/*.mat``
   Golden basis-set outputs (one file per case).

``tests/collectSimulatedFids.m``
   Collects the per-metabolite FIDs from a simulation output folder.

``tests/baseline/*.mat``
   Golden reference FIDs (one file per sequence).

``tests/test_*.m``
   Legacy manual scripts that run one full-size simulation each and write to a
   temporary folder. They contain no assertions.

Building these docs
-------------------

The documentation is a standard Sphinx project, ready for Read the Docs
(``.readthedocs.yaml`` at the repository root). To build it locally:

.. code-block:: bash

   pip install -r docs/requirements.txt
   sphinx-build -b html docs docs/_build/html
