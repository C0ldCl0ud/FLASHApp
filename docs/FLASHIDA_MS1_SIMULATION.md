# FLASHIda Acquisition — instrument or offline MS1 simulation

The hidden local developer FLASHIda → Acquisition page now offers an
**Instrument / Simulation** selector rather than a separate simulation page.

- **Instrument** preserves the existing Thermo/Xcalibur raw-file watcher and
  launches the real instrument Flash.exe.
- **Simulation** reads precollected MS1-only RAW or mzML files and launches the
  standalone Windows Flash.Simulator.exe. It NEVER controls the instrument.

Changing modes is disabled while either backend is running.

## Simulation: files and experimental design together

Choose the folder containing the precollected MS1 files and select which files
to add to the simulation acquisition table. Each file has its own editable row:

| Column | Meaning |
| --- | --- |
| MS1 RAW/mzML file | Absolute source path, no Streamlit upload/copy |
| Sample ID | Biological sample identity |
| Condition | Experiment group, e.g. acetate or glucose |
| Bio. replicate | Positive ID unique between biological samples |
| FAIMS CV (V) | Compensation voltage to replay, e.g. -40 |

The source and contrast tables are edited inside a **single Streamlit form**.
Type all annotations and click **Save acquisition design** once. The page does
not rerun or rewrite the table after each cell edit; this avoids losing the
first value to Streamlit's stale edit state. Save the draft before clicking
other acquisition actions such as Add files or Run simulation.

All rows are saved with the acquisition configuration, not in a later
disconnected form. Different files of the same biological sample can retain
the same sample/replicate combination, as technical injections.

The optional **Apply E. coli AA–GD assignments** button explicitly maps
AA–AD to acetate replicates 1–4 and GA–GD to glucose replicates 5–8.
File suffixes are not interpreted unless you click it. Other conditions and
samples may be entered manually.

Use the adjacent **Differential-abundance contrasts** table to define
contrast ID, condition A and condition B. The convenience action adds
glucose_vs_acetate = glucose vs acetate. Each contrast requires at least
two biological replicates in both conditions. A one-file simulator test can
produce a valid draft design without any contrasts.

This editable configuration is persisted in the workspace file
flashida-ms1-simulation/simulation-plan.json. It is also the input to the
simulator worker: you cannot accidentally run a different file list than the
one used to generate the statistical design.

## Exported design and contrasts

Click **Save experimental design**. FLASHApp uses the existing thesis package
tdp_experiment_design to build and validate:

  <workspace>/flashida-ms1-simulation/experimental_design/design.tsv
  <workspace>/flashida-ms1-simulation/experimental_design/run_metadata.tsv
  <workspace>/flashida-ms1-simulation/experimental_design/contrast.tsv
  <workspace>/flashida-ms1-simulation/experimental_design/simulation_plan.json

The OpenMS design contains only the selected MS1 sources, with each
acquisition's Sample, MSstats_Condition and MSstats_BioReplicate. The separate
run metadata holds the original source file and FAIMS CV.

Important: RAW-only acquisitions have expected mzML paths marked pending.
These must be replaced by real converted mzML paths before the normal
FLASHDeconv → FLASHQuant alignment → differential-abundance workflow.
The saved contrast.tsv has the same required columns as that workflow,
and is header-only for a draft without contrasts.

## Running the replay

Select the standalone simulator executable, baseline method JSON, thesis
project location and WSL conda environment in Simulator configuration.
Click **Run MS1 simulation**. This validates and saves the design again,
then replays every selected source sequentially, recording its condition,
sample and replicate in the corresponding simulation.json.

The run folder includes commands.tsv (MS2 requests), replay_log.tsv,
consumer_status.json, producer.log, consumer.log and method.json.
The output root also contains a batch manifest mapping source files and
experimental-design rows to the individual result folders.

These MS2 requests remain unfulfilled: the original files have MS1 spectra
only, and the simulator does not create fragments or identifications.
Evaluation against the subsequent inclusion list is manual at this stage.

## Reuse our already installed WSL FLASHApp

In the existing WSL terminal:

    conda activate flashapp-ms1
    cd ~/openms-development/FLASHApp
    git fetch origin
    git switch feature/flashida-ms1-simulation
    git pull --ff-only
    python -m streamlit run app.py local

Open http://localhost:8501 and unlock developer mode.

Known local paths:

- MS1 folder: /mnt/c/Users/langm/PycharmProjects/TDP_master_thesis/data
- Windows simulator: /mnt/c/dev/FlashIDA/src/Flash.Simulator/bin/x64/Debug/Flash.Simulator.exe
- Baseline method: /mnt/c/flashida_sim/method_cv_m40.json
- Thesis project: /mnt/c/Users/langm/PycharmProjects/TDP_master_thesis
- WSL conda environment: openms-experiments
- FAIMS CV for AA test: -40
- Scan limit for first test: 100
- Replay output: /mnt/c/flashida_sim/flashapp_runs

The Windows .NET simulator must retain the compatible OpenMS.dll and its
native dependencies. Results must be stored on a Windows-mounted drive under
/mnt/c or equivalent, so WSL and Windows share the same directory.

## Current scope and limitations

- Real instrument execution remains isolated from simulation; both modes now use the same experimental-design editor.
- This milestone supports baseline FLASHIda targeting only, not inclusion-list
  guided replay or artificial MS2 fragmentation.
- A batch currently shares one method JSON, while FAIMS CV is specified per
  file. Ensure the method's CV matches each source.
- Windows/WSL integration tests and protocol tests run in CI; an actual
  end-to-end click-through still requires a test in the installed FLASHApp.
- No automated evaluation or statistical analysis is performed by the
  acquisition page. The generated design and contrasts feed those next stages.

## Shared experimental design (M5)

Instrument and Simulation both render the same sample/replicate/condition/CV
and optional contrast editor. The instrument run queue remains the source
of truth for expected RAW filenames and per-run methods. Its design is
projected from that queue; you can annotate future RAW files before they
exist. Save the design explicitly after editing or changing the queue.

- Reordering a run or changing its method preserves its annotations.
- Renaming a run creates a blank design row; removed runs are not displayed.
- Switching modes does not mix experiment data. The existing simulation plan
  remains unchanged; instrument annotations are stored separately as
  acquisition-plan.json in the FLASHIda instrument workflow directory.
- Contrast validation uses the same rules in both modes. The instrument
  design checks planned paths without requiring their RAW files to exist.
- Existing instrument-only IDA operation still works without a design.
  The instrument design is preparation for subsequent TDP integration,
  not a request to execute any new acquisition or analysis step.

To test this branch in the existing WSL environment, switch to
feature/shared_acquisition instead of feature/flashida-ms1-simulation.
Use a test workspace for instrument configuration; do not start a real
instrument run simply to test the editor.


## Common experiment controller (M5)

Both acquisition modes use `src/flashida_controller.py` to snapshot the
design, assign an experiment ID, track per-acquisition state, and determine
whether all planned acquisitions completed. The common progress panel
reads the workspace-local experiment-state.json; backend logs and simulator
batch manifests remain available. On a new launch, the previous snapshot
is moved into experiment-history. Interrupted workers are displayed as
interrupted (or cancelled if the workflow log confirms cancellation);
they are not considered successful. AcquisitionSession coordinates launch
and stop across the two modes in the same workspace.

For an instrument experiment, configure the RAW output folder and per-run
methods, annotate the acquisition queue, save the design, and enable
**Managed MS1 experiment**. The instrument worker watches the external
sequence as before, but ends after every planned run succeeds or on a
failure. Existing RAW files are not treated as fresh acquisitions: a
managed experiment with pre-existing planned RAW files fails without
starting a new FLASHIda run. Leaving the option unchecked preserves the
continuous legacy IDA watcher and does not require a valid biological
design. The managed option does not change the instrument method or
submit an Xcalibur sequence. Choose the appropriate method independently.

The controller records the planned analysis stages from the design.
No contrasts means no differential-abundance stage. Scan-limited replays,
legacy IDA sessions, failed, cancelled and interrupted runs are not
eligible for the M1 handoff. The handoff only indicates that the
acquisition worker finished; it does not certify RAW file closure,
conversion, CV completeness or instrument method suitability. M1 must
verify those prerequisites before launching analysis.

No TDP analysis, MS2 scheduling or instrument sequence submission is
performed by the controller. Multi-CV support is still M3.

Run the lightweight tests:

    python -m pytest -q tests/test_flashida_controller.py tests/test_flashida_experiment.py tests/test_flashida_simulation.py


## M1: automatic TDP analysis and reanalysis

The M1 implementation is on FLASHApp `feature/tdp_workflow_integration`,
with thesis `feature/flexible_ms1_workflow`. Update both existing checkouts:

    conda activate openms-experiments
    cd /mnt/c/Users/langm/PycharmProjects/TDP_master_thesis
    git fetch origin
    git switch feature/flexible_ms1_workflow
    git pull --ff-only
    python -m pip install --no-deps -e .

    conda activate flashapp-ms1
    cd ~/openms-development/FLASHApp
    git fetch origin
    git switch feature/tdp_workflow_integration
    git pull --ff-only
    python -m streamlit run app.py local

The shared TDP analysis settings section applies to either mode. Set the
WSL project path, the scientific conda environment, and native executable
paths (including the partial-consensus FLASHQuant detector). The simulator
still has its own existing replay configuration. Both use the thesis
project's .cache/data directory for compatible conversion artifacts.

Default mode is acquisition and analysis. Select acquisition only if desired;
after a successful full managed acquisition, use Run / rerun analysis only
to analyze the same experiment with updated settings. Historical successful
experiments are selectable. Full replay is required; a scan-limited test
cannot automatically start TDP. Legacy continuous instrument IDA is excluded.
For managed instrument experiments, a short RAW size/mtime stability check
is not a vendor-level guarantee that the files have closed; this needs
real-instrument validation under M4.

Each analysis attempt has an independent directory under
<acquisition-workflow>/analysis/<experiment-id>/<attempt-id> with
analysis-job.json, launch.json, analysis-manifest.json, experimental_design/,
deconv/, alignment/, optional differential_abundance/, and inclusion_list/.
The result panel shows stages, per-CV target counts, skipped contrasts,
preview rows and downloads. Failed/cancelled attempts retain their partial
outputs. Compatible cached mzMLs are reused, but deconvolution/quantification
are rerun for each new attempt. The original acquisition record is preserved.

No contrasts means quality-only inclusion lists; single-run CV groups use
original features rather than fabricated consensus. Actual multi-CV native
simulation replay remains M3; targeted MS2 acquisition remains M4.
