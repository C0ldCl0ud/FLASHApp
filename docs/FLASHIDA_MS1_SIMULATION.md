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


## M2: comparing native FLASHIda decisions with TDP inclusion targets

M2 is a shared analysis result in the acquisition page. It runs after a
successful M1 analysis and can be repeated independently with different
comparison parameters. It does not launch acquisition, replay, or
deconvolution again. M1 remains successful if an M2 log is missing.

### Data sources and scope

- Simulation: the experiment-bound `commands.tsv` from the full replay;
  only MS2 requests with disposition `unfulfilled` count. Survey echoes,
  AGC acknowledgements and MS3 requests do not count.
- Instrument: the newly created native log folder for each RAW name,
  determined by the difference before and after the instrument worker call.
  `scan_commands.tsv` supplies native mono_mass, charge, CV and tracking
  IDs; `scan_results.tsv` supplies parent survey RT (or returned MS2 RT
  when the parent RT is unavailable) and evidence of returned MS2 scans.
  `identification.tsv` supplies logged scan-level identifications. These
  are not an independent FDR-validated identification analysis.
- Both sources use the M1 inclusion-list details, preserving CV and
  consensus/feature identity, neutral mass, charge, scheduling window
  and all selection reasons. Only CVs present in that acquisition's
  deconvolution manifest and baseline acquisition method are compared.
  Unknown CVs are excluded; they are not assigned an invented voltage.
  Native replay v1 remains single-CV; M3 is still required for multi-CV replay.
- Automatically associated logs must come from an untargeted baseline
  (method targeting=none). Targeted acquisitions are not independent
  baselines. Missing/ambiguous logs are reported, not counted as no hits.

### Matching and interpretation

Defaults: 10 ppm neutral-mass tolerance, RT within the target's existing
scheduled window (no extra margin), exact numeric FAIMS CV (six decimal
places), any logged charge when target charge=-1. Positive target charges
require a corresponding logged charge for a confirmed match. No isotope
shift correction is assumed. Commands outside an enabled M1 RT filter
are separately counted as out of scope. The defaults are configurable
matching choices, not experimentally validated error bounds.

A unique native-neutral-mass match is confirmed at the target level.
Multiple compatible targets are ambiguous. Older replay commands lack
mass and charge; hypothetical positive charge states 1..100 (configurable)
can produce possible m/z matches, but these never count as confirmed,
nor does an absence of an m/z candidate prove an IDA-only feature.
An isolation m/z converted using a logged charge is also tentative
when no native monoisotopic mass was logged.

Report unique inclusion target coverage per acquisition and the union
across acquisitions, not the sum of repeated commands. Selection reasons
may overlap. The confirmed fraction is a lower bound, especially for
older logs and partially available experiments. "Not matched" means
no compatible confirmed command in the supplied logs, not proof of
biological absence. Native precursor IDs are grouped separately.
When replay lacks these IDs, native-mass commands can be grouped
descriptively by CV, ppm and a 30-second RT span anchored at the first
command; these are inferred groups, not unique proteoform identities.

Each attempt is retained under
`<analysis>/comparisons/<attempt>/`, with comparison_summary.json,
experiment_target_coverage.tsv and per-acquisition command_matches.tsv,
target_coverage.tsv and ida_precursor_groups.tsv. The summary records
matching settings, per-run inputs (SHA-256), coverage and reasons.

### Existing logs and standalone use

Update FLASHApp to `feature/ida_target_comparison`; the thesis checkout
remains on `feature/flexible_ms1_workflow`. For confirmed replay comparisons,
use the updated standalone simulator from FlashIDA
`feature/ida_target_comparison`. Its Windows CI builds and exports the
managed executable; keep the already compatible native OpenMS.dll and
shared data. Old logs remain readable for tentative m/z comparison.

A historical comparison that is not associated with an M1 experiment
can be run explicitly from the FLASHApp repository, using the combined
seven-column inclusion_list.tsv (or the details TSV, preferred):

    python -m src.flashida_comparison \
      --source simulation --log /path/to/commands.tsv \
      --inclusion /path/to/inclusion_list.tsv \
      --cv -40 --out /path/to/new_comparison

For instrument logs, use `--source instrument --log /path/to/native_run_folder`.
Specify the actual observed CV(s), repeating --cv for multiple values.
For a filtered M1 analysis, pass --analysis-rt-range MIN MAX (minutes).
Manual comparisons rely on the caller to choose the correct corresponding
untargeted run and inclusion list; they do not prove provenance automatically.

Simulation cannot acquire or identify MS2 spectra. Real instrument
integration and log schema compatibility still require a physical
acceptance test. M2 does not perform targeted MS2 acquisition (M4).


## M3: Multi-FAIMS replay

Update all three repositories to feature/multi_faims_simulation (based on
the M1/M2 branches). Use the updated standalone simulator executable from
the FlashIDA Windows CI artifact; preserve the compatible native OpenMS.dll.

In FLASHIda Acquisition / Simulation, leave the Replay CV filter (V) blank
for each RAW/mzML file to replay every recorded MS1 spectrum in original order.
Existing numeric entries remain explicit single-CV filters. Select the FAIMS
replay mode:

- recorded-cv (default): route each spectrum to one persistent native engine
  per observed CV. The original method is retained; per-route effective methods
  set the CV list to that CV (empty for unannotated scans), disable CV skipping,
  and use separate native log folders. There is no shared cross-CV exclusion or
  adaptive CV scheduler state in this mode.
- native-cycle: use one native engine and the authored method CV list. The
  requested survey CV must agree with the recorded scan at every step.
  Divergence fails with the scan sequence and both voltages. This is not a
  resampling or scan-reordering mode.

A replay-plan.json is published before the consumer starts. The producer
reuses centroided CV caches but maps each original MS1 spectrum to its
verified cached identity, restoring the original interleaved order. The
consumer logs command CV, source CV, FAIMS enabled flags, original scan number,
route and native tracking ID. Tracking IDs are route-namespaced in recorded
mode. Completion requires matching producer and native counts, and a lockstep
audit of each published scan and survey echo (including CV and RT).
replay-consumer.json is required for new runs. Missing annotations and 0 V
are not conflated. Scan-limited tests remain ineligible for automatic M1.

M1 continues analyzing the complete original input files with CV-stratified
offline processing. A deliberately selected single-CV replay is labeled as a
subset, even if it is not scan-limited; M2 uses only audited replayed CVs
intersected with the M1 CV manifests. Historical single-CV logs retain the
legacy method-based comparison fallback. Unannotated CV targets remain
excluded from M2. Comparison results include coverage by CV and replay mode.

The standalone Windows regression tests use fake native engines. Physical
multi-CV RAW and native multi-instance support with the user's exact DLL
remain local acceptance checks. No MS2 spectra are manufactured, and M4
remains separate.


## M4: sample-specific targeted MS2 acquisition

FLASHApp branch: feature/targeted_ms2_workflow (includes M1, M2, M3, M5).
The thesis and FlashIDA repositories remain on feature/multi_faims_simulation.
M4 consumes existing scientific M1 artifacts; no new native DLL or statistical
algorithm is required.

### Selection policy and sample/CV injection

Open Targeted MS2 acquisition under a completed TDP analysis, then Open MS2
preparation and review. The planner uses the master inclusion details, original
sample/condition design and CV-specific partial-consensus membership (singleton
CVs use the original feature). It does not infer presence from filenames, redo
differential testing, or treat an unmeasured CV as biological absence.

Defaults:
- All three selection reasons enabled.
- Conditional: only the condition detected in every contrasted replicate and
  absent from every replicate of the other condition. Can instead request only
  detected samples, or all samples measured in that CV.
- Differential abundance: both contrasted conditions. Optional higher-abundance
  side only (the sign of the original A/B log2FC), or all measured samples.
- Quality-only: all measured samples, or only those with detected features.
- Conditional and differential scope gates also restrict multiply-tagged quality
  targets; disabling a selection reason does not bypass its scope restriction.
  Multiple contrasts contribute a union within a reason and both scope gates
  must pass if a target has both reasons.
- Original master RT windows by default; optional sample-specific original
  apex with the M1 margin when detected, master-window fallback otherwise.
- Priority is the maximum among enabled selection reasons when original M1
  priority settings are available. No change to master selection or inference.
- Strict inclusion (no unrelated native IDA targets) is default. Non-strict
  permits native background selection.
- Optional per-injection manual exclusions and editable fresh RAW names.

Native FLASHIda accepts one five-column inclusion file (mass, charge, rt_start,
rt_end, priority) without a CV column, as documented by its method schema.
Therefore M4 creates a separate targeted injection per selected biological
sample and measured numeric CV. For 8 samples and 3 measured CVs this could
be 24 injections; deselect sample/CV pairs as needed. Empty lists cannot be
launched. Unannotated CV targets are not exported. A 0 V annotated group is
distinct from an unannotated group.

Choose an operator-validated FLASHIda MS2 template JSON. The generated method
inherits instrument-specific scan, fragmentation and identification settings;
it sets targeting=inclusion, strict_inclusion according to the policy,
files.inclusion_list to an absolute path, clears target_logs, sets a single CV
and max_cv_skip=0, and gives each injection a separate log folder.
The template is not modified. Duration (minutes), selected mass bounds,
precursor capacity and the bundled schema are checked; actual installed
instrument/native compatibility still needs validation.

### Operator workflow (Windows instrument PC)

1. Complete managed MS1 acquisition and M1 analysis in Instrument mode.
   The existing MS1 watcher launches Flash.exe with the operator-selected
   method; it does not itself enforce survey-only acquisition. Use a validated
   appropriate MS1-stage method or baseline IDA method depending on the intended
   experiment. M2 needs native IDA decisions; conventional survey-only data
   do not have those decisions.
2. Select the completed analysis, configure policies, review the proposed
   sample/CV rows and optionally exclude individual targets. Use new RAW names,
   not the MS1 filenames. Generate the review bundle.
3. In Xcalibur create the corresponding fresh sequence, with the appropriate
   sample positions, LC gradient, injection volumes, and instrument methods.
   Save the .sld in the configured RAW output folder. The newest sequence must
   contain exactly the reviewed names, once each. No additional blanks/wash
   rows are currently supported in this strict queue.
4. Review the generated native methods and target files, confirm the operator
   checkbox and arm the targeted FLASHIda acquisition. Wait for the workflow log
   to report that it is watching the folder, then start the Xcalibur sequence.
   FLASHApp does not create, start or stop Xcalibur sequences.
5. The separate MS2 worker watches for fresh RAW files, launches Flash.exe for
   each reviewed name with its frozen method, and finishes when the queue
   completes or a run fails. The workspace acquisition lock excludes concurrent
   MS1, simulation or analysis jobs. The approved sequence hash, method and
   inclusion-list hashes are checked again before each native launch.
   A changed sequence (including an automatic Xcalibur rewrite) fails explicitly.
6. Review acquisition-result.json, RAW paths/fingerprints, returned MS2 evidence
   and native logged identifications when available. Missing log evidence is
   unavailable, not zero. File size/mtime stability is a safeguard, not a
   vendor-level completion guarantee. The native scan-level identification
   log is not a new FDR-validated offline identification analysis.

Stopping FLASHApp is not an instrument emergency stop or Xcalibur stop.
Stop the instrument/sequence separately as appropriate. For a failed or
cancelled queue, inspect the partial state, then prepare a new bundle with
remaining injections selected and fresh filenames. No automatic reacquisition
or resume is performed. The parent MS1 state and analysis remain untouched.

### Artifacts and simulation

Each prepared bundle is under
<analysis>/targeted_ms2/<bundle-id>/targeted-plan.json with per-injection
inclusion.tsv, selected_targets.tsv, selection_audit.tsv, method.json,
native_logs/ and (when run) evaluation/. The manifest records policies,
SHA-256 input and artifact hashes, sample/CV mapping and target counts.
The review ZIP is not a relocatable executable method package: regenerate
on the instrument PC or explicitly remap and validate absolute paths.

Simulation supports the same target-preparation UI and exports, but never
arms physical acquisition or invents tandem spectra. Real instrument arming
is restricted to Windows Instrument mode. Physical sample mapping, instrument
method, LC compatibility, actual native execution and safe Xcalibur handoff
require a local acceptance run before production use.
