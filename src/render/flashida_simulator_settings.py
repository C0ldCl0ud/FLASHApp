"""Persist simulator configuration independently of widget lifecycle."""
import hashlib
from pathlib import Path

import streamlit as st

from src.flashida_simulation import is_wsl, preparation_timeout_minutes, DEFAULT_PREPARATION_TIMEOUT_MINUTES


def settings_fields(on_wsl):
    suffix = " (WSL-mounted path)" if on_wsl else " (Windows path)"
    return (
        ("simulator-executable", "Flash.Simulator.exe" + suffix,
         "/mnt/c/dev/FlashIDA/src/Flash.Simulator/bin/x64/Debug/Flash.Simulator.exe" if on_wsl else "",
         "Standalone simulator executable with matching OpenMS.dll."),
        ("simulation-method", "FLASHIda method JSON" + suffix,
         "/mnt/c/flashida_sim/method_cv_m40.json" if on_wsl else "",
         "Baseline method with precursor_selection.targeting = none."),
        ("wsl-project", "Thesis project directory in WSL",
         "/mnt/c/Users/langm/PycharmProjects/TDP_master_thesis" if on_wsl else "",
         "Absolute WSL path containing the thesis simulator and workflow."),
        ("wsl-environment", "WSL conda environment", "openms-experiments",
         "Environment containing the thesis MS1 replay producer."),
        ("scan-limit", "Maximum MS1 scans (blank = full file)", "",
         "Use 100 for a quick test. Blank replays all MS1 scans."),
        ("preparation-timeout-minutes", "MS1 preparation timeout (minutes)",
         str(DEFAULT_PREPARATION_TIMEOUT_MINUTES),
         "Maximum preparation time per file, including conversion, FAIMS separation and centroiding."),
        ("simulation-output-root", "Simulation output folder",
         "/mnt/c/flashida_sim/flashapp_runs" if on_wsl else "",
         "Use a Windows-mounted drive for the replay transport."),
    )


def render_simulator_settings(root, pm, running=False):
    """Only explicit submission can update saved configuration.

    The generic parameter widget keys are deliberately not used here: their
    automatic write-back can persist stale or cleared widget values when the
    running view hides widgets. Keep the existing worker-facing params.json.
    """
    token = hashlib.sha256(str(Path(root).resolve()).encode()).hexdigest()[:12]
    fields = settings_fields(is_wsl())
    try:
        stored = pm.read_parameters_strict()
    except (ValueError, OSError) as exc:
        st.error(f"Cannot read saved simulator configuration: {exc}")
        return False

    mode_key = "faims-replay-mode"
    keys = [field[0] for field in fields] + [mode_key]
    # Remove obsolete generic keys, including on hot reload, so the common
    # workflow-start save cannot overwrite the explicit configuration.
    for key in keys:
        st.session_state.pop(pm.param_prefix + key, None)

    values = {key: str(stored.get(key, default) or "")
              for key, _, default, _ in fields}
    modes = ["recorded-cv", "native-cycle"]
    mode = stored.get(mode_key, modes[0])
    if mode not in modes:
        mode = modes[0]
    with st.form(f"flashida-simulator-settings-{token}", clear_on_submit=False):
        for key, label, _, help_text in fields:
            values[key] = st.text_input(label, value=values[key],
                                        key=f"flashida-saved-config-{token}-{key}",
                                        help=help_text, disabled=running)
        values[mode_key] = st.selectbox("FAIMS replay mode", modes, index=modes.index(mode),
                                        key=f"flashida-saved-config-{token}-{mode_key}",
                                        disabled=running)
        save = st.form_submit_button("Save simulator configuration", disabled=running)
    if running:
        st.caption("Saved configuration is locked while this experiment runs.")
    else:
        st.caption("Save after changing settings. Saved values are restored after runs and restarts.")
    if save and not running:
        try:
            preparation_timeout_minutes(values)
            # Merge only these fields, preserving unrelated workflow parameters.
            latest = pm.read_parameters_strict()
            latest.update({key: value.strip() for key, value in values.items()})
            pm.write_parameters(latest)
        except (ValueError, OSError) as exc:
            st.error(f"Simulator configuration could not be saved: {exc}")
            return False
        st.success("Simulator configuration saved.")
    return True
