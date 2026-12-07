"""Shared sample/contrast editor for both FLASHIda acquisition sources."""
import hashlib
import json

import pandas as pd
import streamlit as st

from src import flashida_experiment as design


def render_design_editor(root, plan: dict, running: bool, *, instrument: bool = False) -> dict:
    filename = design.INSTRUMENT_PLAN_FILE if instrument else design.PLAN_FILE
    token = hashlib.sha256(f"{root}:{filename}".encode()).hexdigest()[:12]
    st.subheader("Experimental design")
    st.caption("Annotate each MS1 acquisition with its biological sample, condition, "
               "replicate and optional FAIMS CV. Contrasts are optional.")
    # Streamlit's data_editor maintains a client-side edit delta. Feeding its
    # immediately edited return value back as the next data= argument while
    # retaining the widget key makes the next rerun rebase an old delta onto a
    # new table, often reverting the first typed value. Both tables now live
    # in ONE form: edits remain stable until the user explicitly saves them.
    rows = pd.DataFrame(plan["runs"], columns=design.SOURCE_COLUMNS).fillna("")
    contrasts = pd.DataFrame(plan["contrasts"], columns=design.CONTRAST_COLUMNS).fillna("")
    version = hashlib.sha256(json.dumps(plan, sort_keys=True).encode()).hexdigest()[:16]

    st.caption("Edit the cells below, then click **Save acquisition design**. "
               "Typing does not trigger a page refresh. The design can be saved "
               "as an incomplete draft; validation is shown below.")
    with st.form(key=f"flashida-design-form-{token}-{version}",
                 clear_on_submit=False):
        if len(rows):
            edited = st.data_editor(
                rows, num_rows="fixed" if running or instrument else "dynamic",
                hide_index=True, width="stretch",
                disabled=["file_path"] if not running else list(design.SOURCE_COLUMNS),
                key=f"flashida-design-table-{token}-{version}",
                column_config={
                    "file_path": st.column_config.TextColumn(
                        "Expected MS1 RAW file" if instrument else "MS1 RAW/mzML file", width="large"),
                    "sample_id": st.column_config.TextColumn(
                        "Sample ID", required=True,
                        help="Biological sample identity, e.g. AA or GA"),
                    "condition": st.column_config.TextColumn(
                        "Condition", required=True,
                        help="e.g. acetate or glucose; other labels also work"),
                    "biological_replicate": st.column_config.TextColumn(
                        "Bio. replicate", required=True,
                        help="Globally unique positive integer per biological sample"),
                    "faims_cv": st.column_config.TextColumn(
                        "FAIMS CV (V)" if instrument else "Replay CV filter (V)",
                        help="Optional expected CV" if instrument else
                        "Blank = replay every recorded CV in source scan order. Numeric value = replay only this CV, e.g. -40."),
                },
            )
        else:
            edited = rows
            st.info("Add acquisitions to the run queue first." if instrument else
                    "Add one or more precollected MS1 files to begin.")

        st.subheader("Differential-abundance contrasts")
        st.caption("Define comparisons between conditions from the acquisition table. "
                   "One-file tests can leave this empty; a contrast needs at least two "
                   "biological replicates on each side.")
        edited_contrasts = st.data_editor(
            contrasts, num_rows="fixed" if running else "dynamic",
            hide_index=True, width="stretch", disabled=running,
            key=f"flashida-design-contrast-{token}-{version}",
            column_config={
                "contrast_id": st.column_config.TextColumn(
                    "Contrast ID", required=True),
                # Text columns allow a newly typed condition in the acquisition
                # table to be used before the next save/rerender.
                "condition_a": st.column_config.TextColumn(
                    "Condition A", required=True),
                "condition_b": st.column_config.TextColumn(
                    "Condition B", required=True),
            },
        )
        save = st.form_submit_button(
            "Save acquisition design", type="primary", disabled=running)
        apply_ecoli = st.form_submit_button(
            "Save and apply E. coli AA–GD assignments", disabled=running or not len(rows))
        add_glucose = st.form_submit_button(
            "Save and add glucose_vs_acetate contrast",
            disabled=running or not len(rows))

    if not running and (save or apply_ecoli or add_glucose):
        def normalized(value):
            return "" if pd.isna(value) else str(value).strip()

        candidate = {
            "runs": [
                {field: normalized(row.get(field))
                 for field in design.SOURCE_COLUMNS}
                for row in edited.to_dict(orient="records")
            ],
            "contrasts": [
                {field: normalized(row.get(field))
                 for field in design.CONTRAST_COLUMNS}
                for row in edited_contrasts.to_dict(orient="records")
            ],
        }
        try:
            if apply_ecoli:
                candidate["runs"] = design.apply_ecoli_preset(candidate["runs"])
            if add_glucose:
                actual = {row["condition"] for row in candidate["runs"]}
                if not {"glucose", "acetate"} <= actual:
                    raise ValueError(
                        "Assign glucose and acetate conditions in the table first.")
                if not any(c.get("contrast_id") == "glucose_vs_acetate"
                           for c in candidate["contrasts"]):
                    candidate["contrasts"].append({
                        "contrast_id": "glucose_vs_acetate",
                        "condition_a": "glucose",
                        "condition_b": "acetate",
                    })
        except ValueError as exc:
            st.error(str(exc))
        else:
            design.save_plan(root, candidate, filename=filename)
            st.rerun()
    if plan["runs"]:
        try:
            checked = design.validated_plan(plan, check_files=not instrument)
        except ValueError as exc:
            st.caption(f"Experimental design draft: {exc}")
        else:
            saved = design.load_plan(root, filename=filename)
            if plan != saved:
                st.warning("Save acquisition design to persist the current run assignments.")
            else:
                samples = len({row["sample_id"] for row in checked["runs"]})
                st.success(f"Saved design: {len(checked['runs'])} acquisitions, "
                           f"{samples} biological samples, {len(checked['contrasts'])} contrasts.")
    return plan

