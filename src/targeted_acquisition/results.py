"""Review the prepared MS2 queue. Hardware launch remains explicitly gated."""
import json
from pathlib import Path
import streamlit as st
from . import ms2
from .controller import STATE_FILE

def render_ms2(workflow, root):
    st.subheader("Targeted MS2 preparation")
    record = json.loads((root / STATE_FILE).read_text())
    settings = json.loads((root / "ms2-settings.json").read_text())
    template = st.text_input("MS2 method template", value=settings["template"], key=str(root)+"-template")
    if st.button("Prepare sample-specific inclusion lists", key=str(root)+"-prepare"):
        try:
            ctx = ms2.read_context(record, root)
            folder, manifest = ms2.make_bundle(ctx,settings["policy"],ms2.proposed_runs(ctx,settings["policy"]),template)
            st.success(f"Prepared {len(manifest['runs'])} MS2 injections")
        except (ValueError,OSError,KeyError) as exc:
            st.error(str(exc))
    for folder in sorted((root/"targeted_ms2").glob("*")):
        if not (folder/ms2.BUNDLE_FILE).is_file():
            continue
        with st.expander("MS2 queue " + folder.name):
            manifest = ms2.validate_bundle(folder)
            st.dataframe(manifest["runs"])
            st.caption("Export these inclusion lists and methods for the instrument. Physical MS2 execution requires a validated Windows instrument workflow and an approved sequence.")
