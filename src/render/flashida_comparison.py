"""Read-only comparison results plus explicit reruns with configurable tolerances."""
from pathlib import Path
import csv
from itertools import islice

import streamlit as st
import pandas as pd

from src.flashida_comparison_experiment import compare_experiment
from src.flashida_tdp import read_json


def render_comparison(record, analysis, *, disabled=False):
    st.markdown("**M2 · Native IDA vs. inclusion list**")
    st.caption("Compares native MS2 decisions, not proteoform identity. Repeated commands count once toward inclusion-target coverage.")
    with st.expander("Comparison parameters", expanded=False):
        with st.form(f"ida-comparison-{analysis}"):
            ppm = st.number_input("Neutral mass tolerance (ppm)", min_value=.1, max_value=1000., value=10.)
            margin = st.number_input("Additional RT tolerance (seconds)", min_value=0., value=0.)
            charge = st.number_input("Maximum hypothetical charge for old m/z-only logs", min_value=1, max_value=500, value=100)
            submit = st.form_submit_button("Run / rerun comparison", disabled=disabled)
        if submit:
            try:
                compare_experiment(record, analysis, ppm=ppm, rt_margin_seconds=margin, max_charge=charge)
            except (OSError, ValueError, KeyError, TypeError) as exc:
                st.error(str(exc))
            else:
                st.rerun()
    root = Path(analysis) / "comparisons"
    attempts = sorted((p for p in root.iterdir() if (p / "comparison_summary.json").is_file()),
                      reverse=True) if root.is_dir() else []
    if not attempts:
        st.caption("No comparison report. Run comparison once the analysis and acquisition logs are available.")
        return
    selected = st.selectbox("Comparison attempt", attempts, format_func=lambda p: p.name,
                            key=f"ida-comparison-attempt-{analysis}")
    report = read_json(selected / "comparison_summary.json")
    if not report:
        st.warning("Comparison report is unavailable.")
        return
    if report["state"] == "partial":
        st.warning("Some acquisitions lack usable baseline logs; aggregate coverage is partial.")
    coverage = report["confirmed_coverage_lower_bound"]
    a, b, c = st.columns(3)
    a.metric("Confirmed targets", report["matched_targets"])
    b.metric("Comparable targets", report["eligible_targets"])
    c.metric("Confirmed coverage (lower bound)", f"{coverage:.1%}" if coverage is not None else "N/A")
    st.caption("Unannotated or unmeasured CVs are excluded. Tentative and ambiguous matches are not confirmed coverage.")
    if report.get("target_status"):
        st.bar_chart(pd.DataFrame([{"Status": status, "Targets": count}
                                   for status, count in report["target_status"].items()]),
                     x="Status", y="Targets")
    if report.get("by_cv"):
        st.dataframe([{"CV (V)": cv, **values} for cv, values in report["by_cv"].items()], hide_index=True)
    modes = sorted({item.get("replay_mode") for item in report["acquisitions"] if item.get("replay_mode")})
    if modes:
        st.caption("Replay modes: " + ", ".join(modes))
        if "recorded-cv" in modes:
            st.info("Recorded-CV replay uses independent native state per voltage, not live adaptive cross-CV scheduling.")
    st.dataframe([{"Selection reason": reason, **values} for reason, values in report["by_reason"].items()],
                 hide_index=True)
    table = []
    for item in report["acquisitions"]:
        if item["state"] != "complete":
            table.append({"Acquisition": item["acquisition"], "Status": item["state"], "Error": item.get("error", "")})
            continue
        summary = item["summary"]
        table.append({"Acquisition": item["acquisition"], "Status": item["state"],
                      "MS2 commands": summary["commands"],
                      "Confirmed matches": summary["matched_targets"],
                      "Comparable inclusion targets": summary["eligible_targets"],
                      "Tentative commands": summary["command_status"].get("tentative_mz", 0),
                      "Ambiguous commands": summary["command_status"].get("ambiguous", 0),
                      "IDA-only commands": summary["command_status"].get("ida_only_command", 0),
                      "Native precursor groups": sum(summary.get("precursor_groups", {}).get("by_basis", {}).get("native", {}).values()),
                      "Inferred replay groups": sum(summary.get("precursor_groups", {}).get("by_basis", {}).get("inferred", {}).values()),
                      "Acquired MS2": summary["acquired_ms2_commands"],
                      "Logged identified MS2": summary["logged_identified_ms2_commands"]})
    st.dataframe(table, hide_index=True, width="stretch")
    st.caption("Inferred replay groups use an anchored 30-second RT span and the mass tolerance; these are descriptive groups, not unique identified proteoforms.")
    st.download_button("Download comparison summary", (selected / "comparison_summary.json").read_bytes(),
                       file_name="comparison_summary.json", key=f"ida-summary-{selected}")
    file = selected / "experiment_target_coverage.tsv"
    st.download_button("Download experiment target coverage", file.read_bytes(), file_name=file.name,
                       key=f"ida-coverage-{selected}")
    valid = [item["acquisition"] for item in report["acquisitions"] if item["state"] == "complete"]
    if valid:
        sample = st.selectbox("Inspect acquisition", valid, key=f"ida-sample-{selected}")
        for name in ("command_matches.tsv", "target_coverage.tsv", "ida_precursor_groups.tsv"):
            file = selected / sample / name
            if not file.is_file():
                continue
            st.download_button("Download " + name, file.read_bytes(), file_name=sample+"_"+name,
                               key=f"ida-download-{file}")
        with (selected / sample / "command_matches.tsv").open(encoding="utf-8", newline="") as stream:
            preview = list(islice(csv.DictReader(stream, delimiter="\t"), 200))
        if preview:
            st.caption("Command matches (first 200 rows)")
            st.dataframe(preview, hide_index=True, width="stretch")
