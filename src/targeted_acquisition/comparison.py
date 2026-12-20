"""M2: compare native FLASHIda MS2 decisions with offline mass/RT/CV targets.

Commands are not spectra or identifications. Older replay logs have only m/z;
their possible charge hypotheses are reported separately, never as confirmed hits.
Standard library only; usable on the instrument PC, WSL or in CI.
"""
from __future__ import annotations

import argparse
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import hashlib
import json
import math
from pathlib import Path

PROTON = 1.007276466621
DEFAULT_PPM = 10.0
DEFAULT_RT_MARGIN_SECONDS = 0.0
DEFAULT_MAX_CHARGE = 100


def rows(path, required, *, native=False):
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t",
                                quoting=csv.QUOTE_NONE if native else csv.QUOTE_MINIMAL)
        fields = reader.fieldnames or []
        if len(set(fields)) != len(fields) or not set(required) <= set(fields):
            raise ValueError(f"{path}: missing/duplicate columns (need {sorted(required)})")
        for index, row in enumerate(reader, 2):
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"{path}: malformed row {index}")
            yield {k: v.strip() for k, v in row.items()}


def numeric(value):
    try:
        n = float(value)
        return n if math.isfinite(n) else None
    except (ValueError, TypeError):
        return None


def positive(value):
    n = numeric(value)
    return n if n is not None and n > 0 else None


def first(value):
    return str(value or "").split(";")[0]


def explicit_charge(value):
    n = positive(first(value))
    return int(n) if n is not None and n.is_integer() else None


def cv_key(value):
    n = numeric(value)
    return round(n, 6) if n is not None else None


def native_cv(row, *, legacy=False):
    enabled = row.get("faims_enabled", "")
    if enabled in {"0", "false", "False"}:
        return None
    if enabled in {"1", "true", "True"}:
        return cv_key(row.get("faims_cv"))
    # Old simulator log cannot distinguish FAIMS off from a real zero CV.
    value = cv_key(row.get("faims_cv"))
    return value if legacy and value not in (0, None) else None


@dataclass(frozen=True)
class Target:
    id: str
    mass: float
    start: float
    end: float
    cv: float | None
    charge: int
    reasons: tuple[str, ...]


def load_targets(path):
    result = []
    ids = set()
    for i, row in enumerate(rows(path, {"mass", "rt_start", "rt_end", "cv", "charge", "reason"}), 1):
        mass, start, end = positive(row["mass"]), numeric(row["rt_start"]), numeric(row["rt_end"])
        charge = numeric(row["charge"])
        cv = cv_key(row["cv"])
        if (mass is None or start is None or end is None or not 0 <= start <= end
                or charge is None or not charge.is_integer() or (charge != -1 and charge <= 0)
                or (row["cv"] and cv is None)):
            raise ValueError(f"Invalid inclusion target row {i}")
        # Details are authoritative where present; combined list rows get stable IDs.
        target_id = (row["cv_group"] + ":" + row["consensus_feature_id"]
                     if row.get("cv_group") and row.get("consensus_feature_id") else f"target_{i}")
        if target_id in ids:
            raise ValueError(f"Duplicate target identifier: {target_id}")
        ids.add(target_id)
        result.append(Target(target_id, mass, start, end, cv, int(charge),
                             tuple(dict.fromkeys(r for r in row["reason"].split(";") if r))))
    return result


@dataclass(frozen=True)
class Decision:
    id: str
    precursor_id: str
    mass: float | None
    mz: float | None
    charge: int | None
    rt: float | None
    cv: float | None
    acquired: bool | None
    identified: bool | None
    rt_basis: str
    mass_basis: str


def simulation_decisions(path):
    result = []
    seen = set()
    for row in rows(path, {"tracking_id", "ms_level", "disposition", "rt_seconds", "precursor_mz", "faims_cv"}, native=True):
        if row["ms_level"] != "2" or row["disposition"] != "unfulfilled":
            continue
        key = row["tracking_id"]
        if not key or key in seen:
            raise ValueError(f"{path}: blank/duplicate MS2 tracking ID: {key!r}")
        seen.add(key)
        rt = numeric(row["rt_seconds"])
        mass, mz, z = positive(row.get("mono_mass")), positive(row["precursor_mz"]), explicit_charge(row.get("charge"))
        basis = "native_mass" if mass is not None else "mass_from_logged_charge" if mz and z else "mz_only"
        if mass is None and mz and z:
            mass = positive((mz - PROTON) * z)
        result.append(Decision(key, "", mass, mz, z, rt / 60 if rt is not None else None,
                               native_cv(row, legacy="faims_enabled" not in row), False, False,
                               "replay_survey", basis))
    return result


def instrument_decisions(folder):
    folder = Path(folder)
    commands = list(rows(folder / "scan_commands.tsv",
                         {"tracking_id", "ms_level", "scan_type", "parent_tracking_id",
                          "precursor_id", "mono_mass", "precursor_mz", "charge", "faims_cv"}))
    result_file = folder / "scan_results.tsv"
    results = {}
    if result_file.is_file():
        for row in rows(result_file, {"tracking_id", "rt", "ms_level"}):
            key = row["tracking_id"]
            if key in results:
                raise ValueError(f"Duplicate instrument result tracking ID: {key}")
            results[key] = row
    ident_file = folder / "identification.tsv"
    identified = set()
    if ident_file.is_file():
        identified = {r["tracking_id"] for r in rows(ident_file, {"tracking_id", "proteoform"})
                      if r["proteoform"] and r.get("ms_level", "2") == "2"}
    by_id = {}
    for row in commands:
        if not row["tracking_id"] or row["tracking_id"] in by_id:
            raise ValueError("Blank/duplicate instrument command tracking ID")
        by_id[row["tracking_id"]] = row
    result = []
    for row in commands:
        if row["ms_level"] != "2" or row["scan_type"].casefold() in {"survey", "agc", "prescan", "pre_scan", "agc_prescan"}:
            continue
        # The native MS2 exploration/recording/quantification commands are
        # separate decisions; repeated commands do not inflate target coverage.
        key = row["tracking_id"]
        parent = row["parent_tracking_id"]
        parent_rt = None
        visited = set()
        while parent and parent not in visited:
            visited.add(parent)
            if results.get(parent, {}).get("ms_level") == "1":
                parent_rt = numeric(results[parent]["rt"])
                break
            parent = by_id.get(parent, {}).get("parent_tracking_id")
        returned = results.get(key, {})
        actual_rt = numeric(returned.get("rt")) if returned.get("ms_level") == "2" else None
        rt = parent_rt if parent_rt is not None else actual_rt
        mass, mz, z = positive(first(row["mono_mass"])), positive(first(row["precursor_mz"])), explicit_charge(row["charge"])
        basis = "native_mass" if mass is not None else "mass_from_logged_charge" if mz and z else "mz_only"
        if mass is None and mz and z:
            mass = positive((mz - PROTON) * z)
        result.append(Decision(key, row["precursor_id"], mass, mz, z, rt,
                               native_cv(row, legacy="faims_enabled" not in row),
                               (returned.get("ms_level") == "2") if result_file.is_file() else None,
                               key in identified if ident_file.is_file() else None,
                               "parent_survey" if parent_rt is not None else "returned_ms2" if actual_rt is not None else "unavailable",
                               basis))
    return result


def validated_options(ppm, rt_margin_seconds, max_charge):
    if not math.isfinite(ppm) or ppm <= 0 or ppm >= 100000:
        raise ValueError("Mass tolerance must be positive and below 100000 ppm")
    if not math.isfinite(rt_margin_seconds) or rt_margin_seconds < 0:
        raise ValueError("RT margin must be nonnegative")
    if type(max_charge) is not int or not 1 <= max_charge <= 500:
        raise ValueError("Maximum hypothesis charge must be 1–500")


def match(targets, decisions, *, ppm=DEFAULT_PPM, rt_margin_seconds=DEFAULT_RT_MARGIN_SECONDS,
          max_charge=DEFAULT_MAX_CHARGE, measured_cvs=None, rt_range=None):
    """Match neutral mass within ppm and observed RT within the scheduling window.

    Exact numeric CV only. Unannotated CV never implies FAIMS off. No isotope
    correction or inferred proteoform identity. Multiple candidates are ambiguous.
    """
    validated_options(ppm, rt_margin_seconds, max_charge)
    if rt_range is not None and (len(rt_range) != 2 or not all(math.isfinite(x) for x in rt_range)
                                 or not 0 <= rt_range[0] < rt_range[1]):
        raise ValueError("Invalid analysis retention-time range")
    by_cv = defaultdict(list)
    for t in targets:
        if t.cv is not None and (measured_cvs is None or t.cv in measured_cvs):
            by_cv[t.cv].append(t)
    masses = {}
    for cv, values in by_cv.items():
        values.sort(key=lambda t: (t.mass, t.id))
        masses[cv] = [t.mass for t in values]
    margin = rt_margin_seconds / 60
    ratio = ppm / 1e6
    matched, tentative, ambiguous = set(), set(), set()
    acquired_hits, identified_hits = set(), set()
    detail = []
    counts = Counter()

    def candidates(decision, mass, z):
        if decision.cv not in masses or mass is None or mass <= 0:
            return []
        pool = by_cv[decision.cv]
        keys = masses[decision.cv]
        left, right = bisect_left(keys, mass / (1 + ratio)), bisect_right(keys, mass / (1 - ratio))
        return [(t, z, (mass - t.mass) / t.mass * 1e6) for t in pool[left:right]
                if (t.charge == -1 or t.charge == z or z is None)
                and t.start - margin <= decision.rt <= t.end + margin]

    for d in decisions:
        found = []
        if d.rt is not None and rt_range is not None and not rt_range[0] <= d.rt <= rt_range[1]:
            status = "outside_analysis_rt_range"
        elif d.cv is None or d.rt is None or d.rt < 0 or (measured_cvs is not None and d.cv not in measured_cvs):
            status = "not_evaluable"
        elif d.mass is not None and d.mass_basis == "native_mass":
            found = candidates(d, d.mass, d.charge)
            if found and d.charge is None and any(t.charge != -1 for t, _, _ in found):
                status = "ambiguous"
                ambiguous.update(t.id for t, _, _ in found)
            elif len(found) == 1:
                status = "matched"
                matched.add(found[0][0].id)
                if d.acquired is True:
                    acquired_hits.add(found[0][0].id)
                if d.acquired is True and d.identified is True:
                    identified_hits.add(found[0][0].id)
            elif found:
                status = "ambiguous"
                ambiguous.update(t.id for t, _, _ in found)
            else:
                status = "ida_only_command"
        elif d.mz is not None and d.mz > PROTON:
            for z in ([d.charge] if d.charge is not None else range(1, max_charge + 1)):
                found.extend(candidates(d, (d.mz - PROTON) * z, z))
            status = "tentative_mz" if found else "mz_only_no_candidate"
            tentative.update(t.id for t, _, _ in found)
        else:
            status = "not_evaluable"
        counts[status] += 1
        detail.append({"tracking_id": d.id, "precursor_id": d.precursor_id,
                       "neutral_mass": d.mass, "precursor_mz": d.mz, "charge": d.charge,
                       "rt_min": d.rt, "cv": d.cv, "mass_basis": d.mass_basis, "rt_basis": d.rt_basis,
                       "acquired_ms2": d.acquired, "logged_identification": d.identified,
                       "status": status, "candidate_target_ids": ";".join(t.id for t, _, _ in found),
                       "candidate_charges": ";".join(str(z or "") for _, z, _ in found),
                       "candidate_mass_errors_ppm": ";".join(f"{e:.6g}" for _, _, e in found)})
    eligible = {t.id for values in by_cv.values() for t in values}
    target_rows = []
    by_reason = defaultdict(Counter)
    for t in targets:
        status = ("not_evaluable" if t.id not in eligible else "matched" if t.id in matched else
                  "ambiguous" if t.id in ambiguous else "tentative_mz" if t.id in tentative else "not_matched")
        target_rows.append({"target_id": t.id, "mass": t.mass, "rt_start": t.start, "rt_end": t.end,
                            "cv": t.cv, "charge": t.charge, "reason": ";".join(t.reasons),
                            "status": status, "matched_acquired_ms2": t.id in acquired_hits,
                            "matched_logged_identification": t.id in identified_hits})
        for reason in t.reasons:
            by_reason[reason][status] += 1
    evaluable = counts["matched"] + counts["ambiguous"] + counts["ida_only_command"]
    summary = {"commands": len(decisions), "mass_evaluable_commands": evaluable, "command_status": dict(counts),
               "native_precursor_ids": len({d.precursor_id for d in decisions if d.precursor_id}) or None,
               "acquired_ms2_commands": sum(d.acquired is True for d in decisions) if all(d.acquired is not None for d in decisions) else None,
               "logged_identified_ms2_commands": sum(d.identified is True and d.acquired is True for d in decisions) if all(d.identified is not None and d.acquired is not None for d in decisions) else None,
               "inclusion_targets": len(targets), "eligible_targets": len(eligible),
               "matched_targets": len(matched), "target_status": dict(Counter(r["status"] for r in target_rows)),
               "confirmed_coverage_lower_bound": len(matched) / len(eligible) if eligible else None,
               "coverage": len(matched) / len(eligible) if eligible and evaluable == len(decisions) else None,
               "matched_acquired_targets": len(acquired_hits) if all(d.acquired is not None for d in decisions) else None,
               "matched_logged_identified_targets": len(identified_hits) if all(d.identified is not None and d.acquired is not None for d in decisions) else None,
               "by_reason": {k: dict(v) for k, v in by_reason.items()}}
    return summary, detail, target_rows


def precursor_groups(decisions, command_rows, *, ppm, span_seconds=30.):
    """Native IDs where available; otherwise descriptive mass/CV/RT groups.

    Replay lacks a stable precursor ID. Anchor each inferred group to its
    first command (mass and RT), not a transitive chain. This is a descriptive
    deduplication heuristic, not evidence that two proteoforms are identical.
    Legacy m/z-only commands cannot be assigned a confirmed precursor group.
    """
    groups = {}
    inferred = defaultdict(list)
    ungrouped = 0
    for d, row in sorted(zip(decisions, command_rows), key=lambda pair: (
            pair[0].cv is None, pair[0].cv or 0, pair[0].rt is None, pair[0].rt or 0,
            pair[0].mass or 0, pair[0].id)):
        if row["status"] in ("outside_analysis_rt_range", "not_evaluable"):
            ungrouped += 1
            continue
        if d.precursor_id:
            key = ("native", d.cv, d.precursor_id)
        elif d.mass_basis == "native_mass" and d.mass is not None and d.rt is not None and d.cv is not None:
            # Since the observations are RT-sorted, expire old anchors.
            active = [g for g in inferred[d.cv] if d.rt - g[1] <= span_seconds / 60]
            inferred[d.cv] = active
            possible = [g for g in active if abs(d.mass - g[0]) / g[0] * 1e6 <= ppm]
            if len(possible) > 1:
                ungrouped += 1
                continue
            if possible:
                key = possible[0][2]
            else:
                key = ("inferred", d.cv, f"group_{len(groups)+1}")
                inferred[d.cv].append((d.mass, d.rt, key))
        else:
            ungrouped += 1
            continue
        groups.setdefault(key, []).append((d, row))
    result = []
    for (basis, cv, gid), entries in groups.items():
        statuses = {row["status"] for _, row in entries}
        hits = {row["candidate_target_ids"] for _, row in entries if row["status"] == "matched"}
        status = ("ambiguous" if "ambiguous" in statuses or len(hits) > 1 else
                  "shared" if hits else "ida_only" if statuses == {"ida_only_command"} else "unresolved")
        valid_mass = [d.mass for d, _ in entries if d.mass_basis == "native_mass" and d.mass is not None]
        valid_rt = [d.rt for d, _ in entries if d.rt is not None]
        result.append({"group_id": gid, "group_basis": basis, "cv": cv,
                       "first_neutral_mass": valid_mass[0] if valid_mass else None,
                       "rt_start_min": min(valid_rt) if valid_rt else None,
                       "rt_end_min": max(valid_rt) if valid_rt else None,
                       "ms2_commands": len(entries), "status": status,
                       "matched_target_ids": ";".join(sorted(hits)),
                       "tracking_ids": ";".join(d.id for d, _ in entries)})
    return result, ungrouped


def fingerprint(path):
    path = Path(path)
    return {"path": str(path.resolve()), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}


def write_table(path, data, fields):
    with Path(path).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


COMMAND_FIELDS = ("tracking_id", "precursor_id", "neutral_mass", "precursor_mz", "charge", "rt_min", "cv",
                  "mass_basis", "rt_basis", "acquired_ms2", "logged_identification", "status",
                  "candidate_target_ids", "candidate_charges", "candidate_mass_errors_ppm")
GROUP_FIELDS = ("group_id", "group_basis", "cv", "first_neutral_mass", "rt_start_min", "rt_end_min",
                "ms2_commands", "status", "matched_target_ids", "tracking_ids")
TARGET_FIELDS = ("target_id", "mass", "rt_start", "rt_end", "cv", "charge", "reason", "status",
                 "matched_acquired_ms2", "matched_logged_identification")


def compare(inclusion, log, out, *, source, measured_cvs=None, ppm=DEFAULT_PPM,
            rt_margin_seconds=DEFAULT_RT_MARGIN_SECONDS, max_charge=DEFAULT_MAX_CHARGE, rt_range=None):
    """Single acquisition comparison; results must be written into a new folder."""
    inclusion, log, out = Path(inclusion), Path(log), Path(out)
    if source == "simulation":
        decisions = simulation_decisions(log)
        inputs = [log]
    elif source == "instrument":
        decisions = instrument_decisions(log)
        inputs = [log / name for name in ("scan_commands.tsv", "scan_results.tsv", "identification.tsv") if (log / name).is_file()]
    else:
        raise ValueError("Unknown acquisition source")
    targets = load_targets(inclusion)
    summary, detail, target_rows = match(targets, decisions, ppm=ppm, rt_margin_seconds=rt_margin_seconds,
                                         max_charge=max_charge, measured_cvs=measured_cvs, rt_range=rt_range)
    summary.update(source=source, settings={"mass_tolerance_ppm": ppm, "extra_rt_margin_seconds": rt_margin_seconds,
                                           "max_hypothesis_charge": max_charge, "analysis_rt_range_min": rt_range},
                   measured_cvs=sorted(measured_cvs) if measured_cvs is not None else None,
                   inputs=[fingerprint(p) for p in [inclusion, *inputs]])
    groups, ungrouped = precursor_groups(decisions, detail, ppm=ppm)
    summary["precursor_groups"] = {"inferred_rt_span_seconds": 30., "ungrouped_commands": ungrouped,
                                  "by_basis": {basis: dict(Counter(g["status"] for g in groups if g["group_basis"] == basis))
                                               for basis in ("native", "inferred")}}
    out.mkdir(parents=True, exist_ok=False)
    write_table(out / "ida_precursor_groups.tsv", groups, GROUP_FIELDS)
    write_table(out / "command_matches.tsv", detail, COMMAND_FIELDS)
    write_table(out / "target_coverage.tsv", target_rows, TARGET_FIELDS)
    (out / "comparison_summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    return summary, target_rows


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inclusion", type=Path, required=True)
    p.add_argument("--log", type=Path, required=True, help="commands.tsv (simulation) or native run log folder (instrument)")
    p.add_argument("--source", choices=["simulation", "instrument"], required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--cv", type=float, action="append", required=True, help="Observed numeric CV(s) for this acquisition; repeatable")
    p.add_argument("--analysis-rt-range", type=float, nargs=2, metavar=("MIN", "MAX"), help="M1 RT filter bounds in minutes, if enabled")
    p.add_argument("--ppm", type=float, default=DEFAULT_PPM)
    p.add_argument("--rt-margin-seconds", type=float, default=DEFAULT_RT_MARGIN_SECONDS)
    p.add_argument("--max-charge", type=int, default=DEFAULT_MAX_CHARGE)
    args = p.parse_args(argv)
    summary, _ = compare(args.inclusion, args.log, args.out, source=args.source,
                         measured_cvs={cv_key(x) for x in args.cv} if args.cv else None,
                         ppm=args.ppm, rt_margin_seconds=args.rt_margin_seconds, max_charge=args.max_charge,
                         rt_range=args.analysis_rt_range)
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
