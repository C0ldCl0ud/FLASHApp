"""Native FLASHQuantConsensus execution and exact provenance adapter."""
import json
import math
import shutil
import time
import subprocess
from pathlib import Path
from .io import load_tsv, write_tsv


def validate_native_options(min_run_fraction, mbr_fdr, threads):
    for name, value, low in (("min_run_fraction", min_run_fraction, 0), ("mbr_fdr", mbr_fdr, -1)):
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or not low <= value <= 1:
            raise ValueError(f"Invalid {name}: {value}")
    if mbr_fdr < 0 and mbr_fdr != -1:
        raise ValueError("MBR FDR must be -1 (disabled) or between 0 and 1")
    if type(threads) is not int or threads < 1:
        raise ValueError("threads must be a positive integer")


def prepare_spectral_aliases(spectra, run_ids, folder):
    """Use distinct deterministic basenames without copying cached spectra."""
    if len(spectra) != len(run_ids) or len(set(run_ids)) != len(run_ids):
        raise ValueError("Invalid spectral input/run mapping")
    folder.mkdir(parents=True, exist_ok=True)
    aliases = []
    seen = set()
    for i, (spectrum, run_id) in enumerate(zip(spectra, run_ids)):
        source = Path(spectrum).resolve(strict=True)
        if not source.is_file() or source in seen:
            raise ValueError(f"Missing or duplicate spectral input: {source}")
        seen.add(source)
        # Numeric prefix guarantees distinct names even after sanitization.
        safe = "".join(c if c.isascii() and (c.isalnum() or c in "_-") else "_" for c in run_id)[:80]
        alias = folder / f"{i:04d}_{safe}.mzML"
        if alias.is_symlink():
            if alias.resolve() != source:
                raise ValueError(f"Existing spectral alias points elsewhere: {alias}")
        elif alias.exists():
            if not alias.samefile(source):
                raise FileExistsError(alias)
        else:
            # Hard links need no Windows symlink privilege on the same volume.
            # Across volumes fall back to a real copy only on Windows.
            import os
            if os.name == "nt":
                try:
                    os.link(source, alias)
                except OSError:
                    # Do not publish a partially copied spectrum.
                    temporary = alias.with_suffix(".mzML.tmp")
                    try:
                        shutil.copy2(source, temporary)
                        temporary.replace(alias)
                    finally:
                        temporary.unlink(missing_ok=True)
            else:
                alias.symlink_to(source)
        aliases.append(alias)
    return aliases


def execute_native(spectra, features, output, membership, log, *, tool_name="FLASHQuantConsensus", complete=False,
                   min_run_fraction=0.25, mbr_fdr=-1.0, threads=1):
    validate_native_options(min_run_fraction, mbr_fdr, threads)
    if len(spectra) != len(features) or len(features) < 2:
        raise ValueError("Expected paired spectral and feature inputs")
    if any(not Path(p).is_file() for p in [*spectra, *features]):
        raise FileNotFoundError("Missing native consensus input")
    tool = shutil.which(tool_name)
    if not tool:
        raise FileNotFoundError(tool_name)
    tool = str(Path(tool).resolve())
    if len({Path(p).stem for p in spectra}) != len(spectra):
        raise ValueError("Native spectral basenames must be unique")
    command = [tool, "-threads", str(threads), "-in", *map(str, spectra), "-in_feature", *map(str, features),
               "-out", str(output), "-out_membership", str(membership),
               "-min_run_fraction", str(1.0 if complete else min_run_fraction), "-mbr_fdr", str(mbr_fdr)]
    for path in (output, membership):
        path.unlink(missing_ok=True)
    log.event("CONSENSUS_STARTED", "Executing FLASHQuantConsensus", command=command)
    execution_log = output.parent / "native_execution.log"
    manifest = output.parent / "native_execution.json"
    def fingerprint(path):
        source = Path(path).resolve(strict=True)
        stat = source.stat()
        return {"path": str(path), "resolved_path": str(source),
                "size": stat.st_size, "mtime_ns": stat.st_mtime_ns}
    record = {"command": command, "executable": fingerprint(tool),
              "inputs": [{"run_index": i, "run_name": Path(s).stem,
                          "spectrum": fingerprint(s), "features": fingerprint(f)}
                         for i, (s, f) in enumerate(zip(spectra, features))],
              "state": "running"}
    def save():
        manifest.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    save()
    start = time.monotonic()
    try:
        with execution_log.open("w", encoding="utf-8") as stream:
            result = subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, check=False)
        record["returncode"] = result.returncode
        if result.returncode:
            raise RuntimeError(f"FLASHQuantConsensus exited {result.returncode}; see {execution_log}")
        for path in (output, membership):
            if not path.is_file() or not path.stat().st_size:
                raise RuntimeError(f"Missing native output: {path}")
        record["state"] = "complete"
    except BaseException as exc:
        record.update(state="failed", error=str(exc))
        raise
    finally:
        record["elapsed_seconds"] = time.monotonic() - start
        save()
    log.event("CONSENSUS_COMPLETE", "Native consensus completed", execution_log=str(execution_log),
              elapsed_seconds=record["elapsed_seconds"])
    return command


def adapt_native(consensus, membership, features, output, runs, folder, *, spectra):
    """Translate native observations without conflating detection and quantification.

    Native membership indices address the filtered tool input. Resolve each
    through its unique FeatureIndex to the original FLASHDeconv data row.
    """
    fields, rows = load_tsv(consensus, {"ConsensusIndex", "MonoisotopicMass", "ApexRetentionTime", "DetectedRuns"})
    names = [f[len("Abundance_"):] for f in fields if f.startswith("Abundance_")]
    if len(runs) != len(features) or names != [Path(p).stem for p in spectra] or len(names) != len(runs) or len(set(names)) != len(names):
        raise ValueError("Native run column mismatch")
    for prefix in ("Status_", "MatchScore_", "MatchQvalue_"):
        if [f[len(prefix):] for f in fields if f.startswith(prefix)] != names:
            raise ValueError(f"Native {prefix} column mismatch")
    required = {"FeatureIndex", "MonoisotopicMass", "ApexRetentionTime", "FeatureQuantity"}
    sources = [load_tsv(p, required) for p in features]
    originals = [load_tsv(run.features_path, required) for run in runs]
    original_maps = []
    for _, original_rows in originals:
        mapping = {row["FeatureIndex"]: (i, row) for i, row in enumerate(original_rows)}
        if len(mapping) != len(original_rows):
            raise ValueError("Duplicate original FeatureIndex")
        original_maps.append(mapping)
    _, members = load_tsv(membership, {"ConsensusIndex", "RunIndex", "Run", "FeatureRowIndex",
                                      "MonoisotopicMass", "OriginalApexRetentionTime", "AlignedApexRetentionTime"})
    links = {}
    seen = set()
    exported = [[] for _ in runs]
    provenance = []
    for member in members:
        r, i = int(member["RunIndex"]), int(member["FeatureRowIndex"])
        if not 0 <= r < len(names) or not 0 <= i < len(sources[r][1]) or member["Run"] != names[r]:
            raise ValueError("Invalid native member provenance")
        key = (member["ConsensusIndex"], r)
        source = sources[r][1][i]
        fid = source["FeatureIndex"]
        if fid not in original_maps[r]:
            raise ValueError("Native input feature missing from original table")
        original_index, original = original_maps[r][fid]
        if source != original:
            raise ValueError("Filtered native input differs from original feature")
        if original.get("MSLevel", "1") != "1" or original.get("IsDecoy", "0") != "0":
            raise ValueError("Non-MS1 or decoy membership")
        if key in links or (r, original_index) in seen:
            raise ValueError("Duplicate native membership")
        for native_field, source_field in (("MonoisotopicMass", "MonoisotopicMass"),
                                           ("OriginalApexRetentionTime", "ApexRetentionTime")):
            if not math.isclose(float(member[native_field]), float(original[source_field]), rel_tol=0, abs_tol=1e-6):
                raise ValueError(f"Native membership {native_field} mismatch")
        aligned = float(member["AlignedApexRetentionTime"])
        if not math.isfinite(aligned):
            raise ValueError("Non-finite aligned retention time")
        if r == 0 and not math.isclose(aligned, float(original["ApexRetentionTime"]), rel_tol=0, abs_tol=1e-6):
            raise ValueError("Reference-run RT changed")
        seen.add((r, original_index))
        links[key] = (fid, original_index, i, original["FeatureQuantity"])
        exported[r].append({**original, "OriginalApexRetentionTime": member["OriginalApexRetentionTime"],
                            "AlignedApexRetentionTime": member["AlignedApexRetentionTime"],
                            "OriginalFeatureRowIndex": original_index, "NativeFeatureRowIndex": i})
        provenance.append({"consensus_feature_id": key[0], "run_id": runs[r].run_id, "run_index": r,
                           "source_feature_index": fid, "original_feature_row_index": original_index,
                           "native_feature_row_index": i, "original_features_path": str(runs[r].features_path),
                           "native_features_path": str(features[r]), "monoisotopic_mass_da": member["MonoisotopicMass"],
                           "original_apex_rt_min": member["OriginalApexRetentionTime"],
                           "aligned_apex_rt_min": member["AlignedApexRetentionTime"]})
    converted = []
    ids = set()
    for row in rows:
        cid = row["ConsensusIndex"]
        if cid in ids:
            raise ValueError("Duplicate native consensus index")
        ids.add(cid)
        record = {"ConsensusFeatureGroupIndex": cid, "AvgMonoisotopicMass": row["MonoisotopicMass"],
                  "AvgApexRetentionTime": str(float(row["ApexRetentionTime"]) * 60)}
        count = 0
        for r, name in enumerate(names):
            link = links.pop((cid, r), None)
            status = row["Status_" + name]
            if status not in {"detected", "mbr", "mbr_id", "nan"} or (status == "detected") != (link is not None):
                raise ValueError("Native status/member mismatch")
            count += link is not None
            record[f"FeatureGroupIndexInFile{r}"] = link[0] if link else "NA"
            record[f"AbundanceInFile{r}"] = row["Abundance_" + name]
            record[f"StatusInFile{r}"] = status
            record[f"MatchScoreInFile{r}"] = row["MatchScore_" + name]
            record[f"MatchQvalueInFile{r}"] = row["MatchQvalue_" + name]
            record[f"OriginalRowInFile{r}"] = link[1] if link else ""
            record[f"NativeRowInFile{r}"] = link[2] if link else ""
            record[f"SourceQuantityInFile{r}"] = link[3] if link else ""
        if count != int(row["DetectedRuns"]) or not count:
            raise ValueError("Native detected count mismatch")
        converted.append(record)
    if links:
        raise ValueError("Membership references unknown consensus")
    columns = ["ConsensusFeatureGroupIndex", "AvgMonoisotopicMass", "AvgApexRetentionTime"]
    columns += [f"{prefix}{r}" for r in range(len(names)) for prefix in (
        "AbundanceInFile", "FeatureGroupIndexInFile", "StatusInFile", "MatchScoreInFile",
        "MatchQvalueInFile", "OriginalRowInFile", "NativeRowInFile", "SourceQuantityInFile")]
    write_tsv(output, columns, converted)
    for r, run in enumerate(runs):
        write_tsv(folder / "aligned_features" / f"{run.run_id}.tsv",
                  originals[r][0] + ["OriginalApexRetentionTime", "AlignedApexRetentionTime",
                                     "OriginalFeatureRowIndex", "NativeFeatureRowIndex"], exported[r])
    write_tsv(folder / "native_member_provenance.tsv",
              ["consensus_feature_id", "run_id", "run_index", "source_feature_index",
               "original_feature_row_index", "native_feature_row_index", "original_features_path",
               "native_features_path", "monoisotopic_mass_da", "original_apex_rt_min", "aligned_apex_rt_min"],
              provenance)
