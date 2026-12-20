"""Native FLASHQuantConsensus execution and exact provenance adapter."""
import shutil
import subprocess
from pathlib import Path
from .io import load_tsv, write_tsv


def execute_native(spectra, features, output, membership, log, *, tool_name="FLASHQuantConsensus", complete=False):
    if len(spectra) != len(features) or len(features) < 2:
        raise ValueError("Expected paired spectral and feature inputs")
    if any(not Path(p).is_file() for p in [*spectra, *features]):
        raise FileNotFoundError("Missing native consensus input")
    tool = shutil.which(tool_name)
    if not tool:
        raise FileNotFoundError(tool_name)
    command = [tool, "-in", *map(str, spectra), "-in_feature", *map(str, features),
               "-out", str(output), "-out_membership", str(membership),
               "-min_run_fraction", "1" if complete else "0", "-mbr_fdr", "-1"]
    for path in (output, membership):
        path.unlink(missing_ok=True)
    log.event("CONSENSUS_STARTED", "Executing FLASHQuantConsensus", command=command)
    subprocess.run(command, check=True, capture_output=True, text=True)
    for path in (output, membership):
        if not path.is_file() or not path.stat().st_size:
            raise RuntimeError(f"Missing native output: {path}")
    return command


def adapt_native(consensus, membership, features, output, runs, folder):
    """Preserve native results and translate direct detections for existing consumers."""
    fields, rows = load_tsv(consensus, {"ConsensusIndex", "MonoisotopicMass", "ApexRetentionTime", "DetectedRuns"})
    names = [f[len("Abundance_"):] for f in fields if f.startswith("Abundance_")]
    if len(names) != len(features) or len(set(names)) != len(names):
        raise ValueError("Native run column mismatch")
    sources = [load_tsv(p, {"FeatureIndex", "ApexRetentionTime"}) for p in features]
    _, members = load_tsv(membership, {"ConsensusIndex", "RunIndex", "Run", "FeatureRowIndex",
                                      "OriginalApexRetentionTime", "AlignedApexRetentionTime"})
    links = {}
    seen = set()
    exported = [[] for _ in runs]
    for m in members:
        r, i = int(m["RunIndex"]), int(m["FeatureRowIndex"])
        if not 0 <= r < len(names) or not 0 <= i < len(sources[r][1]) or m["Run"] != names[r]:
            raise ValueError("Invalid native member provenance")
        key = (m["ConsensusIndex"], r)
        if key in links or (r, i) in seen:
            raise ValueError("Duplicate native membership")
        seen.add((r, i))
        source = sources[r][1][i]
        links[key] = source["FeatureIndex"]
        exported[r].append({**source, "OriginalApexRetentionTime": m["OriginalApexRetentionTime"],
                            "AlignedApexRetentionTime": m["AlignedApexRetentionTime"]})
    converted = []
    for row in rows:
        cid = row["ConsensusIndex"]
        record = {"ConsensusFeatureGroupIndex": cid, "AvgMonoisotopicMass": row["MonoisotopicMass"],
                  "AvgApexRetentionTime": str(float(row["ApexRetentionTime"]) * 60)}
        count = 0
        for r, name in enumerate(names):
            index = links.pop((cid, r), None)
            status = row["Status_" + name]
            if status not in {"detected", "nan"} or (status == "detected") != (index is not None):
                raise ValueError("Native status/member mismatch or unexpected MBR")
            count += index is not None
            record[f"FeatureGroupIndexInFile{r}"] = index if index is not None else "NA"
            record[f"AbundanceInFile{r}"] = row["Abundance_" + name] if index is not None else "NA"
        if count != int(row["DetectedRuns"]):
            raise ValueError("Native detected count mismatch")
        converted.append(record)
    if links:
        raise ValueError("Membership references unknown consensus")
    columns = ["ConsensusFeatureGroupIndex", "AvgMonoisotopicMass", "AvgApexRetentionTime"]
    columns += [f"{prefix}{r}" for r in range(len(names)) for prefix in ("AbundanceInFile", "FeatureGroupIndexInFile")]
    write_tsv(output, columns, converted)
    for r, run in enumerate(runs):
        write_tsv(folder / "aligned_features" / f"{run.run_id}.tsv",
                  sources[r][0] + ["OriginalApexRetentionTime", "AlignedApexRetentionTime"], exported[r])
