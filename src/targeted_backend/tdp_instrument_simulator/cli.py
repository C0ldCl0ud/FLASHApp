"""CLI for adaptive, acknowledged FLASHIda MS1 replay."""
from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path
import tempfile

from .protocol import DirectoryProducer, publish_atomic
from .source import prepare_replay, iter_replay, replay_plan


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Replay RAW/MS1 spectra into a FLASHIda directory consumer (version 1)")
    parser.add_argument("--input", required=True, type=Path, help="Thermo RAW or indexed mzML")
    parser.add_argument("--output-dir", required=True, type=Path,
                        help="Fresh shared Windows/WSL directory")
    parser.add_argument("--cache-dir", type=Path, default=Path(".cache/data"),
                        help="Reuses the conversion and centroid cache from deconv (default)")
    parser.add_argument("--no-cache", action="store_true",
                        help="Temporary preparation, never reuse saved conversion artifacts")
    parser.add_argument("--centroided-input", action="store_true",
                        help="Input mzML already centroided; do not peak-pick again")
    parser.add_argument("--cv", type=float,
                        help="Replay just this recorded CV; omit to replay all MS1 CVs in source order")
    parser.add_argument("--replay-mode", choices=["recorded-cv", "native-cycle"], default="recorded-cv",
                        help="Independent native state per recorded CV, or strict shared native scheduling")
    parser.add_argument("--max-scans", type=int,
                        help="Optional scan limit for testing; default processes every MS1")
    parser.add_argument("--fileconverter", default="FileConverter")
    parser.add_argument("--peakpicker", default="PeakPickerHiRes")
    parser.add_argument("--ionmobilitybinning", default="IonMobilityBinning")
    parser.add_argument("--ready-timeout", type=float, default=300,
                        help="Seconds allowed for FLASHIda to become ready")
    parser.add_argument("--completion-timeout", type=float, default=900,
                        help="Seconds allowed for FLASHIda to finish after final scan")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.max_scans is not None and args.max_scans < 1:
        raise ValueError("--max-scans must be positive")
    if args.ready_timeout <= 0 or args.completion_timeout <= 0:
        raise ValueError("Timeouts must be positive")
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    # Cache is persistent by default; a temp cache is an explicit opt-out.
    with tempfile.TemporaryDirectory(prefix="flashida_sim_cache_") as scratch:
        cache = Path(scratch) if args.no_cache else args.cache_dir
        all_scans, ordered, groups = prepare_replay(
            args.input, cache, requested_cv=args.cv, fileconverter=args.fileconverter,
            peakpicker=args.peakpicker, ionmobilitybinning=args.ionmobilitybinning,
            centroided_input=args.centroided_input, max_scans=args.max_scans)
        plan = replay_plan(all_scans, ordered, mode=args.replay_mode, requested_cv=args.cv,
                           max_scans=args.max_scans)
        args.output_dir.mkdir(parents=True, exist_ok=True)
        if any((args.output_dir / name).exists() for name in
               ("replay-plan.json", "producer_complete.json", "consumer_status.json", "commands.tsv")):
            raise FileExistsError("Use a fresh replay directory")
        publish_atomic(args.output_dir / "replay-plan.json", json.dumps(plan, indent=2) + "\n")
        logging.info("Prepared %s MS1 scans across %s groups; waiting for FLASHIda consumer",
                     plan["scan_count"], plan["replay_groups"])
        summary = DirectoryProducer(args.output_dir).produce(
            iter_replay(ordered, groups),
            ready_timeout=args.ready_timeout, completion_timeout=args.completion_timeout)
        logging.info("Completed simulated acquisition: %s", json.dumps(summary))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
