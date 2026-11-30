#!/usr/bin/env python3
"""Record the MAG files passed downstream and the outcome of the independent evaluation."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

from pigeon_iterate import write_memberships


def checksum(path, decompress=False):
    digest = hashlib.sha256()
    opener = gzip.open if decompress and path.suffix == ".gz" else open
    with opener(path, "rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--mode", required=True, choices=["semibin2", "multi_binner", "pigeon"])
    for option in ("assembly", "bam", "versions", "details"):
        parser.add_argument(f"--{option}", required=True, type=Path)
    parser.add_argument("--evaluated", action="store_true")
    args = parser.parse_args()
    with open("final_contigs.tsv", "w") as handle:
        table = csv.writer(handle, delimiter="\t", lineterminator="\n")
        table.writerow(["sample", "binning_mode", "bin_id", "contig_id", "contig_length"])
        stats = write_memberships(table, Path("bins"), [args.sample, args.mode])
    run = json.loads(args.details.read_text())
    if args.mode == "semibin2":
        run.update(enabled_binners=["semibin2"], binning_passes=1, iterations_executed=0,
                   consensus_tool=None, consensus_executed=False,
                   consensus_args=None, pigeon_selection_enabled=False, residual_rebinning_enabled=False,
                   attempts=[{"binner": "semibin2", "pass": 1, "seed": run["parameters"]["semibin2_seed"],
                              "candidate_bins": len(stats), "status": "ok" if stats else "no_bins"}])
    versions = {}
    for line in args.versions.read_text().splitlines():
        if line.startswith((" ", "\t")) and ":" in line:
            tool, version = line.strip().split(":", 1)
            versions[tool] = version.strip().strip('"')
    counts = {}
    for binner in run["enabled_binners"]:
        valid = [a["candidate_bins"] for a in run["attempts"]
                 if a["binner"] == binner and a["candidate_bins"] is not None]
        counts[binner] = sum(valid) if valid else None
    failures = any(a["status"] == "binner_failed" for a in run["attempts"])
    if failures:
        status = "partial" if stats else "failed_binners_without_mags"
    else:
        status = "completed" if stats else "no_mags"
    run.update(schema_version=1, sample=args.sample, binning_mode=args.mode, status=status,
               assembly=args.assembly.name, assembly_sha256=checksum(args.assembly, decompress=True),
               bam=args.bam.name, bam_sha256=checksum(args.bam), versions=versions,
               successful_binners=[b for b in counts if counts[b] is not None],
               candidate_bins=counts, final_mag_count=len(stats), mag_stats=stats,
               consensus_mag_count=len(stats) if run["consensus_executed"] else None,
               post_hoc_pigeon_performed=args.evaluated)
    Path("binning_run.json").write_text(json.dumps(run, indent=2) + "\n")


if __name__ == "__main__":
    main()
