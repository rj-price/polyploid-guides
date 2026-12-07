#!/usr/bin/env python
"""Turn vsearch's denoised, chimera-filtered centroids into a haplotype table.

Also produces the dropout diagnostics that the HTML report puts at the top:
depth, merge rate, how many haplotypes were recovered, and how well the
observed frequencies match the dosage classes for the stated ploidy (k/n for
k = 1..n, so 0.25 / 0.50 / 0.75 / 1.00 in a tetraploid).
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (default_dosage_tolerance,  # noqa: E402
                    default_min_haplotype_freq, dosage_classes, nearest_dosage,
                    parse_vsearch_size, read_fasta, write_fasta)


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--centroids", required=True,
                   help="Chimera-filtered UNOISE3 centroids FASTA (with ;size=).")
    p.add_argument("--sample", required=True)
    p.add_argument("--locus", required=True)
    p.add_argument("--fastp-json", required=False,
                   help="fastp report, for depth and merge rate.")
    p.add_argument("--trimmed-count", type=int, default=None,
                   help="Reads surviving primer trimming (from cutadapt).")
    p.add_argument("--out-table", required=True)
    p.add_argument("--out-fasta", required=True)
    p.add_argument("--out-json", required=True)
    p.add_argument("--ploidy", type=int, default=4)
    p.add_argument("--min-haplotype-freq", type=float, default=None,
                   help="Haplotypes below this frequency are dropped as noise. "
                        "Default scales with ploidy (0.2/ploidy).")
    p.add_argument("--min-depth", type=int, default=500,
                   help="Minimum denoised reads before the sample is flagged.")
    p.add_argument("--dosage-tolerance", type=float, default=None,
                   help="How far an observed frequency may sit from a dosage "
                        "class before it is called inconsistent. Default scales "
                        "with ploidy (0.4/ploidy).")
    args = p.parse_args(argv)
    if args.ploidy < 1:
        p.error(f"--ploidy must be at least 1, got {args.ploidy}")
    # Both thresholds are meaningless as fixed numbers across ploidies: the
    # dosage classes are 1/ploidy apart, so what is a sensible margin in a
    # tetraploid overlaps three classes in an octoploid.
    if args.dosage_tolerance is None:
        args.dosage_tolerance = default_dosage_tolerance(args.ploidy)
    if args.min_haplotype_freq is None:
        args.min_haplotype_freq = default_min_haplotype_freq(args.ploidy)
    return args


def load_fastp(path):
    """Pull total reads and merge rate out of a fastp JSON report."""
    out = {"reads_before": None, "reads_after": None, "merged": None, "merge_rate": None}
    if not path or not Path(path).exists():
        return out
    with open(path) as fh:
        data = json.load(fh)
    before = data.get("summary", {}).get("before_filtering", {}).get("total_reads")
    after = data.get("summary", {}).get("after_filtering", {}).get("total_reads")
    merged = (data.get("merged_and_filtered", {}) or {}).get("total_reads")
    out["reads_before"] = before
    out["reads_after"] = after
    out["merged"] = merged
    # fastp counts a pair as two reads before merging, one after.
    if before and merged:
        out["merge_rate"] = round(merged / (before / 2), 4)
    return out


def main(argv=None):
    args = parse_args(argv)

    records = read_fasta(args.centroids)
    raw = [(parse_vsearch_size(name), seq.upper().replace("-", "")) for name, seq in records]
    raw = [(size, seq) for size, seq in raw if seq]
    raw.sort(key=lambda t: -t[0])

    total = sum(size for size, _ in raw)
    kept, dropped = [], []
    for size, seq in raw:
        freq = size / total if total else 0.0
        (kept if freq >= args.min_haplotype_freq else dropped).append((size, seq, freq))

    # Re-normalise frequencies over the retained haplotypes: the discarded tail
    # is sequencing noise, not a fifth allele.
    kept_total = sum(size for size, _, _ in kept)
    classes = dosage_classes(args.ploidy)
    rows, fasta = [], []
    for i, (size, seq, _) in enumerate(kept, start=1):
        freq = size / kept_total if kept_total else 0.0
        dosage, deviation = nearest_dosage(freq, args.ploidy)
        hid = f"{args.sample}_{args.locus}_hap{i}"
        rows.append({
            "sample": args.sample,
            "locus": args.locus,
            "haplotype_id": hid,
            "length_bp": len(seq),
            "read_count": size,
            "frequency": round(freq, 4),
            "nearest_dosage_class": dosage,
            "expected_frequency": round(classes[dosage], 4),
            "dosage_deviation": round(deviation, 4),
            "dosage_consistent": deviation <= args.dosage_tolerance,
            "low_confidence": False,  # filled in below
            "sequence": seq,
        })
        fasta.append((f"{hid} reads={size} freq={freq:.4f} dosage={dosage}", seq))

    fastp = load_fastp(args.fastp_json)
    n_hap = len(rows)
    depth = args.trimmed_count if args.trimmed_count is not None else kept_total

    warnings = []
    if n_hap == 0:
        warnings.append(
            "No haplotypes were recovered at all. The sample is empty, the primers "
            "are wrong, or every read was filtered out.")
    if 0 < n_hap < args.ploidy:
        warnings.append(
            f"Only {n_hap} distinct haplotype(s) recovered, fewer than the {args.ploidy} "
            f"this locus could carry at ploidy {args.ploidy}. This is EITHER genuine (two "
            f"or more chromosome copies carry an identical sequence) OR allele dropout. "
            f"These two cases cannot be told apart from this data alone.")
    if n_hap > args.ploidy:
        warnings.append(
            f"{n_hap} haplotypes recovered, more than the ploidy of {args.ploidy}. This "
            f"suggests residual PCR error, an unfiltered chimera, or that the primers "
            f"amplify more than one locus (a paralogue).")
    if depth < args.min_depth:
        warnings.append(
            f"Only {depth} reads survived trimming, below the minimum of {args.min_depth}. "
            f"Frequency estimates at this depth are unreliable.")
    if fastp["merge_rate"] is not None and fastp["merge_rate"] < 0.5:
        warnings.append(
            f"Only {fastp['merge_rate']:.1%} of read pairs merged. The reads may not span "
            f"the amplicon.")
    inconsistent = [r for r in rows if not r["dosage_consistent"]]
    if inconsistent:
        class_list = " / ".join(f"{v:.3g}" for v in sorted(classes.values()))
        warnings.append(
            f"{len(inconsistent)} haplotype(s) have a frequency more than "
            f"{args.dosage_tolerance:.1%} away from the nearest dosage class "
            f"({class_list}). Biased amplification can do this, and so can "
            f"a haplotype that failed to amplify.")

    low_conf = bool(warnings) and (n_hap != args.ploidy or depth < args.min_depth
                                   or bool(inconsistent))
    for r in rows:
        r["low_confidence"] = low_conf

    fields = ["sample", "locus", "haplotype_id", "length_bp", "read_count", "frequency",
              "nearest_dosage_class", "expected_frequency", "dosage_deviation",
              "dosage_consistent", "low_confidence", "sequence"]
    with open(args.out_table, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

    write_fasta(args.out_fasta, fasta)

    diagnostics = {
        "sample": args.sample,
        "locus": args.locus,
        "ploidy": args.ploidy,
        "dosage_classes": {k: round(v, 4) for k, v in classes.items()},
        "dosage_tolerance": args.dosage_tolerance,
        "min_haplotype_freq": args.min_haplotype_freq,
        "n_haplotypes_recovered": n_hap,
        "n_haplotypes_expected": args.ploidy,
        "n_haplotypes_missing": max(0, args.ploidy - n_hap),
        "depth_after_trimming": depth,
        "denoised_reads": kept_total,
        "reads_before_filtering": fastp["reads_before"],
        "merged_reads": fastp["merged"],
        "merge_rate": fastp["merge_rate"],
        "n_haplotypes_discarded_as_noise": len(dropped),
        "dosage_consistent": all(r["dosage_consistent"] for r in rows) if rows else False,
        "low_confidence": low_conf,
        "warnings": warnings,
        "haplotypes": [{k: v for k, v in r.items() if k != "sequence"} for r in rows],
    }
    with open(args.out_json, "w") as fh:
        json.dump(diagnostics, fh, indent=2)

    sys.stderr.write(f"[{args.sample}/{args.locus}] {n_hap} haplotype(s), depth {depth}\n")
    for w_ in warnings:
        sys.stderr.write(f"[warning] {w_}\n")


if __name__ == "__main__":
    main()
