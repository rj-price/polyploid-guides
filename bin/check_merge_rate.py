#!/usr/bin/env python
"""Stop the run if too few read pairs merged.

A low merge rate means the two reads of a pair do not overlap, so they do not
span the amplicon. Haplotype reconstruction is impossible in that case, and
carrying on would produce a confident-looking but meaningless answer.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import die  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--json", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--min-merge-rate", type=float, default=0.5)
    args = ap.parse_args()

    with open(args.json) as fh:
        data = json.load(fh)

    before = data.get("summary", {}).get("before_filtering", {}).get("total_reads") or 0
    merged = (data.get("merged_and_filtered", {}) or {}).get("total_reads") or 0
    pairs = before / 2 if before else 0
    rate = (merged / pairs) if pairs else 0.0

    if pairs == 0:
        die(f"Sample '{args.sample}' contains no reads at all.",
            "Check that the FASTQ files named in samples.csv are the right ones\n"
            "and were copied across completely.")

    if rate < args.min_merge_rate:
        die(
            f"Only {rate:.1%} of the read pairs for sample '{args.sample}' could be\n"
            f"merged into a single sequence. The pipeline needs at least "
            f"{args.min_merge_rate:.0%}.\n\n"
            f"  read pairs in:   {int(pairs):,}\n"
            f"  pairs merged:    {merged:,}\n\n"
            "When two reads merge, it means they overlap in the middle, and together\n"
            "they cover the whole amplicon. When they do not merge, each read only\n"
            "sees one end of the amplicon, and the haplotypes cannot be\n"
            "reconstructed.",
            "One of these is usually the cause:\n\n"
            "  1. The amplicon is longer than the two reads can cover.\n"
            "     With 2 x 250 bp reads you can span roughly 480 bp; with 2 x 300 bp,\n"
            "     roughly 580 bp. If your amplicon is longer than that, the reads\n"
            "     cannot meet in the middle. Use the fallback method instead:\n"
            "         ./run.sh --mode align\n"
            "     and read the warnings about indels in the report.\n\n"
            "  2. The read quality falls away badly at the 3' end, so the overlap\n"
            "     is being trimmed off before merging. Look at the fastp HTML\n"
            "     report in results/<date>/01_fastp/ to check.\n\n"
            "  3. The two FASTQ files are not actually a pair, or R1 and R2 have\n"
            "     been swapped between columns in samples.csv.")

    print(f"[{args.sample}] merge rate {rate:.1%} ({merged:,} of {int(pairs):,} pairs)")


if __name__ == "__main__":
    main()
