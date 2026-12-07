#!/usr/bin/env python
"""Check everything before the pipeline starts, and explain any problem in
plain English.

This runs first, outside Nextflow, so that a mistake in samples.csv or a
mistyped primer produces a short readable message instead of a workflow error.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import NUCLEASES, die, resolve_nuclease, revcomp  # noqa: E402

REQUIRED_COLUMNS = ["sample", "locus", "fastq_1", "fastq_2"]
VALID_BASES = set("ACGTRYSWKMBDHVN")


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--samples", required=True, help="samples.csv")
    p.add_argument("--config", required=True, help="config.yaml")
    p.add_argument("--reads-to-scan", type=int, default=4000,
                   help="How many reads per file to scan when checking primers.")
    p.add_argument("--min-primer-hit-rate", type=float, default=0.10,
                   help="Fraction of scanned reads that must start with a primer.")
    p.add_argument("--skip-primer-check", action="store_true")
    return p.parse_args(argv)


def load_yaml(path):
    try:
        import yaml
    except ImportError:
        die("The Python package 'pyyaml' is not installed.",
            "Activate the project environment first:\n"
            "    conda activate polyploid-guides")
    try:
        with open(path) as fh:
            return yaml.safe_load(fh) or {}
    except FileNotFoundError:
        die(f"The configuration file '{path}' does not exist.",
            "Copy the example and edit it:\n    cp config.example.yaml config.yaml")
    except Exception as exc:  # noqa: BLE001
        die(f"The configuration file '{path}' is not valid YAML.\n\nThe parser said:\n  {exc}",
            "Check for stray tabs (YAML needs spaces), missing colons, or "
            "unbalanced quotes. Compare against config.example.yaml.")


def check_readable_fastq(path: Path, label: str) -> int:
    if not path.exists():
        die(f"The {label} file for this sample does not exist:\n  {path}",
            "Check the path in samples.csv. Paths are relative to the folder you\n"
            "run the pipeline from, unless they start with '/'.\n"
            "List what is actually in your data folder with:\n    ls data/raw/")
    if path.stat().st_size == 0:
        die(f"The {label} file is empty (0 bytes):\n  {path}",
            "The file was probably not copied across completely. Copy it again.")
    opener = gzip.open if path.name.endswith(".gz") else open
    try:
        with opener(path, "rt") as fh:
            first = fh.readline()
    except OSError as exc:
        die(f"The {label} file could not be read as a FASTQ file:\n  {path}\n\n"
            f"The system said:\n  {exc}",
            "If the name ends in .gz the file must really be gzip-compressed.\n"
            "Check it with:\n    gzip -t " + str(path))
    if not first.startswith("@"):
        die(f"The {label} file does not look like a FASTQ file:\n  {path}\n\n"
            f"The first line is:\n  {first.strip()[:80]}",
            "A FASTQ file's first line always starts with '@'. You may have\n"
            "given a FASTA file, or a spreadsheet, by mistake.")
    return path.stat().st_size


def scan_reads(path: Path, limit: int) -> list[str]:
    opener = gzip.open if path.name.endswith(".gz") else open
    seqs = []
    with opener(path, "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                seqs.append(line.strip().upper())
                if len(seqs) >= limit:
                    break
    return seqs


def check_primer(seq_str: str, name: str, locus: str):
    bad = set(seq_str.upper()) - VALID_BASES
    if not seq_str:
        die(f"The {name} primer for locus '{locus}' is empty in config.yaml.",
            "Every locus needs both a forward and a reverse primer. Fill in the\n"
            "sequence exactly as it was ordered, 5' to 3'.")
    if bad:
        die(f"The {name} primer for locus '{locus}' contains characters that are "
            f"not DNA: {', '.join(sorted(bad))}\n\n  {seq_str}",
            "A primer may only contain A, C, G, T and IUPAC ambiguity codes.\n"
            "Remove any spaces, numbers or punctuation.")
    if len(seq_str) < 10:
        die(f"The {name} primer for locus '{locus}' is only {len(seq_str)} bases long:\n"
            f"  {seq_str}",
            "That is too short to be a real PCR primer. Check you pasted the whole\n"
            "sequence into config.yaml.")


def main(argv=None):
    args = parse_args(argv)
    cfg = load_yaml(args.config)

    ploidy = cfg.get("ploidy", 4)
    if not isinstance(ploidy, int) or isinstance(ploidy, bool) or ploidy < 2:
        die(f"'ploidy' in {args.config} is {ploidy!r}, which is not usable.",
            "Set it to a whole number of 2 or more: 2 for a diploid, 4 for a\n"
            "tetraploid, 6 for a hexaploid, and so on. It is the number of\n"
            "homologous copies of the locus you expect to amplify, so it also\n"
            "sets the expected dosage classes (1/ploidy, 2/ploidy, ...).")

    try:
        nuc = resolve_nuclease(cfg.get("nuclease") or "SpCas9",
                               pam=cfg.get("pam"), pam_side=cfg.get("pam_side"),
                               secondary_pam=cfg.get("secondary_pam"),
                               guide_length=cfg.get("guide_length"))
    except ValueError as exc:
        die(f"The nuclease settings in {args.config} are not usable.\n\n  {exc}",
            f"Either name one of the presets -- {', '.join(sorted(NUCLEASES))} --\n"
            "or give 'pam' (an IUPAC motif such as NGG) and 'pam_side'\n"
            "('3prime' for Cas9-like, '5prime' for Cas12a-like) yourself.")
    if nuc["guide_length"] < 12:
        die(f"'guide_length' is {nuc['guide_length']} bp, which is too short to be "
            f"a real protospacer.",
            "Typical values are 20 bp for SpCas9, 21 for SaCas9 and 23 for Cas12a.\n"
            "Leave it unset to use the length that belongs to your nuclease.")

    loci = cfg.get("loci") or {}
    if not loci:
        die("config.yaml does not define any loci under a 'loci:' heading.",
            "Each locus needs a forward and reverse primer, like this:\n\n"
            "loci:\n  LOCUS_A:\n    forward_primer: ACGTACGTACGTACGTACGT\n"
            "    reverse_primer: TGCATGCATGCATGCATGCA")

    for locus, entry in loci.items():
        entry = entry or {}
        check_primer(str(entry.get("forward_primer", "")).strip(), "forward", locus)
        check_primer(str(entry.get("reverse_primer", "")).strip(), "reverse", locus)

    samples_path = Path(args.samples)
    if not samples_path.exists():
        die(f"The sample sheet '{samples_path}' does not exist.",
            "Copy the example and edit it:\n    cp samples.example.csv samples.csv")

    with open(samples_path, newline="") as fh:
        text = fh.read()
    if not text.strip():
        die(f"The sample sheet '{samples_path}' is empty.",
            "It needs a header row and one row per sample. See samples.csv.example.")

    rows = list(csv.DictReader(text.splitlines()))
    if not rows:
        die(f"The sample sheet '{samples_path}' has a header but no sample rows.",
            "Add one line per sample underneath the header row.")

    missing_cols = [c for c in REQUIRED_COLUMNS if c not in (rows[0].keys() or [])]
    if missing_cols:
        die(f"The sample sheet is missing these required column(s): "
            f"{', '.join(missing_cols)}\n\nIt has: {', '.join(rows[0].keys())}",
            "The header row must read exactly:\n    sample,locus,fastq_1,fastq_2\n"
            "Check for extra spaces around the commas, and that the file really is\n"
            "a CSV (comma separated), not a spreadsheet saved with semicolons.")

    seen = set()
    problems = []
    for n, row in enumerate(rows, start=2):
        sample = (row.get("sample") or "").strip()
        locus = (row.get("locus") or "").strip()
        if not sample:
            die(f"Row {n} of the sample sheet has no sample name.",
                "Every row needs a short name in the first column, e.g. plantA_locusA.")
        if not locus:
            die(f"Row {n} of the sample sheet ('{sample}') has no locus.",
                "The locus column must match one of the names under 'loci:' in\n"
                f"config.yaml. Those are: {', '.join(loci)}")
        if locus not in loci:
            die(f"Row {n} of the sample sheet uses locus '{locus}', which is not "
                f"defined in config.yaml.",
                f"config.yaml defines: {', '.join(loci)}\n"
                "Either correct the spelling in samples.csv, or add that locus to\n"
                "config.yaml with its two primers.")
        if any(s == sample for s, _ in seen):
            die(f"The sample name '{sample}' is used on more than one row.",
                "Every sample name must be unique, because it names that sample's\n"
                "output files. If this really is a second reaction, give it its own\n"
                "name, for example '" + sample + "_rep2'.")
        seen.add((sample, locus))

        r1 = Path((row.get("fastq_1") or "").strip())
        r2 = Path((row.get("fastq_2") or "").strip())
        if str(r1) in ("", "."):
            die(f"Row {n} ('{sample}') has no file in the fastq_1 column.",
                "fastq_1 is the R1 file and fastq_2 is the R2 file.")
        if str(r2) in ("", "."):
            die(f"Row {n} ('{sample}') has no file in the fastq_2 column.\n"
                "This pipeline needs paired-end reads.",
                "Both an R1 and an R2 file are required, because the method works\n"
                "by merging the two reads of each pair.")
        if r1.resolve() == r2.resolve():
            die(f"Row {n} ('{sample}') lists the same file twice:\n  {r1}",
                "fastq_1 must be the R1 file and fastq_2 the R2 file.")
        check_readable_fastq(r1, "R1 (fastq_1)")
        check_readable_fastq(r2, "R2 (fastq_2)")

        if args.skip_primer_check:
            continue

        fwd = str(loci[locus]["forward_primer"]).strip().upper()
        rev = str(loci[locus]["reverse_primer"]).strip().upper()
        seqs = scan_reads(r1, args.reads_to_scan) + scan_reads(r2, args.reads_to_scan)
        if not seqs:
            die(f"No reads could be read from the files for sample '{sample}'.",
                "The FASTQ files appear to contain no sequences.")
        # Each primer is checked on its own. Checking "either primer matched"
        # would let a wrong forward primer through whenever the reverse primer
        # is right, which is the most common mistake of all.
        #
        # The library is not necessarily directional, so a given primer may lead
        # either read, in either orientation.
        for label, primer in (("forward", fwd), ("reverse", rev)):
            probes = (primer[:15], revcomp(primer)[:15])
            hits = sum(s.startswith(probes[0]) or s.startswith(probes[1]) for s in seqs)
            rate = hits / len(seqs)
            if rate < args.min_primer_hit_rate:
                problems.append(
                    f"  Sample '{sample}' (locus {locus}): the {label} primer "
                    f"{primer[:25]}{'...' if len(primer) > 25 else ''} starts only "
                    f"{rate:.1%} of reads.")

    if problems:
        die("The primer sequences in config.yaml do not match the reads.\n\n"
            + "\n".join(problems),
            "The primer named above was not found at the start of the reads.\n"
            "The most likely causes, in order:\n"
            "  1. A typo, or a primer copied from a different amplicon. Check it\n"
            "     against your order sheet, character by character.\n"
            "  2. The sample is matched to the wrong locus in samples.csv.\n"
            "  3. The reads still carry an adapter or barcode in front of the\n"
            "     primer, so the primer is not at the very start of the read.\n"
            "  4. The sequencing facility has already trimmed the primers off.\n\n"
            "Note: having the forward and reverse primers the wrong way round is\n"
            "NOT the cause. The pipeline handles either orientation, and a swap\n"
            "produces identical results.\n\n"
            "To see what the reads actually start with, run:\n"
            "    zcat <your_R1_file> | head -40000 | awk 'NR%4==2' | cut -c1-25 \\\n"
            "      | sort | uniq -c | sort -rn | head")

    sec = f" (+{nuc['secondary_pam']} reported separately)" if nuc.get("secondary_pam") else ""
    side = "3'" if nuc["pam_side"] == "3prime" else "5'"
    print(f"Input check passed: {len(rows)} sample(s), {len(loci)} locus/loci defined.")
    print(f"  ploidy {ploidy}; expecting up to {ploidy} haplotypes per sample")
    print(f"  nuclease {nuc['name']}: {nuc['guide_length']} bp protospacer, "
          f"{nuc['pam']} PAM at the {side} end{sec}")
    for (sample, locus) in sorted(seen):
        print(f"  {sample}  ->  {locus}")


if __name__ == "__main__":
    main()
