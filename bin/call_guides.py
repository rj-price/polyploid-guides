#!/usr/bin/env python
"""Find protospacer-length windows that are invariant across every recovered
haplotype and carry an adjacent PAM.

The input is a MAFFT alignment of the haplotypes for one locus (or, in
cross-locus mode, of the haplotypes of several loci at once). A window is only
reported if EVERY alignment column it spans -- and every column its PAM spans --
is identical in all input haplotypes. Columns containing a gap in any haplotype
are treated as variable, so indels never hide inside a candidate guide.

The nuclease is configurable: the PAM motif (IUPAC), which side of the
protospacer it sits on, and the protospacer length all come from the config,
with presets for the common nucleases in common.py. The default is SpCas9.

Nothing here does off-target screening. See README.md.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (NUCLEASES, gc_percent, iupac_match, read_fasta,  # noqa: E402
                    resolve_nuclease, revcomp, warn)


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--alignment", required=True,
                   help="MAFFT alignment of haplotypes (FASTA).")
    p.add_argument("--haplotype-table", required=False,
                   help="haplotype_table.csv, used for abundance and confidence flags.")
    p.add_argument("--out", required=True, help="Output guide_candidates.csv.")
    p.add_argument("--sites-out", required=False,
                   help="Optional per-column variability table (TSV).")
    p.add_argument("--label", default="locus", help="Locus or group label for the output.")
    p.add_argument("--expected-haplotypes", type=int, default=4,
                   help="Ploidy; the number of haplotypes a clean sample could show.")
    p.add_argument("--nuclease", default="SpCas9",
                   help=f"Preset nuclease: {', '.join(sorted(NUCLEASES))}.")
    p.add_argument("--pam", default=None,
                   help="PAM motif in IUPAC codes, overriding the preset (e.g. NGG).")
    p.add_argument("--pam-side", default=None, choices=["3prime", "5prime"],
                   help="Which end of the protospacer the PAM sits on.")
    p.add_argument("--secondary-pam", default=None,
                   help="Optional lower-efficiency motif, reported separately "
                        "and labelled (e.g. NAG for SpCas9).")
    p.add_argument("--guide-len", type=int, default=None,
                   help="Protospacer length; defaults to the nuclease's own.")
    p.add_argument("--min-gc", type=float, default=30.0)
    p.add_argument("--max-gc", type=float, default=80.0)
    p.add_argument("--mask", default=None,
                   help="Optional file of reference positions to exclude, one "
                        "'start end' pair (1-based inclusive) per line. Used by "
                        "--mode align to mask indel-adjacent windows.")
    p.add_argument("--low-confidence", action="store_true",
                   help="Force every candidate to be marked low confidence "
                        "(set when upstream diagnostics failed).")
    return p.parse_args(argv)


def classify_columns(seqs: list[str]) -> list[dict]:
    """Label every alignment column as invariant or variable, with a reason."""
    length = len(seqs[0])
    cols = []
    for j in range(length):
        chars = {s[j].upper() for s in seqs}
        has_gap = bool(chars & {"-", "."})
        bases = chars - {"-", "."}
        ambiguous = bool(bases - set("ACGT"))
        if has_gap and bases:
            kind, invariant = "indel", False
        elif has_gap and not bases:
            kind, invariant = "all_gap", False
        elif ambiguous:
            kind, invariant = "ambiguous", False
        elif len(bases) > 1:
            kind, invariant = "snp", False
        else:
            kind, invariant = "invariant", True
        cols.append({
            "col": j,
            "invariant": invariant,
            "kind": kind,
            "base": next(iter(bases)) if len(bases) == 1 and not has_gap else None,
            "observed": "".join(sorted(chars)),
        })
    return cols


def build_reference_map(aligned_ref: str) -> tuple[str, list[int], list[int]]:
    """Map between the ungapped reference haplotype and alignment columns.

    Returns (ungapped sequence, ref_pos -> column, column -> ref_pos).
    """
    ungapped, ref_to_col = [], []
    col_to_ref = []
    pos = -1
    for j, ch in enumerate(aligned_ref):
        if ch in "-.":
            col_to_ref.append(pos)  # column falls after reference base `pos`
        else:
            pos += 1
            ungapped.append(ch.upper())
            ref_to_col.append(j)
            col_to_ref.append(pos)
    return "".join(ungapped), ref_to_col, col_to_ref


def span_invariant(cols, start_col: int, end_col: int) -> bool:
    """True if every alignment column in [start_col, end_col] is invariant.

    Checking the whole column span (not just the reference bases) is what
    catches an insertion present in a non-reference haplotype.
    """
    if start_col < 0 or end_col >= len(cols):
        return False
    return all(cols[j]["invariant"] for j in range(start_col, end_col + 1))


def load_mask(path) -> set[int]:
    masked = set()
    if not path:
        return masked
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.replace(",", " ").split()
            if len(parts) < 2:
                continue
            start, end = int(parts[0]), int(parts[1])
            masked.update(range(start - 1, end))  # store 0-based
    return masked


def max_homopolymer(seq: str) -> int:
    best = run = 1
    for a, b in zip(seq, seq[1:]):
        run = run + 1 if a == b else 1
        best = max(best, run)
    return best if seq else 0


def variable_ref_positions(cols, col_to_ref) -> list[int]:
    return sorted({col_to_ref[c["col"]] for c in cols if not c["invariant"]})


def distance_to_nearest_variant(var_positions: list[int], start: int, end: int) -> int | str:
    """Distance in reference bases from the footprint [start, end] to the
    nearest variable position. 'NA' when the locus has no variable position."""
    if not var_positions:
        return "NA"
    best = None
    for p in var_positions:
        d = 0 if start <= p <= end else (start - p if p < start else p - end)
        best = d if best is None else min(best, d)
    return best


def pam_interval(i: int, guide_len: int, pam_len: int,
                 pam_side: str, strand: str) -> tuple[int, int]:
    """Plus-strand coordinates of the PAM for a protospacer at [i, i+guide_len-1].

    A 3' PAM is downstream of the protospacer when the guide reads along the
    plus strand and upstream when it reads along the minus strand; a 5' PAM
    (Cas12a) is the other way round. Both cases are the same expression.
    """
    downstream = (pam_side == "3prime") == (strand == "+")
    if downstream:
        return i + guide_len, i + guide_len + pam_len - 1
    return i - pam_len, i - 1


def main(argv=None):
    args = parse_args(argv)
    try:
        nuc = resolve_nuclease(args.nuclease, pam=args.pam, pam_side=args.pam_side,
                               secondary_pam=args.secondary_pam,
                               guide_length=args.guide_len)
    except ValueError as exc:
        sys.exit(f"Nuclease configuration problem: {exc}")

    records = read_fasta(args.alignment)
    if not records:
        sys.exit(f"No sequences found in alignment {args.alignment}")

    names = [n.split()[0] for n, _ in records]
    seqs = [s.upper() for _, s in records]
    if len({len(s) for s in seqs}) != 1:
        sys.exit("Alignment rows differ in length -- this is not an aligned FASTA.")

    n_hap = len(seqs)

    # ---- abundance / confidence from the haplotype table ------------------
    abundance, flagged_low = {}, False
    if args.haplotype_table and Path(args.haplotype_table).exists():
        with open(args.haplotype_table) as fh:
            for row in csv.DictReader(fh):
                hid = row.get("haplotype_id", "")
                try:
                    abundance[hid] = float(row.get("frequency", 0) or 0)
                except ValueError:
                    abundance[hid] = 0.0
                if str(row.get("low_confidence", "")).lower() in ("true", "1", "yes"):
                    flagged_low = True

    # Reference frame: the most abundant haplotype, so coordinates mean something.
    ref_idx = 0
    if abundance:
        ranked = sorted(range(n_hap), key=lambda i: -abundance.get(names[i], 0.0))
        ref_idx = ranked[0]
    ref_name = names[ref_idx]

    cols = classify_columns(seqs)
    ref_seq, ref_to_col, col_to_ref = build_reference_map(seqs[ref_idx])
    var_positions = variable_ref_positions(cols, col_to_ref)
    masked = load_mask(args.mask)

    if args.sites_out:
        with open(args.sites_out, "w") as fh:
            fh.write("alignment_col\tref_pos_1based\tstatus\tkind\tobserved\n")
            for c in cols:
                rp = col_to_ref[c["col"]]
                fh.write(f"{c['col'] + 1}\t{rp + 1 if rp >= 0 else 'NA'}\t"
                         f"{'invariant' if c['invariant'] else 'variable'}\t"
                         f"{c['kind']}\t{c['observed']}\n")

    missing = max(0, args.expected_haplotypes - n_hap)
    low_conf_locus = args.low_confidence or flagged_low or missing > 0

    glen = nuc["guide_length"]
    pam_motif = nuc["pam"]
    pam_second = nuc.get("secondary_pam")
    plen = len(pam_motif)
    rows = []
    for i in range(len(ref_seq)):
        if i + glen > len(ref_seq):
            break
        proto_start, proto_end = i, i + glen - 1
        proto_cols = (ref_to_col[proto_start], ref_to_col[proto_end])
        if not span_invariant(cols, proto_cols[0], proto_cols[1]):
            continue

        protospacer_plus = ref_seq[proto_start:proto_end + 1]

        for strand in ("+", "-"):
            p0, p2 = pam_interval(i, glen, plen, nuc["pam_side"], strand)
            if p0 < 0 or p2 >= len(ref_seq):
                continue
            pam_cols = (ref_to_col[p0], ref_to_col[p2])
            pam_plus = ref_seq[p0:p2 + 1]
            if strand == "+":
                pam = pam_plus
                protospacer = protospacer_plus
            else:
                pam = revcomp(pam_plus)
                protospacer = revcomp(protospacer_plus)
            pam_start, pam_end = p0, p2

            if iupac_match(pam, pam_motif):
                pam_class, pam_tier = pam_motif, "primary"
            elif pam_second and iupac_match(pam, pam_second):
                pam_class, pam_tier = pam_second, "secondary"
            else:
                continue

            # The PAM must be invariant too: a guide whose PAM is destroyed in
            # one haplotype will not cut that haplotype.
            if not span_invariant(cols, min(pam_cols), max(pam_cols)):
                continue

            foot_start, foot_end = min(proto_start, pam_start), max(proto_end, pam_end)
            if masked and any(p in masked for p in range(foot_start, foot_end + 1)):
                continue

            gc = gc_percent(protospacer)
            homopolymer = max_homopolymer(protospacer)
            poly_t = "TTTT" in protospacer  # terminates Pol III transcription

            notes = []
            if not (args.min_gc <= gc <= args.max_gc):
                notes.append(f"GC outside {args.min_gc:g}-{args.max_gc:g}%")
            if poly_t:
                notes.append("contains TTTT (poor U6 expression)")
            if homopolymer >= 5:
                notes.append(f"homopolymer run of {homopolymer}")
            if pam_tier == "secondary" and nuc.get("secondary_note"):
                notes.append(nuc["secondary_note"])
            if missing > 0:
                notes.append(f"{missing} of {args.expected_haplotypes} haplotypes not recovered")

            rows.append({
                "locus": args.label,
                "reference_haplotype": ref_name,
                "nuclease": nuc["name"],
                "protospacer_start_1based": proto_start + 1,
                "protospacer_end_1based": proto_end + 1,
                "strand": strand,
                "protospacer": protospacer,
                "pam": pam,
                "pam_class": pam_class,
                "pam_tier": pam_tier,
                "pam_side": nuc["pam_side"],
                "pam_start_1based": pam_start + 1,
                "pam_end_1based": pam_end + 1,
                "gc_percent": round(gc, 1),
                "max_homopolymer": homopolymer,
                "contains_TTTT": poly_t,
                "distance_to_nearest_variable_bp":
                    distance_to_nearest_variant(var_positions, foot_start, foot_end),
                "n_haplotypes_in_alignment": n_hap,
                "n_haplotypes_expected": args.expected_haplotypes,
                "n_haplotypes_missing": missing,
                "low_confidence": low_conf_locus,
                "notes": "; ".join(notes),
            })

    rows.sort(key=lambda r: (r["pam_tier"] != "primary",
                             r["low_confidence"],
                             -(r["distance_to_nearest_variable_bp"]
                               if isinstance(r["distance_to_nearest_variable_bp"], int) else 0)))

    fields = list(rows[0].keys()) if rows else [
        "locus", "reference_haplotype", "nuclease", "protospacer_start_1based",
        "protospacer_end_1based", "strand", "protospacer", "pam", "pam_class",
        "pam_tier", "pam_side", "pam_start_1based", "pam_end_1based",
        "gc_percent", "max_homopolymer", "contains_TTTT",
        "distance_to_nearest_variable_bp", "n_haplotypes_in_alignment",
        "n_haplotypes_expected", "n_haplotypes_missing", "low_confidence", "notes"]
    with open(args.out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)

    primary = sum(1 for r in rows if r["pam_tier"] == "primary")
    secondary = len(rows) - primary
    summary = f"{primary} {pam_motif} candidate(s)"
    if pam_second:
        summary += f" and {secondary} {pam_second}"
    sys.stderr.write(
        f"[{args.label}] {nuc['name']}; {n_hap} haplotype(s); "
        f"{len(var_positions)} variable position(s); {summary}\n")
    if missing > 0:
        warn(f"[{args.label}] only {n_hap} of {args.expected_haplotypes} "
             f"haplotypes recovered -- candidates are provisional.")
    if not rows:
        warn(f"[{args.label}] no invariant {glen} bp window with an adjacent "
             f"{pam_motif} PAM was found.")


if __name__ == "__main__":
    main()
