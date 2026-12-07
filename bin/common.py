"""Shared helpers for the polyploid-guides pipeline.

Kept dependency-light on purpose: only biopython/pandas, both pinned in
environment.yml.
"""
from __future__ import annotations

import gzip
import io
import re
import sys
from dataclasses import dataclass, field

IUPAC = {
    frozenset("A"): "A", frozenset("C"): "C", frozenset("G"): "G", frozenset("T"): "T",
    frozenset("AG"): "R", frozenset("CT"): "Y", frozenset("CG"): "S", frozenset("AT"): "W",
    frozenset("GT"): "K", frozenset("AC"): "M", frozenset("CGT"): "B", frozenset("AGT"): "D",
    frozenset("ACT"): "H", frozenset("ACG"): "V", frozenset("ACGT"): "N",
}

COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVNacgtryswkmbdhvn",
                           "TGCAYRSWMKVHDBNtgcayrswmkvhdbn")

IUPAC_SETS = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}

# Allele-dosage nomenclature. In a 2n organism a haplotype present on k of the
# n homologous copies is expected at k/n of the reads, and these are the
# conventional names for k.
DOSAGE_NAMES = {
    1: "simplex", 2: "duplex", 3: "triplex", 4: "quadruplex",
    5: "quintuplex", 6: "sextuplex", 7: "septuplex", 8: "octuplex",
    9: "nonuplex", 10: "decaplex",
}


def dosage_name(copies: int) -> str:
    """Name for a haplotype carried on `copies` chromosome copies."""
    return DOSAGE_NAMES.get(copies, f"{copies}-plex")


def dosage_classes(ploidy: int) -> dict[str, float]:
    """Expected read fraction for every possible dosage at this ploidy.

    A tetraploid gives the familiar 0.25 / 0.50 / 0.75 / 1.00; a hexaploid
    gives sixths; a diploid gives 0.50 and 1.00.
    """
    if ploidy < 1:
        raise ValueError(f"ploidy must be at least 1, got {ploidy}")
    return {dosage_name(k): k / ploidy for k in range(1, ploidy + 1)}


def default_dosage_tolerance(ploidy: int) -> float:
    """How far an observed frequency may sit from its nearest dosage class.

    Scaled to the class spacing (1/ploidy), not fixed: a flat 0.10 is a
    reasonable 40% of the spacing in a tetraploid but swallows three whole
    classes in an octoploid, where the classes are only 0.125 apart. 0.4 of the
    spacing reproduces the tetraploid default of 0.10 exactly.
    """
    return round(0.4 / ploidy, 4)


def default_min_haplotype_freq(ploidy: int) -> float:
    """Frequency below which a sequence is noise rather than a haplotype.

    Also scaled to 1/ploidy, at a fifth of the lowest real dosage class. For a
    tetraploid this is the long-standing 0.05.
    """
    return round(0.2 / ploidy, 4)


# ---------------------------------------------------------------------------
# Nucleases
#
# A guide is a protospacer plus a PAM that the nuclease must see. The three
# things that vary between nucleases are the PAM motif, which side of the
# protospacer it sits on, and the protospacer length. Presets below; any of the
# three can be overridden in the config.
# ---------------------------------------------------------------------------
NUCLEASES = {
    "SpCas9": {
        "pam": "NGG", "pam_side": "3prime", "guide_length": 20,
        "secondary_pam": "NAG",
        "secondary_note": "NAG PAM: markedly lower cleavage efficiency than NGG",
    },
    "SpCas9-NG": {
        "pam": "NG", "pam_side": "3prime", "guide_length": 20,
    },
    "SpRY": {
        "pam": "NRN", "pam_side": "3prime", "guide_length": 20,
        "secondary_pam": "NYN",
        "secondary_note": "NYN PAM: SpRY cleaves these less efficiently than NRN",
    },
    "SaCas9": {
        "pam": "NNGRRT", "pam_side": "3prime", "guide_length": 21,
    },
    "SaCas9-KKH": {
        "pam": "NNNRRT", "pam_side": "3prime", "guide_length": 21,
    },
    "Cas12a": {
        "pam": "TTTV", "pam_side": "5prime", "guide_length": 23,
    },
}


def resolve_nuclease(name: str | None, pam: str | None = None,
                     pam_side: str | None = None,
                     secondary_pam: str | None = None,
                     guide_length: int | None = None) -> dict:
    """Turn a preset name plus any overrides into a complete nuclease spec."""
    if name and name not in NUCLEASES and not pam:
        raise ValueError(
            f"Unknown nuclease '{name}'. Known presets: "
            f"{', '.join(sorted(NUCLEASES))}. To use another nuclease, set "
            f"'pam' and 'pam_side' in the config instead of a preset name.")
    spec = dict(NUCLEASES.get(name or "SpCas9", {}))
    spec.setdefault("secondary_pam", None)
    spec.setdefault("secondary_note", "")
    spec["name"] = name or "SpCas9"
    if pam:
        spec["pam"] = pam.upper()
        # An explicit PAM replaces the preset's, so its secondary no longer
        # belongs to it unless one was given too.
        if secondary_pam is None:
            spec["secondary_pam"] = None
            spec["secondary_note"] = ""
    if pam_side:
        spec["pam_side"] = pam_side
    if secondary_pam:
        spec["secondary_pam"] = secondary_pam.upper()
        if not spec.get("secondary_note"):
            spec["secondary_note"] = (
                f"{spec['secondary_pam']} PAM: secondary motif, expect lower "
                f"cleavage efficiency")
    if guide_length:
        spec["guide_length"] = int(guide_length)

    for key in ("pam", "pam_side", "guide_length"):
        if not spec.get(key):
            raise ValueError(f"Nuclease specification is missing '{key}'.")
    if spec["pam_side"] not in ("3prime", "5prime"):
        raise ValueError(
            f"pam_side must be '3prime' or '5prime', not '{spec['pam_side']}'.")
    for label in ("pam", "secondary_pam"):
        motif = spec.get(label)
        if motif:
            bad = set(motif.upper()) - set(IUPAC_SETS)
            if bad:
                raise ValueError(
                    f"{label} '{motif}' contains characters that are not IUPAC "
                    f"nucleotide codes: {', '.join(sorted(bad))}")
    if spec.get("secondary_pam") and len(spec["secondary_pam"]) != len(spec["pam"]):
        raise ValueError(
            "The primary and secondary PAM motifs must be the same length "
            f"({spec['pam']} vs {spec['secondary_pam']}), because they occupy "
            "the same window beside the protospacer.")
    return spec


def iupac_match(seq: str, motif: str) -> bool:
    """True if an unambiguous sequence satisfies an IUPAC motif.

    A base that is itself ambiguous never matches: in the align-mode consensus
    an IUPAC code means the haplotypes disagree there, which disqualifies the
    PAM anyway.
    """
    if len(seq) != len(motif):
        return False
    for base, code in zip(seq.upper(), motif.upper()):
        if base not in IUPAC_SETS.get(code, ""):
            return False
    return True


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def smart_open(path, mode="rt"):
    """Open plain or gzipped text transparently."""
    path = str(path)
    if path.endswith(".gz"):
        return gzip.open(path, mode)
    return open(path, mode)


def read_fasta(path) -> list[tuple[str, str]]:
    """Minimal FASTA reader -> [(header, sequence), ...]. Preserves order."""
    records, name, chunks = [], None, []
    with smart_open(path) as fh:
        for line in fh:
            line = line.rstrip("\n\r")
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks)))
                name, chunks = line[1:], []
            else:
                chunks.append(line.strip())
    if name is not None:
        records.append((name, "".join(chunks)))
    return records


def write_fasta(path, records, width: int = 70) -> None:
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")


def count_fastq_reads(path) -> int:
    n = 0
    with smart_open(path) as fh:
        for _ in fh:
            n += 1
    return n // 4


def gc_percent(seq: str) -> float:
    seq = seq.upper()
    if not seq:
        return 0.0
    return 100.0 * sum(c in "GC" for c in seq) / len(seq)


def parse_vsearch_size(header: str) -> int:
    """vsearch encodes abundance as ';size=NNN' in the FASTA header."""
    m = re.search(r"(?:;|^)size=(\d+)", header)
    return int(m.group(1)) if m else 0


def nearest_dosage(freq: float, ploidy: int = 4) -> tuple[str, float]:
    """Return (class name, absolute deviation) for the closest dosage class."""
    best, best_dev = None, None
    for name, expected in dosage_classes(ploidy).items():
        dev = abs(freq - expected)
        if best_dev is None or dev < best_dev:
            best, best_dev = name, dev
    return best, best_dev


class Problem(Exception):
    """A validation failure written in plain English for a non-expert user."""


def die(message: str, hint: str = "") -> "NoReturn":  # noqa: F821
    """Exit with a clear, non-jargon error message."""
    sys.stderr.write("\n" + "=" * 72 + "\n")
    sys.stderr.write("PIPELINE STOPPED\n")
    sys.stderr.write("=" * 72 + "\n\n")
    sys.stderr.write(message.rstrip() + "\n")
    if hint:
        sys.stderr.write("\nWhat to do about it:\n")
        sys.stderr.write(hint.rstrip() + "\n")
    sys.stderr.write("\n" + "=" * 72 + "\n")
    sys.exit(1)


def warn(message: str) -> None:
    sys.stderr.write(f"[warning] {message}\n")
