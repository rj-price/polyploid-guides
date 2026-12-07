#!/usr/bin/env python
"""Build the self-contained HTML report.

No external CSS, fonts or JavaScript: the file can be emailed or opened from a
USB stick and still renders. Diagnostics come first, candidates second, because
a candidate guide is only as good as the haplotype set behind it.
"""
from __future__ import annotations

import argparse
import csv
import html
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import resolve_nuclease  # noqa: E402

# Colour roles taken from the validated reference palette.
TOKENS = """
  --surface-1: #ffffff; --surface-2: #f7f7f7; --border: #e3e3e3;
  --text-primary: #191919; --text-secondary: #666666;
  --series-1: #257de0; --status-good: #0aac23; --status-warning: #fbb315;
  --status-serious: #f18a59; --status-critical: #dc3c3d;
"""
TOKENS_DARK = """
  --surface-1: #191919; --surface-2: #222222; --border: #383838;
  --text-primary: #efefef; --text-secondary: #9c9c9c;
  --series-1: #338ced; --status-good: #0aac23; --status-warning: #fbb315;
  --status-serious: #f18a59; --status-critical: #dc3c3d;
"""

CSS = """
*, *::before, *::after { box-sizing: border-box; }
body {
  margin: 0; padding: 0 0 4rem;
  font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
  background: var(--surface-2); color: var(--text-primary);
  line-height: 1.55; font-size: 15px;
}
.wrap { max-width: 1100px; margin: 0 auto; padding: 0 1.5rem; }
header.page { background: var(--surface-1); border-bottom: 1px solid var(--border); padding: 2rem 0 1.5rem; margin-bottom: 1.5rem; }
h1 { font-size: 1.6rem; margin: 0 0 .3rem; letter-spacing: -0.01em; }
h2 { font-size: 1.2rem; margin: 2.2rem 0 .8rem; padding-bottom: .4rem; border-bottom: 1px solid var(--border); }
h3 { font-size: 1rem; margin: 1.6rem 0 .6rem; }
.sub { color: var(--text-secondary); font-size: .9rem; }
section.card { background: var(--surface-1); border: 1px solid var(--border); border-radius: 8px; padding: 1.2rem 1.4rem; margin-bottom: 1.2rem; }
table { border-collapse: collapse; width: 100%; font-size: .86rem; }
th, td { text-align: left; padding: .45rem .6rem; border-bottom: 1px solid var(--border); vertical-align: top; }
th { font-weight: 600; color: var(--text-secondary); font-size: .78rem; text-transform: uppercase; letter-spacing: .04em; }
tbody tr:last-child td { border-bottom: none; }
code, .mono { font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; font-size: .85em; }
.scroll { overflow-x: auto; }
.chip { display: inline-block; padding: .1rem .5rem; border-radius: 999px; font-size: .74rem; font-weight: 600; border: 1px solid; white-space: nowrap; }
.chip-good { color: #006c10; border-color: var(--status-good); }
.chip-warn { color: #8a5a00; border-color: var(--status-warning); }
.chip-bad  { color: #a81d1e; border-color: var(--status-critical); }
.callout { border-left: 3px solid var(--status-warning); background: var(--surface-1); border-radius: 0 6px 6px 0; padding: 1rem 1.2rem; margin: 1rem 0; }
.callout.critical { border-left-color: var(--status-critical); }
.callout.info { border-left-color: var(--series-1); }
.callout h3 { margin-top: 0; }
.tiles { display: flex; flex-wrap: wrap; gap: .8rem; margin: .8rem 0 1.2rem; }
.tile { flex: 1 1 140px; background: var(--surface-2); border: 1px solid var(--border); border-radius: 6px; padding: .7rem .9rem; }
.tile .label { font-size: .72rem; text-transform: uppercase; letter-spacing: .04em; color: var(--text-secondary); }
.tile .value { font-size: 1.35rem; font-weight: 650; letter-spacing: -0.02em; margin-top: .15rem; }
.legend { display: flex; gap: 1.1rem; flex-wrap: wrap; font-size: .8rem; color: var(--text-secondary); margin: .2rem 0 .6rem; }
.legend span { display: inline-flex; align-items: center; gap: .35rem; }
.swatch { width: 11px; height: 11px; border-radius: 3px; display: inline-block; }
ul.warn { margin: .4rem 0 0; padding-left: 1.1rem; }
ul.warn li { margin-bottom: .3rem; }
.muted { color: var(--text-secondary); }
.seq { word-break: break-all; font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; font-size: .8rem; }
footer { margin-top: 2.5rem; padding-top: 1rem; border-top: 1px solid var(--border); color: var(--text-secondary); font-size: .82rem; }
"""


def esc(x) -> str:
    return html.escape(str(x))


def read_csv(path):
    p = Path(path)
    if not p.exists():
        return []
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh))


def read_json(path):
    p = Path(path)
    if not p.exists():
        return None
    with open(p) as fh:
        return json.load(fh)


def fmt_pct(x):
    return "n/a" if x is None else f"{float(x) * 100:.1f}%"


def dosage_reference_lines(diag: dict) -> list[tuple[float, str]]:
    """The (fraction, label) pairs to draw behind the bars, for any ploidy.

    At high ploidy the classes crowd together, so only every few lines keeps a
    text label; the lines themselves are all drawn.
    """
    classes = diag.get("dosage_classes") or {}
    if not classes:
        ploidy = int(diag.get("ploidy") or 4)
        classes = {f"{k}/{ploidy}": k / ploidy for k in range(1, ploidy + 1)}
    pairs = sorted(classes.items(), key=lambda kv: kv[1])
    n = len(pairs)
    every = 1 if n <= 6 else max(1, round(n / 4))
    out = []
    for i, (name, frac) in enumerate(pairs):
        labelled = (i % every == 0) or i == n - 1
        if not labelled:
            out.append((float(frac), ""))
        elif n <= 6:
            out.append((float(frac), f"{float(frac):.2f} {name}"))
        else:
            out.append((float(frac), f"{float(frac):.2f}"))
    return out


def dosage_chart(diag: dict) -> str:
    """Horizontal bars of observed haplotype frequency against the dosage
    classes for this ploidy. One measure, so no legend of series -- the two
    colours encode status (on/off class) and carry a text label too."""
    haps = diag.get("haplotypes") or []
    if not haps:
        return '<p class="muted">No haplotypes to plot.</p>'

    # The right margin has to fit the longest possible direct label, which
    # occurs at frequency 1.00 with the off-class marker:
    # "1.000  (123456 reads)   # off dosage class". Without the room the label
    # runs off the edge of the chart.
    row_h, gap, left, right, top = 30, 10, 128, 285, 34
    height = top + len(haps) * (row_h + gap) + 34
    width = 920
    plot_w = width - left - right

    parts = [
        f'<svg viewBox="0 0 {width} {height}" width="100%" role="img" '
        f'aria-label="Observed haplotype frequencies against expected dosage classes" '
        f'style="max-width:{width}px">']

    # Dosage reference lines, recessive, behind the bars.
    for frac, label in dosage_reference_lines(diag):
        x = left + plot_w * frac
        parts.append(
            f'<line x1="{x:.1f}" y1="{top - 8}" x2="{x:.1f}" y2="{height - 34}" '
            f'stroke="var(--border)" stroke-width="1" stroke-dasharray="3 3"/>')
        if label:
            parts.append(
                f'<text x="{x:.1f}" y="{top - 14}" text-anchor="middle" font-size="10.5" '
                f'fill="var(--text-secondary)">{esc(label)}</text>')

    for i, h in enumerate(haps):
        y = top + i * (row_h + gap)
        freq = float(h.get("frequency", 0) or 0)
        ok = bool(h.get("dosage_consistent"))
        colour = "var(--series-1)" if ok else "var(--status-serious)"
        bar_w = max(2.0, plot_w * freq)
        hid = esc(h.get("haplotype_id", ""))
        short = hid.split("_")[-1]
        reads = h.get("read_count", 0)
        cls = h.get("nearest_dosage_class", "")
        dev = h.get("dosage_deviation", 0)

        parts.append(
            f'<text x="{left - 10}" y="{y + row_h * 0.68:.1f}" text-anchor="end" '
            f'font-size="12" fill="var(--text-primary)">{esc(short)}</text>')
        parts.append(
            f'<rect x="{left}" y="{y}" width="{bar_w:.1f}" height="{row_h}" rx="4" '
            f'fill="{colour}"><title>{hid}: frequency {freq:.3f} from {reads} reads; '
            f'nearest class {esc(cls)} (deviation {dev})</title></rect>')
        label = f"{freq:.3f}  ({reads} reads)"
        if not ok:
            label += "   ▲ off dosage class"
        parts.append(
            f'<text x="{left + bar_w + 8:.1f}" y="{y + row_h * 0.68:.1f}" font-size="11.5" '
            f'fill="var(--text-primary)">{esc(label)}</text>')

    parts.append(
        f'<line x1="{left}" y1="{height - 34}" x2="{left + plot_w}" y2="{height - 34}" '
        f'stroke="var(--border)" stroke-width="1"/>')
    parts.append(
        f'<text x="{left + plot_w / 2:.0f}" y="{height - 12}" text-anchor="middle" '
        f'font-size="11" fill="var(--text-secondary)">Observed frequency within sample</text>')
    parts.append("</svg>")

    legend = (
        '<div class="legend">'
        '<span><i class="swatch" style="background:var(--series-1)"></i>'
        'within tolerance of a dosage class</span>'
        '<span><i class="swatch" style="background:var(--status-serious)"></i>'
        '▲ off dosage class — check for amplification bias or dropout</span>'
        "</div>")
    return legend + "".join(parts)


def status_chip(diag: dict) -> str:
    n, exp = diag.get("n_haplotypes_recovered", 0), diag.get("n_haplotypes_expected", 4)
    if n == 0:
        return '<span class="chip chip-bad">FAILED</span>'
    if n < exp:
        return f'<span class="chip chip-bad">{n} of {exp} haplotypes</span>'
    if diag.get("low_confidence"):
        return '<span class="chip chip-warn">check diagnostics</span>'
    return f'<span class="chip chip-good">{n} of {exp} haplotypes</span>'


def guide_table(rows, limit=50, empty_message: str = "", guide_len: int = 20) -> str:
    if not rows:
        return f'<p class="muted">{empty_message}</p>' if empty_message else (
            f'<p class="muted">No invariant {guide_len} bp window with an adjacent '
            'PAM was found. See the diagnostics above before concluding the locus '
            'has no targetable site.</p>')
    cols = [("protospacer", "Protospacer (5'&rarr;3')"), ("pam", "PAM"),
            ("pam_class", "Motif"), ("pam_tier", "Tier"), ("strand", "Strand"),
            ("protospacer_start_1based", "Start"), ("protospacer_end_1based", "End"),
            ("gc_percent", "GC%"),
            ("distance_to_nearest_variable_bp", "Dist. to variant (bp)"),
            ("n_haplotypes_missing", "Haps missing"),
            ("low_confidence", "Low conf."), ("notes", "Notes")]
    out = ['<div class="scroll"><table><thead><tr>']
    out += [f"<th>{h}</th>" for _, h in cols]
    out.append("</tr></thead><tbody>")
    for r in rows[:limit]:
        out.append("<tr>")
        for key, _ in cols:
            v = r.get(key, "")
            if key == "protospacer":
                out.append(f'<td class="mono">{esc(v)}</td>')
            elif key == "low_confidence":
                bad = str(v).lower() in ("true", "1", "yes")
                out.append(f'<td>{"<span class=chip chip-warn>yes</span>" if bad else "no"}</td>')
            else:
                out.append(f"<td>{esc(v)}</td>")
        out.append("</tr>")
    out.append("</tbody></table></div>")
    if len(rows) > limit:
        out.append(f'<p class="muted">Showing the first {limit} of {len(rows)} '
                   f'candidates. The full list is in the CSV.</p>')
    return "".join(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--diagnostics", nargs="+", required=True,
                    help="One *.diagnostics.json per sample.")
    ap.add_argument("--haplotype-tables", nargs="*", default=[])
    ap.add_argument("--guide-csvs", nargs="*", default=[])
    ap.add_argument("--crosslocus-csv", default=None)
    ap.add_argument("--crosslocus-alignment", default=None)
    ap.add_argument("--mode", default="haplotype")
    ap.add_argument("--ploidy", type=int, default=4)
    ap.add_argument("--nuclease", default="SpCas9")
    ap.add_argument("--pam", default=None)
    ap.add_argument("--pam-side", default=None)
    ap.add_argument("--secondary-pam", default=None)
    ap.add_argument("--guide-len", dest="guide_length", type=int, default=None)
    ap.add_argument("--species", default="",
                    help="Optional organism name, used only in the report heading.")
    ap.add_argument("--run-id", default="")
    ap.add_argument("--versions", default=None)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    diags = [d for d in (read_json(p) for p in args.diagnostics) if d]
    diags.sort(key=lambda d: (d.get("sample", ""), d.get("locus", "")))
    guides = {Path(p).name.split(".")[0]: read_csv(p) for p in args.guide_csvs}
    cross = read_csv(args.crosslocus_csv) if args.crosslocus_csv else []
    generated = datetime.now(timezone.utc).astimezone().strftime("%Y-%m-%d %H:%M %Z")

    # Resolved exactly as call_guides.py resolves it, from the same arguments,
    # so the heading always describes the search that was actually run.
    nuc = resolve_nuclease(args.nuclease, pam=args.pam, pam_side=args.pam_side,
                           secondary_pam=args.secondary_pam,
                           guide_length=args.guide_length)
    args.pam = nuc["pam"]
    ploidy = diags[0].get("ploidy", args.ploidy) if diags else args.ploidy
    glen = nuc["guide_length"]
    n_ok = sum(1 for d in diags
               if d.get("n_haplotypes_recovered") == d.get("n_haplotypes_expected")
               and not d.get("low_confidence"))
    total_guides = sum(len(v) for v in guides.values())
    primary = sum(1 for v in guides.values() for r in v
                  if r.get("pam_tier", "primary") == "primary")
    subject = f"{args.species} " if args.species else ""
    classes_text = " / ".join(f"{k / ploidy:.3g}" for k in range(1, ploidy + 1))

    H = [f"""<!DOCTYPE html>
<html lang="en-GB"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Polyploid amplicon guide report{(' - ' + esc(args.run_id)) if args.run_id else ''}</title>
<style>
:root {{ color-scheme: light; {TOKENS} }}
@media (prefers-color-scheme: dark) {{ :root:where(:not([data-theme="light"])) {{ color-scheme: dark; {TOKENS_DARK} }} }}
:root[data-theme="dark"] {{ color-scheme: dark; {TOKENS_DARK} }}
{CSS}
</style></head><body>
<header class="page"><div class="wrap">
<h1>CRISPR guide candidates invariant across all {esc(subject)}haplotypes</h1>
<p class="sub">Ploidy <strong>{esc(ploidy)}</strong> &middot; nuclease
<strong>{esc(args.nuclease)}</strong> ({esc(args.pam)} PAM, {glen} bp protospacer)
&middot; method <strong>{esc(args.mode)}</strong> &middot; generated {esc(generated)}
{(" &middot; run " + esc(args.run_id)) if args.run_id else ""}</p>
</div></header>
<div class="wrap">"""]

    # ---------------- Read this first -----------------------------------
    H.append(f"""
<section class="card">
<div class="tiles">
  <div class="tile"><div class="label">Samples analysed</div><div class="value">{len(diags)}</div></div>
  <div class="tile"><div class="label">Full haplotype sets</div><div class="value">{n_ok} / {len(diags)}</div></div>
  <div class="tile"><div class="label">Candidate guides</div><div class="value">{total_guides}</div></div>
  <div class="tile"><div class="label">With {esc(args.pam)} PAM</div><div class="value">{primary}</div></div>
</div>

<div class="callout critical">
<h3>Read this before you trust any guide below</h3>
<p>A guide is only invariant across the haplotypes that were actually
<em>recovered</em>. If a haplotype failed to amplify, its sequence never entered
the comparison, and a site that looks perfectly conserved here may in fact carry
a mismatch on that missing copy. The guide would then cut some of the {ploidy}
chromosome copies and leave the rest intact.</p>
<p>Two things cause this, and neither shows up as an error:</p>
<ul class="warn">
<li><strong>Allele dropout at a primer site.</strong> A SNP under a primer stops
that haplotype amplifying. The remaining haplotypes still produce a clean,
high-depth, convincing result.</li>
<li><strong>Biased amplification.</strong> One haplotype amplifies more
efficiently, so the observed frequencies drift away from the expected dosage
classes ({classes_text}) even when all {ploidy} copies are present.</li>
</ul>
<p>The dosage column below is the main evidence on this point. Frequencies that
sit near the expected classes support the haplotype set; frequencies that do not
are a reason to repeat the PCR with a different primer pair before committing to
a guide.</p>
<p><strong>Fewer than {ploidy} haplotypes is not automatically a failure.</strong>
A polyploid can genuinely carry the same sequence on two or more of its {ploidy}
chromosome copies. That case and allele dropout look identical in this data. To
tell them apart you need an independent primer pair or an orthogonal assay.</p>
</div>
</section>""")

    # ---------------- Diagnostics table ---------------------------------
    H.append("""<h2>Dropout diagnostics</h2>
<section class="card"><div class="scroll"><table>
<thead><tr><th>Sample</th><th>Locus</th><th>Status</th><th>Haplotypes</th>
<th>Depth after trimming</th><th>Merge rate</th><th>Dosage consistent</th></tr></thead><tbody>""")
    for d in diags:
        H.append(
            f"<tr><td><strong>{esc(d.get('sample'))}</strong></td>"
            f"<td>{esc(d.get('locus'))}</td>"
            f"<td>{status_chip(d)}</td>"
            f"<td>{esc(d.get('n_haplotypes_recovered'))} of "
            f"{esc(d.get('n_haplotypes_expected'))}</td>"
            f"<td>{esc(d.get('depth_after_trimming'))}</td>"
            f"<td>{fmt_pct(d.get('merge_rate'))}</td>"
            f"<td>{'yes' if d.get('dosage_consistent') else '<strong>no</strong>'}</td></tr>")
    H.append("</tbody></table></div></section>")

    # ---------------- Per sample ----------------------------------------
    H.append("<h2>Per-sample detail</h2>")
    for d in diags:
        sample, locus = d.get("sample"), d.get("locus")
        H.append(f'<section class="card"><h3>{esc(sample)} &middot; {esc(locus)} '
                 f'{status_chip(d)}</h3>')
        H.append(f"""<div class="tiles">
<div class="tile"><div class="label">Haplotypes recovered</div><div class="value">{esc(d.get('n_haplotypes_recovered'))}</div></div>
<div class="tile"><div class="label">Depth after trimming</div><div class="value">{esc(d.get('depth_after_trimming'))}</div></div>
<div class="tile"><div class="label">Merge rate</div><div class="value">{fmt_pct(d.get('merge_rate'))}</div></div>
<div class="tile"><div class="label">Discarded as noise</div><div class="value">{esc(d.get('n_haplotypes_discarded_as_noise'))}</div></div>
</div>""")
        if d.get("warnings"):
            H.append('<div class="callout"><h3>Warnings for this sample</h3><ul class="warn">')
            H += [f"<li>{esc(w)}</li>" for w in d["warnings"]]
            H.append("</ul></div>")
        H.append("<h3>Observed dosage</h3>")
        H.append(dosage_chart(d))
        haps = d.get("haplotypes") or []
        if haps:
            H.append('<div class="scroll"><table><thead><tr><th>Haplotype</th>'
                     "<th>Length (bp)</th><th>Reads</th><th>Frequency</th>"
                     "<th>Nearest class</th><th>Expected</th><th>Deviation</th>"
                     "<th>Consistent</th></tr></thead><tbody>")
            for h in haps:
                H.append(
                    f"<tr><td class=\"mono\">{esc(h.get('haplotype_id'))}</td>"
                    f"<td>{esc(h.get('length_bp'))}</td><td>{esc(h.get('read_count'))}</td>"
                    f"<td>{esc(h.get('frequency'))}</td>"
                    f"<td>{esc(h.get('nearest_dosage_class'))}</td>"
                    f"<td>{esc(h.get('expected_frequency'))}</td>"
                    f"<td>{esc(h.get('dosage_deviation'))}</td>"
                    f"<td>{'yes' if h.get('dosage_consistent') else '<strong>no</strong>'}</td></tr>")
            H.append("</tbody></table></div>")
        H.append("</section>")

    # ---------------- Guides --------------------------------------------
    H.append("<h2>Candidate guides, per locus</h2>")
    H.append(f'<p class="sub">Every {glen} bp window that is identical across all '
             f'recovered haplotypes and carries an adjacent PAM on either strand. '
             f'Primary-motif ({esc(args.pam)}) candidates are listed first; any '
             f'secondary-motif candidates are labelled in the Tier column and cut '
             f'less efficiently.</p>')
    for name in sorted(guides):
        rows = guides[name]
        H.append(f'<section class="card"><h3>{esc(name)}</h3>'
                 f'{guide_table(rows, guide_len=glen)}</section>')

    if args.crosslocus_csv:
        H.append("<h2>Guides shared across all loci</h2>")
        H.append('<p class="sub">Windows invariant across every haplotype of every locus '
                 'at once &mdash; a single guide that would cut all of them. These come '
                 'from one alignment of all loci together, so check that alignment before '
                 'using them: paralogues that have diverged may align poorly, and a poor '
                 'alignment can manufacture apparent conservation.</p>')
        cross_empty = (
            f"No {glen} bp window is invariant across every haplotype of every locus, "
            "so no single guide would cut them all. For loci that are separate genes "
            "rather than close copies of one gene, this is the expected result: they "
            "have simply diverged too far to share a conserved protospacer and PAM. "
            "The per-locus candidates above are unaffected.")
        H.append('<section class="card">'
                 + guide_table(cross, empty_message=cross_empty, guide_len=glen)
                 + "</section>")

    # ---------------- Limits --------------------------------------------
    H.append("""<h2>What this report does not tell you</h2>
<section class="card">
<div class="callout critical">
<h3>No off-target screening has been done</h3>
<p>Every candidate above was judged only against the haplotypes of the amplicon
sequenced here, which is a few hundred base pairs out of a whole genome. A guide
listed as a candidate may still have close matches elsewhere in that genome, and
this pipeline has no way of knowing: it never sees anything outside the
amplicon.</p>
<p><strong>Before ordering anything</strong>, put the protospacers through
<a href="http://crispor.gi.ucsc.edu/">CRISPOR</a> or an equivalent tool against a
reference assembly for your organism, and select on the off-target score as well
as on the conservation reported here.</p>
</div>
<div class="callout info">
<h3>Other limits</h3>
<ul class="warn">
<li>Conservation is assessed only across the amplicon. Nothing outside the
primer sites was examined, and the primer sites themselves are trimmed off and
never tested.</li>
<li>No cutting-efficiency model is applied. GC content and a TTTT check are
reported, but on-target activity scores are not.</li>
<li>Chromatin state, methylation and expression are not considered.</li>
<li>In <code>--mode align</code> the consensus is IUPAC-coded and cannot
represent indels; windows next to indels are masked and excluded.</li>
</ul>
</div>
</section>""")

    versions = read_json(args.versions) if args.versions else None
    H.append("<footer><p>")
    if versions:
        H.append("Tool versions: " + ", ".join(
            f"{esc(k)} {esc(v)}" for k, v in sorted(versions.items())) + ". ")
    H.append("Generated by the polyploid-guides pipeline. This report is self-contained: "
             "it loads nothing from the internet.</p></footer>")
    H.append("</div></body></html>")

    Path(args.out).write_text("".join(H), encoding="utf-8")
    print(f"Report written to {args.out}")


if __name__ == "__main__":
    main()
