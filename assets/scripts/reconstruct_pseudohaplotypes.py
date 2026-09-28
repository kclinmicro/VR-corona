#!/usr/bin/env python3
"""
reconstruct_pseudohaplotypes.py

Reconstructs major and minor pseudohaplotype FASTA sequences from a
majority-vote consensus and a LoFreq VCF.

ALGORITHM
---------
Each PASS VCF variant is classified by allele frequency (AF):

  AF >= shared_threshold (default 0.95)
      SHARED: both haplotypes carry the ALT allele

  AF > 0.5  (strict majority)
      MAJOR: major haplotype carries ALT; minor keeps REF

  noise_threshold (default 0.05) <= AF <= 0.5
      MINOR: minor haplotype carries ALT; major keeps REF

  AF < noise_threshold
      NOISE: not applied to either haplotype

  Two ALT alleles at the same position (dual-ALT / triallelic):
      All alleles (including the implied REF) are ranked by frequency.
      Implied REF_AF = max(0, 1 - sum(ALT_AFs_at_this_position)).
      Highest-frequency allele → major (if > 0.5).
      Second-highest allele   → minor (if >= noise_threshold).

  Three or more ALT alleles at one position:
      Top two alleles used as above; extras flagged in report as discarded.

Deletions are represented as '-' in the output sequences (matching the
input consensus convention). Insertions cannot be represented in
reference-coordinate space; they are flagged in the report but not applied.

COVERAGE MASKING
----------------
Wherever the consensus carries 'N' (insufficient coverage), both
haplotypes are set to 'N'. The masking rule:
  consensus 'N' → 'N' in both haplotypes, UNLESS the position is already
  '-' (a structural deletion takes precedence over coverage absence).

VALIDATION
----------
The reconstructed major haplotype is compared against the input consensus.
Any discrepancy is printed and added to the report. The most common cause
is a variant present in the consensus but absent from the VCF (filtered
out or below the LoFreq calling threshold).

INPUTS
------
  --vcf        LoFreq VCF (PASS records with AF= in INFO field)
  --consensus  Majority-vote consensus FASTA with '-' for deletions and
               'N' for insufficient coverage. Must be the same length as
               the reference (reference-coordinate aligned).
  --ref        Reference FASTA used for read alignment and VCF calling
  --output     Output FASTA: record 1 = major haplotype, record 2 = minor
  --report     Per-variant classification TSV (strongly recommended)

USAGE
-----
    python reconstruct_pseudohaplotypes.py \\
        --vcf       snvs.vcf \\
        --consensus ref_majority_dels.fasta \\
        --ref       NC_045512_2.fasta \\
        --output    pseudohaplotypes.fasta \\
        --report    variant_classification.tsv \\
        [--shared-threshold 0.95] \\
        [--noise-threshold  0.05] \\
        [--sample-name      SAMPLE_ID]

DEPENDENCIES
------------
    Python >= 3.8, standard library only.
"""

import argparse
import csv
import re
import sys
from collections import defaultdict
from typing import Dict, List, Optional, Tuple


# ── Category labels ───────────────────────────────────────────────────────────

SHARED    = "shared"
MAJOR     = "major"
MINOR     = "minor"
NOISE     = "noise"
AMBIGUOUS = "ambiguous"
DUAL_ALT  = "dual_alt"
INSERTION = "insertion"
SKIPPED   = "skipped"


# ── Report column order ───────────────────────────────────────────────────────

REPORT_FIELDS = [
    "vcf_pos_1based", "chrom", "ref_allele", "alt_allele", "af",
    "variant_type", "category",
    "major_assignment", "minor_assignment", "notes",
]


# ── I/O helpers ───────────────────────────────────────────────────────────────

def load_fasta_single(path: str) -> Tuple[str, str]:
    """
    Load the first record from a FASTA file.
    Returns (header_without_gt, sequence_uppercase).
    All alphabetic characters are uppercased; '-' characters are preserved.
    """
    header: Optional[str] = None
    parts:  List[str]     = []

    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    break               # stop after the first record
                header = line[1:]
            elif header is not None:
                parts.append(line.upper())

    if header is None:
        sys.exit(f"ERROR: No FASTA records found in {path}")

    return header, "".join(parts)


def parse_vcf(vcf_path: str) -> Dict[int, List[dict]]:
    """
    Parse a LoFreq VCF.  Only PASS records are returned.
    Records with a comma in ALT (multi-allelic) are skipped with a warning.

    Returns dict mapping 0-based reference position to a list of variant
    dicts.  Each dict has keys:
      ref, alt, af, is_del, is_ins, vcf_pos_1based, chrom
    """
    by_pos: Dict[int, List[dict]] = defaultdict(list)

    with open(vcf_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 8:
                continue

            chrom, pos_str, _, ref, alt, _, filt, info = (
                cols[0], cols[1], cols[2], cols[3],
                cols[4], cols[5], cols[6], cols[7],
            )

            if filt != "PASS":
                continue
            if "," in alt:
                print(
                    f"  WARNING: multi-allelic ALT at {chrom}:{pos_str} — skipping",
                    file=sys.stderr,
                )
                continue

            m = re.search(r"AF=([0-9.]+)", info)
            if m is None:
                print(
                    f"  WARNING: no AF field at {chrom}:{pos_str} — skipping",
                    file=sys.stderr,
                )
                continue

            af         = float(m.group(1))
            pos_0based = int(pos_str) - 1        # VCF 1-based → 0-based
            is_indel   = "INDEL" in info
            is_del     = is_indel and len(ref) > len(alt)
            is_ins     = is_indel and len(alt) > len(ref)

            by_pos[pos_0based].append({
                "ref":            ref.upper(),
                "alt":            alt.upper(),
                "af":             af,
                "is_del":         is_del,
                "is_ins":         is_ins,
                "vcf_pos_1based": int(pos_str),
                "chrom":          chrom,
            })

    return dict(by_pos)


# ── Report-row factories ──────────────────────────────────────────────────────

def _snv_row(
    variant:   dict,
    category:  str,
    major_asgn: str,
    minor_asgn: str,
    notes:     str = "",
) -> dict:
    return {
        "vcf_pos_1based":  variant["vcf_pos_1based"],
        "chrom":           variant["chrom"],
        "ref_allele":      variant["ref"],
        "alt_allele":      variant["alt"],
        "af":              f"{variant['af']:.6f}",
        "variant_type":    "SNV",
        "category":        category,
        "major_assignment": major_asgn,
        "minor_assignment": minor_asgn,
        "notes":           notes,
    }


# ── Variant classifiers ───────────────────────────────────────────────────────

def _classify_single_snv(
    pos_0:            int,
    variant:          dict,
    shared_threshold: float,
    noise_threshold:  float,
    major_ov:         Dict[int, str],
    minor_ov:         Dict[int, str],
    report_rows:      List[dict],
) -> None:
    """Classify one biallelic SNV; update overrides and append to report."""
    af  = variant["af"]
    ref = variant["ref"][0]
    alt = variant["alt"][0]

    if af >= shared_threshold:
        major_ov[pos_0] = alt
        minor_ov[pos_0] = alt
        report_rows.append(_snv_row(variant, SHARED, alt, alt))

    elif af > 0.5:
        major_ov[pos_0] = alt
        # minor keeps reference — no override
        report_rows.append(_snv_row(variant, MAJOR, alt, ref))

    elif af >= noise_threshold:
        minor_ov[pos_0] = alt
        # major keeps reference — no override
        report_rows.append(_snv_row(variant, MINOR, ref, alt))

    else:
        report_rows.append(
            _snv_row(
                variant, NOISE, ref, ref,
                notes=f"AF={af:.4f} below noise threshold {noise_threshold}",
            )
        )


def _classify_dual_alt_snv(
    pos_0:            int,
    v1:               dict,
    v2:               dict,
    ref_base:         str,
    shared_threshold: float,
    noise_threshold:  float,
    major_ov:         Dict[int, str],
    minor_ov:         Dict[int, str],
    report_rows:      List[dict],
) -> None:
    """
    Classify two SNV entries at the same position (triallelic / dual-ALT).

    The implied REF allele frequency is included in the ranking so that
    cases where REF is the second-most-common allele are handled correctly.
    """
    # Clamp to [0, 1] to guard against floating-point rounding at AF1+AF2 = 1
    ref_af = max(0.0, 1.0 - v1["af"] - v2["af"])

    alleles = sorted(
        [
            ("REF",  ref_base,      ref_af),
            ("ALT1", v1["alt"][0], v1["af"]),
            ("ALT2", v2["alt"][0], v2["af"]),
        ],
        key=lambda x: x[2],
        reverse=True,
    )

    top_name,   top_base,   top_af   = alleles[0]
    sec_name,   sec_base,   sec_af   = alleles[1]
    third_name, third_base, third_af = alleles[2]

    notes_parts: List[str] = []

    if top_af >= shared_threshold:
        major_ov[pos_0] = top_base
        minor_ov[pos_0] = top_base
        category   = SHARED
        major_base = top_base
        minor_base = top_base

    elif top_af > 0.5:
        major_ov[pos_0] = top_base
        category   = DUAL_ALT
        major_base = top_base

        if sec_af >= noise_threshold:
            minor_ov[pos_0] = sec_base
            minor_base = sec_base
        else:
            # Second allele below noise threshold; minor keeps reference
            minor_base = ref_base
            notes_parts.append(
                f"second allele ({sec_name}={sec_base}) AF={sec_af:.4f} "
                f"below noise threshold; minor keeps REF"
            )

        if third_af >= noise_threshold:
            notes_parts.append(
                f"third allele ({third_name}={third_base}) AF={third_af:.4f} "
                f">= noise threshold but discarded (only two haplotypes reconstructed)"
            )

    else:
        # No allele exceeds 50%: ambiguous, not applied
        category   = AMBIGUOUS
        major_base = ref_base
        minor_base = ref_base
        notes_parts.append(
            f"no allele exceeds 0.5; highest={top_base}:AF={top_af:.4f}. "
            f"Not applied — use co-occurrence analysis to resolve"
        )

    notes = "; ".join(notes_parts)

    for v, role in [(v1, "ALT1"), (v2, "ALT2")]:
        row_notes = f"dual_alt:{role}" + (f"; {notes}" if notes else "")
        report_rows.append(_snv_row(v, category, major_base, minor_base, row_notes))


def _classify_deletion(
    pos_0:            int,
    variant:          dict,
    shared_threshold: float,
    noise_threshold:  float,
    major_ov:         Dict[int, str],
    minor_ov:         Dict[int, str],
    report_rows:      List[dict],
) -> None:
    """
    Classify a deletion VCF record and update overrides.

    VCF convention: REF=GGAGAACGCA, ALT=G means the anchor base G is
    retained and the following 9 bases (GAGAACGCA) are deleted.

    Deleted positions are set to '-' for the haplotype(s) that carry the
    deletion.  Haplotypes that do not carry the deletion retain the
    reference sequence at those positions (no override set).
    """
    ref = variant["ref"]
    alt = variant["alt"]
    af  = variant["af"]

    # Positions that are absent in the ALT allele
    n_kept     = len(alt)       # bases shared at the left (anchor prefix)
    del_range  = range(pos_0 + n_kept, pos_0 + len(ref))
    n_deleted  = len(del_range)
    del_label  = f"del({n_deleted}bp@pos{variant['vcf_pos_1based']})"

    # Check for anchor-base substitution (rare: alt[0] != ref[0])
    anchor_sub = alt[0] != ref[0]

    if af >= shared_threshold:
        if anchor_sub:
            major_ov[pos_0] = alt[0]
            minor_ov[pos_0] = alt[0]
        for dp in del_range:
            major_ov[dp] = "-"
            minor_ov[dp] = "-"
        category   = SHARED
        major_asgn = del_label
        minor_asgn = del_label
        notes      = ""

    elif af > 0.5:
        if anchor_sub:
            major_ov[pos_0] = alt[0]
        for dp in del_range:
            major_ov[dp] = "-"
        category   = MAJOR
        major_asgn = del_label
        minor_asgn = "ref_kept"
        notes      = (
            f"major haplotype carries deletion; "
            f"minor retains REF at {n_deleted} position(s)"
        )

    elif af >= noise_threshold:
        if anchor_sub:
            minor_ov[pos_0] = alt[0]
        for dp in del_range:
            minor_ov[dp] = "-"
        category   = MINOR
        major_asgn = "ref_kept"
        minor_asgn = del_label
        notes      = (
            f"minor haplotype carries deletion; "
            f"major retains REF at {n_deleted} position(s)"
        )

    else:
        category   = NOISE
        major_asgn = "ref_kept"
        minor_asgn = "ref_kept"
        notes      = f"AF={af:.4f} below noise threshold"

    report_rows.append({
        "vcf_pos_1based":  variant["vcf_pos_1based"],
        "chrom":           variant["chrom"],
        "ref_allele":      ref,
        "alt_allele":      alt,
        "af":              f"{af:.6f}",
        "variant_type":    "DELETION",
        "category":        category,
        "major_assignment": major_asgn,
        "minor_assignment": minor_asgn,
        "notes":           notes,
    })


def _report_insertion(variant: dict, report_rows: List[dict]) -> None:
    """Insertions cannot be represented in reference-coordinate space."""
    report_rows.append({
        "vcf_pos_1based":  variant["vcf_pos_1based"],
        "chrom":           variant["chrom"],
        "ref_allele":      variant["ref"],
        "alt_allele":      variant["alt"],
        "af":              f"{variant['af']:.6f}",
        "variant_type":    "INSERTION",
        "category":        INSERTION,
        "major_assignment": "not_applied",
        "minor_assignment": "not_applied",
        "notes": (
            "Insertions cannot be represented in reference-coordinate space; "
            "not applied to either haplotype"
        ),
    })


# ── Override builder ──────────────────────────────────────────────────────────

def build_overrides(
    vcf_by_pos:       Dict[int, List[dict]],
    ref_seq:          str,
    shared_threshold: float,
    noise_threshold:  float,
) -> Tuple[Dict[int, str], Dict[int, str], List[dict]]:
    """
    Iterate over all VCF positions, classify each variant, and populate
    the major and minor override dicts.

    Returns:
      major_ov    — {0-based_pos: base_or_dash} for the major haplotype
      minor_ov    — {0-based_pos: base_or_dash} for the minor haplotype
      report_rows — one classification dict per VCF record
    """
    major_ov:    Dict[int, str] = {}
    minor_ov:    Dict[int, str] = {}
    report_rows: List[dict]     = []

    for pos_0, variant_list in sorted(vcf_by_pos.items()):
        ref_base = ref_seq[pos_0]

        snvs = [v for v in variant_list if not v["is_del"] and not v["is_ins"]]
        dels = [v for v in variant_list if v["is_del"]]
        ins  = [v for v in variant_list if v["is_ins"]]

        # ── SNVs ──────────────────────────────────────────────────────────
        if len(snvs) == 1:
            _classify_single_snv(
                pos_0, snvs[0],
                shared_threshold, noise_threshold,
                major_ov, minor_ov, report_rows,
            )
        elif len(snvs) == 2:
            _classify_dual_alt_snv(
                pos_0, snvs[0], snvs[1], ref_base,
                shared_threshold, noise_threshold,
                major_ov, minor_ov, report_rows,
            )
        elif len(snvs) > 2:
            print(
                f"  WARNING: {len(snvs)} SNV entries at pos {pos_0 + 1} "
                f"— using top two by AF",
                file=sys.stderr,
            )
            by_af = sorted(snvs, key=lambda v: v["af"], reverse=True)
            _classify_dual_alt_snv(
                pos_0, by_af[0], by_af[1], ref_base,
                shared_threshold, noise_threshold,
                major_ov, minor_ov, report_rows,
            )
            for extra in by_af[2:]:
                report_rows.append(
                    _snv_row(
                        extra, NOISE, ref_base, ref_base,
                        notes=f"third-or-higher ALT at pos {pos_0 + 1}; discarded",
                    )
                )

        # ── Deletions ─────────────────────────────────────────────────────
        for del_v in dels:
            n_kept    = len(del_v["alt"])
            del_range = range(pos_0 + n_kept, pos_0 + len(del_v["ref"]))
            conflicts = [p for p in del_range if p in major_ov or p in minor_ov]
            if conflicts:
                report_rows.append({
                    "vcf_pos_1based":  del_v["vcf_pos_1based"],
                    "chrom":           del_v["chrom"],
                    "ref_allele":      del_v["ref"],
                    "alt_allele":      del_v["alt"],
                    "af":              f"{del_v['af']:.6f}",
                    "variant_type":    "DELETION",
                    "category":        SKIPPED,
                    "major_assignment": "skipped",
                    "minor_assignment": "skipped",
                    "notes": (
                        f"overlaps existing override at "
                        f"{len(conflicts)} position(s); skipped"
                    ),
                })
                continue

            _classify_deletion(
                pos_0, del_v,
                shared_threshold, noise_threshold,
                major_ov, minor_ov, report_rows,
            )

        # ── Insertions ────────────────────────────────────────────────────
        for ins_v in ins:
            _report_insertion(ins_v, report_rows)

    return major_ov, minor_ov, report_rows


# ── Sequence construction ─────────────────────────────────────────────────────

def apply_overrides_and_mask(
    ref_seq:   str,
    overrides: Dict[int, str],
    cons_seq:  str,
) -> List[str]:
    """
    Build a haplotype sequence:
      1. Start from the reference.
      2. Apply position overrides (base substitutions and '-' for deletions).
      3. Apply N mask: wherever the consensus has 'N', set to 'N' unless
         the position is already '-' (deletion evidence takes precedence).

    Returns a mutable list of characters.
    """
    seq = list(ref_seq)

    for pos, base in overrides.items():
        seq[pos] = base

    for i, c in enumerate(cons_seq):
        if c == "N" and seq[i] != "-":
            seq[i] = "N"

    return seq


# ── Validation ────────────────────────────────────────────────────────────────

def validate_against_consensus(
    major_seq: List[str],
    cons_seq:  str,
) -> List[str]:
    """
    Compare the reconstructed major haplotype to the consensus.
    Returns one message per discrepant position.

    N positions in the consensus are skipped (they are masked in both
    haplotypes and are therefore always in agreement after masking).
    """
    messages = []
    for i, (m, c) in enumerate(zip(major_seq, cons_seq)):
        if c == "N":
            continue
        if m == c:
            continue
        messages.append(f"pos {i + 1}: major_hap={m!r} consensus={c!r}")
    return messages


# ── Output writers ────────────────────────────────────────────────────────────

def write_fasta(path: str, records: List[Tuple[str, List[str]]]) -> None:
    """Write (header, sequence_chars) records to a FASTA file."""
    with open(path, "w") as fh:
        for header, seq in records:
            fh.write(f">{header}\n")
            seq_str = "".join(seq)
            for i in range(0, len(seq_str), 80):
                fh.write(seq_str[i:i + 80] + "\n")


def write_report(path: str, rows: List[dict]) -> None:
    """Write per-variant classification rows to a TSV, sorted by position."""
    def _sort_key(row: dict) -> int:
        v = str(row.get("vcf_pos_1based", ""))
        return int(v) if v.isdigit() else 10 ** 9

    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=REPORT_FIELDS,
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(sorted(rows, key=_sort_key))


# ── CLI ───────────────────────────────────────────────────────────────────────

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("--vcf",       required=True,
                   help="LoFreq VCF (PASS variants with AF= in INFO)")
    p.add_argument("--consensus", required=True,
                   help="Majority-vote consensus FASTA with '-' for deletions "
                        "and 'N' for insufficient coverage")
    p.add_argument("--ref",       required=True,
                   help="Reference FASTA used for alignment and VCF calling")
    p.add_argument("--output",    required=True,
                   help="Output FASTA: record 1 = major, record 2 = minor")
    p.add_argument("--report",    default=None,
                   help="Per-variant classification TSV (strongly recommended)")
    p.add_argument(
        "--shared-threshold", type=float, default=0.95,
        help="AF >= this → shared by both haplotypes (default: 0.95)",
    )
    p.add_argument(
        "--noise-threshold", type=float, default=0.05,
        help="AF < this → noise, not applied (default: 0.05)",
    )
    p.add_argument(
        "--sample-name", default=None,
        help="Sample name for FASTA headers "
             "(default: first whitespace-delimited token of the consensus header)",
    )
    return p.parse_args()


# ── Entry point ───────────────────────────────────────────────────────────────

def main() -> None:
    args = parse_args()

    # ── Load sequences ────────────────────────────────────────────────────
    print(f"Loading reference:  {args.ref}")
    _, ref_seq = load_fasta_single(args.ref)
    print(f"  {len(ref_seq):,} bp")

    print(f"\nLoading consensus:  {args.consensus}")
    cons_header, cons_seq = load_fasta_single(args.consensus)
    print(
        f"  {len(cons_seq):,} bp | "
        f"{cons_seq.count('-')} dashes | "
        f"{cons_seq.count('N')} Ns"
    )

    if len(ref_seq) != len(cons_seq):
        sys.exit(
            f"ERROR: Reference ({len(ref_seq):,} bp) and consensus "
            f"({len(cons_seq):,} bp) must be the same length.\n"
            f"The consensus must use '-' for deletions (not hard-clipped)."
        )

    non_acgt = sorted(set(c for c in ref_seq if c not in "ACGT"))
    if non_acgt:
        print(
            f"  WARNING: Reference contains non-ACGT character(s): {non_acgt}",
            file=sys.stderr,
        )

    sample_name = args.sample_name or cons_header.split()[0]

    # ── Parse VCF ─────────────────────────────────────────────────────────
    print(f"\nParsing VCF: {args.vcf}")
    vcf_by_pos = parse_vcf(args.vcf)
    n_total    = sum(len(v) for v in vcf_by_pos.values())
    print(f"  {n_total} PASS variants at {len(vcf_by_pos):,} unique positions")

    # ── Validate VCF REF alleles against reference ────────────────────────
    print("\nValidating VCF REF alleles against reference...")
    n_ref_ok  = 0
    n_ref_bad = 0
    for pos_0, vlist in sorted(vcf_by_pos.items()):
        for v in vlist:
            expected = ref_seq[pos_0: pos_0 + len(v["ref"])]
            if v["ref"] == expected:
                n_ref_ok += 1
            else:
                n_ref_bad += 1
                print(
                    f"  WARNING pos {v['vcf_pos_1based']}: "
                    f"VCF REF={v['ref']!r} but reference has {expected!r}",
                    file=sys.stderr,
                )
    if n_ref_bad == 0:
        print(f"  {n_ref_ok} REF alleles verified against reference: OK")
    else:
        print(
            f"  {n_ref_bad} mismatch(es). "
            f"Ensure VCF and reference use the same genome build.",
            file=sys.stderr,
        )

    # ── Classify variants and build overrides ─────────────────────────────
    print(
        f"\nClassifying variants "
        f"(shared >= {args.shared_threshold}, "
        f"noise < {args.noise_threshold})..."
    )
    major_ov, minor_ov, report_rows = build_overrides(
        vcf_by_pos, ref_seq,
        shared_threshold=args.shared_threshold,
        noise_threshold=args.noise_threshold,
    )

    cats: Dict[str, int] = {}
    for row in report_rows:
        cats[row["category"]] = cats.get(row["category"], 0) + 1
    print("  Category summary:")
    for cat in [SHARED, MAJOR, MINOR, NOISE, DUAL_ALT, AMBIGUOUS,
                INSERTION, SKIPPED]:
        if cats.get(cat, 0):
            print(f"    {cat:<12}: {cats[cat]:>4} variant(s)")

    # ── Construct sequences ───────────────────────────────────────────────
    print("\nBuilding major haplotype...")
    major_seq = apply_overrides_and_mask(ref_seq, major_ov, cons_seq)

    print("Building minor haplotype...")
    minor_seq = apply_overrides_and_mask(ref_seq, minor_ov, cons_seq)

    # ── Validate major against consensus ──────────────────────────────────
    print("\nValidating major haplotype against consensus...")
    discrepancies = validate_against_consensus(major_seq, cons_seq)
    if not discrepancies:
        print("  Major haplotype matches consensus exactly: OK")
    else:
        print(f"  {len(discrepancies)} discrepancy/ies (major vs consensus):")
        for d in discrepancies:
            print(f"    {d}")
        for d in discrepancies:
            m = re.match(r"pos (\d+):", d)
            report_rows.append({
                "vcf_pos_1based":  m.group(1) if m else "?",
                "chrom":           "—",
                "ref_allele":      "—",
                "alt_allele":      "—",
                "af":              "—",
                "variant_type":    "VALIDATION",
                "category":        "discrepancy",
                "major_assignment": "—",
                "minor_assignment": "—",
                "notes":           d,
            })

    # ── Sequence statistics ────────────────────────────────────────────────
    def _stats(seq: List[str], label: str) -> None:
        s = "".join(seq)
        print(
            f"  {label:<26}: "
            f"{sum(c in 'ACGT' for c in s):>7,} bases | "
            f"{s.count('-'):>3} deletions | "
            f"{s.count('N'):>5} Ns"
        )

    print("\nOutput sequence statistics:")
    _stats(major_seq, "Major haplotype")
    _stats(minor_seq, "Minor haplotype")

    # ── Write outputs ──────────────────────────────────────────────────────
    major_header = (
        f"{sample_name}_major | "
        f"shared+major variants applied | "
        f"{sum(1 for r in report_rows if r['category'] in (SHARED, MAJOR))} variants"
    )
    minor_header = (
        f"{sample_name}_minor | "
        f"shared+minor variants applied | "
        f"{sum(1 for r in report_rows if r['category'] in (SHARED, MINOR, DUAL_ALT))} variants"
    )

    write_fasta(args.output, [
        (major_header, major_seq),
        (minor_header, minor_seq),
    ])
    print(f"\nHaplotype FASTA written to:       {args.output}")

    if args.report:
        write_report(args.report, report_rows)
        print(f"Classification report written to: {args.report}")


if __name__ == "__main__":
    main()
