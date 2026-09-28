#!/usr/bin/env python3
"""
validate_dual_infection.py

Validates dual viral infection by classifying BAM reads per amplicon based
on allele patterns at discriminating positions from a LoFreq VCF.

APPROACH
--------
A LoFreq VCF contains SNVs with allele frequencies (AF).  Intermediate-AF
variants (e.g. 0.05 < AF < 0.95) represent positions where the two
haplotypes carry different alleles.  For each such discriminating position,
the majority allele belongs to the major haplotype and the minority allele
to the minor haplotype.  By checking which alleles an individual read carries
at ALL discriminating positions it spans, we can assign the read to a
haplotype without full haplotype reconstruction or sequence alignment.

READ CLASSIFICATION (per amplicon)
-----------------------------------
  MAJOR        — carries the major allele at every discriminating position
                 it covers (no minor alleles observed)
  MINOR        — carries the minor allele at every discriminating position
                 it covers (no major alleles observed)
  CHIMERIC     — carries major allele at some positions, minor at others
                 (PCR recombination artefact: the read crossed templates)
  UNINFORMATIVE— carries a third allele (not REF or ALT) at any position
                 (sequencing error or genuine third variant)

Reads that cover no discriminating positions are tallied separately
(n_no_disc) and excluded from classification counts.

KEY ADVANTAGES OVER HAPLOTYPE-SEQUENCE APPROACHES
---------------------------------------------------
  - No sequence alignment of haplotypes required
  - VCF positions used directly: coordinates are exact
  - Indels handled natively (deletions checked by probe position)
  - CHIMERIC explicitly distinguishes PCR recombination from noise
  - Shared mutations (AF >= shared_threshold) correctly excluded

USAGE
-----
    python validate_dual_infection.py \\
        --bam    REF_aln.bam \\
        --vcf    results/.../variants/SNVs/snvs.vcf \\
        --bed    nCoV-2019.insert.bed \\
        --output dual_infection_report.tsv \\
        [--shared-threshold  0.95] \\
        [--major-threshold   0.55] \\
        [--noise-threshold   0.05] \\
        [--min-base-quality  20] \\
        [--min-reads         20] \\
        [--amp-start-slop    50] \\
        [--n-bootstrap       10000] \\
        [--seed              42] \\
        [--per-read-output   reads_detail.tsv]

NOTES
-----
  - BAM must be sorted and indexed (.bai must exist alongside)
  - VCF must be LoFreq format with AF= in the INFO field; only PASS
    variants are used
  - BED must be the INSERT bed (primer-trimmed amplicon coordinates),
    NOT the primer BED
  - All positions are 0-based in the BED file and in internal logic;
    output reports 1-based positions consistent with VCF/IGV conventions
  - Amplicons that contain no discriminating sites are reported but
    produce only zero counts — this is expected for conserved regions

DEPENDENCIES
------------
    conda install -c bioconda pysam
    (math, random, statistics, csv, dataclasses: stdlib)

STATISTICAL METHODS
-------------------
  Per-amplicon Wilson 95% CI
      Shown in the TSV output for each amplicon.  Assumes read-level
      independence within the amplicon — overconfident but useful as a
      quick per-amplicon reference.

  Cluster bootstrap 95% CI  (primary reported CI)
      Resamples amplicons (not reads) with replacement.  Correctly
      propagates intra-amplicon read correlation (shared PCR batch,
      primer pair) into the confidence interval.  This is the recommended
      CI for the global minor haplotype fraction estimate.

  Permutation test of consistency
      Tests H0: per-amplicon minor fractions are consistent with random
      assignment from a common binomial rate (no systematic genome-wide
      signal).  The test statistic is the weighted variance of per-amplicon
      minor fractions.  Low p-value (< 0.05) indicates the minor fraction
      is more uniform across the genome than expected by chance, which is
      the expected signature of a genuine minority haplotype at a consistent
      mixture ratio.
"""

import argparse
import csv
import math
import random
import statistics
import sys
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Set, Tuple

try:
    import pysam
except ImportError:
    sys.exit("ERROR: pysam not found.  conda install -c bioconda pysam")


# ─────────────────────────────────────────────────────────────────────────────
# Constants
# ─────────────────────────────────────────────────────────────────────────────

READ_MAJOR         = "MAJOR"
READ_MINOR         = "MINOR"
READ_CHIMERIC      = "CHIMERIC"
READ_UNINFORMATIVE = "UNINFORMATIVE"

# Sentinel returned by get_allele_at_site when the read carries neither
# REF nor ALT (e.g. a third base, or an unexpected deletion at a SNP site).
ALLELE_OTHER = "OTHER"


# ─────────────────────────────────────────────────────────────────────────────
# Data structures
# ─────────────────────────────────────────────────────────────────────────────

@dataclass
class Amplicon:
    chrom: str
    start: int      # 0-based inclusive
    end:   int      # 0-based exclusive
    name:  str = ""

    @property
    def length(self) -> int:
        return self.end - self.start


@dataclass
class DiscriminatingSite:
    """
    A VCF position where the two haplotypes carry different alleles.

    major_allele / minor_allele are stored explicitly rather than being
    derived from a major_is_alt flag.  This correctly handles the case
    where BOTH haplotypes carry a non-reference allele at the same
    position (e.g. REF=A, major=T, minor=G), which appears as two
    separate VCF rows at the same coordinate in a LoFreq output.

    is_snp=True  : both major_allele and minor_allele are single bases;
                   allele detected by reading the base at ref_pos.
    is_snp=False : at least one allele differs in length from ref_allele
                   (deletion); allele detected by probing the first
                   position that would be deleted.
                   Insertions (len(alt) > len(ref)) are not assessed.

    ref_allele is kept to support deletion probe-position calculation.
    """
    pos:          int    # 0-based reference position (VCF POS - 1)
    chrom:        str
    ref_allele:   str    # reference allele from VCF
    major_allele: str    # allele carried by major haplotype
    minor_allele: str    # allele carried by minor haplotype
    af_major:     float  # allele frequency of major allele
    af_minor:     float  # allele frequency of minor allele
    is_snp:       bool

    @property
    def label(self) -> str:
        """Human-readable summary for the disc_positions column."""
        def trim(s: str) -> str:
            return s[:5] + ".." if len(s) > 5 else s
        return (f"{self.pos + 1}:{trim(self.major_allele)}/{trim(self.minor_allele)}"
                f":AF={self.af_major:.2f}/{self.af_minor:.2f}")


@dataclass
class AmpliconResult:
    amplicon:         Amplicon
    disc_sites:       List[DiscriminatingSite] = field(default_factory=list)

    # Read counts — mutually exclusive categories
    n_major:          int = 0
    n_minor:          int = 0
    n_chimeric:       int = 0
    n_uninformative:  int = 0

    # Reads that passed filters but covered no discriminating sites
    n_no_disc:        int = 0
    # Reads removed by alignment or start-position filters
    n_filtered_align: int = 0

    ci_minor_low:  float = 0.0
    ci_minor_high: float = 0.0

    # ── Derived counts ───────────────────────────────────────────────────

    @property
    def n_total(self) -> int:
        """Reads covering ≥1 discriminating site (the classification denominator)."""
        return self.n_major + self.n_minor + self.n_chimeric + self.n_uninformative

    @property
    def n_discriminating(self) -> int:
        return len(self.disc_sites)

    # ── Fractions (guard against zero denominator) ───────────────────────

    def _frac(self, n: int) -> float:
        return n / self.n_total if self.n_total else 0.0

    @property
    def frac_major(self)        -> float: return self._frac(self.n_major)
    @property
    def frac_minor(self)        -> float: return self._frac(self.n_minor)
    @property
    def frac_chimeric(self)     -> float: return self._frac(self.n_chimeric)
    @property
    def frac_uninformative(self)-> float: return self._frac(self.n_uninformative)


# ─────────────────────────────────────────────────────────────────────────────
# I/O helpers
# ─────────────────────────────────────────────────────────────────────────────

def read_bed(path: str) -> List[Amplicon]:
    """Parse a BED file and return Amplicon objects (0-based coordinates)."""
    amplicons = []
    with open(path) as fh:
        for lineno, line in enumerate(fh, 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 3:
                print(f"  WARNING: BED line {lineno} has <3 columns, skipping",
                      file=sys.stderr)
                continue
            chrom = cols[0]
            try:
                start, end = int(cols[1]), int(cols[2])
            except ValueError:
                print(f"  WARNING: BED line {lineno} has non-integer coords, skipping",
                      file=sys.stderr)
                continue
            name = cols[3] if len(cols) > 3 else f"{chrom}:{start + 1}-{end}"
            amplicons.append(Amplicon(chrom=chrom, start=start, end=end, name=name))
    return amplicons


def _parse_af(info: str) -> Optional[float]:
    """Extract AF= value from a VCF INFO field string."""
    for field_str in info.split(";"):
        if field_str.startswith("AF="):
            try:
                return float(field_str[3:])
            except ValueError:
                return None
    return None


def parse_lofreq_vcf(
    vcf_path:         str,
    noise_threshold:  float,
    major_threshold:  float,
    shared_threshold: float,
) -> Tuple[List[DiscriminatingSite], dict]:
    """
    Parse a LoFreq VCF and classify variants by AF.

    Returns:
      disc_sites  — list of DiscriminatingSite (discriminating variants only)
      stats       — dict with counts for each category (for reporting)

    Only PASS variants with a parseable AF= field are processed.
    Multi-allelic records (ALT contains ',') are skipped.

    TWO-PASS APPROACH
    -----------------
    Pass 1 collects all PASS variants.
    Pass 2 groups by (chrom, pos) and resolves:

      Single variant at a position — standard biallelic:
        AF >= shared_threshold         → shared (not discriminating)
        AF >= major_threshold          → major carries ALT
        AF <= 1 - major_threshold      → minor carries ALT (major keeps REF)
        AF between thresholds          → ambiguous, skipped

      Two variants at the same position — possible dual-ALT:
        Both in discriminating range (one major, one minor) → merged into a
        single DiscriminatingSite where major_allele=ALT1, minor_allele=ALT2.
        This correctly handles the case REF=A / major=T / minor=G which
        LoFreq reports as two separate rows (A>T AF=0.65 and A>G AF=0.35).
        Other combinations (both shared, both noise, etc.) are handled
        individually; incompatible pairs are skipped with a warning.

      Three or more variants at a position → skipped with a warning.
    """
    from collections import defaultdict, namedtuple

    _Raw = namedtuple("_Raw", ["pos", "chrom", "ref", "alt", "af"])

    stats = {
        "shared": 0, "disc_standard": 0, "disc_dual_alt": 0,
        "noise": 0, "ambiguous": 0, "skipped": 0,
    }

    # ── Pass 1: collect all PASS variants ────────────────────────────────
    raw_variants: List = []

    with open(vcf_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 8:
                stats["skipped"] += 1
                continue

            chrom, pos_str, _, ref, alt, _, filt, info = (
                cols[0], cols[1], cols[2], cols[3], cols[4],
                cols[5], cols[6], cols[7]
            )

            if filt != "PASS":
                continue
            if "," in alt:          # LoFreq is biallelic; skip any edge cases
                stats["skipped"] += 1
                continue

            af = _parse_af(info)
            if af is None:
                print(f"  WARNING: No AF at {chrom}:{pos_str}, skipping",
                      file=sys.stderr)
                stats["skipped"] += 1
                continue

            raw_variants.append(_Raw(
                pos=int(pos_str) - 1,   # 0-based
                chrom=chrom,
                ref=ref,
                alt=alt,
                af=af,
            ))

    # ── Pass 2: group by (chrom, pos) and resolve ─────────────────────────
    by_pos: Dict = defaultdict(list)
    for v in raw_variants:
        by_pos[(v.chrom, v.pos)].append(v)

    disc_sites: List[DiscriminatingSite] = []

    def _af_category(af: float) -> str:
        if af >= shared_threshold:             return "shared"
        if af <= noise_threshold:              return "noise"
        if af >= major_threshold:              return "major"
        if af <= 1.0 - major_threshold:        return "minor"
        return "ambiguous"

    for (chrom, pos), variants in sorted(by_pos.items()):

        if len(variants) > 2:
            print(f"  WARNING: {len(variants)} variants at {chrom}:{pos + 1}"
                  f" — skipping all", file=sys.stderr)
            stats["skipped"] += len(variants)
            continue

        if len(variants) == 1:
            v   = variants[0]
            cat = _af_category(v.af)

            if cat == "shared":
                stats["shared"] += 1

            elif cat == "noise":
                stats["noise"] += 1

            elif cat == "ambiguous":
                stats["ambiguous"] += 1

            elif cat == "major":
                # Major haplotype carries ALT; minor keeps REF
                disc_sites.append(DiscriminatingSite(
                    pos=pos, chrom=chrom, ref_allele=v.ref,
                    major_allele=v.alt, minor_allele=v.ref,
                    af_major=v.af, af_minor=1.0 - v.af,
                    is_snp=(len(v.ref) == 1 and len(v.alt) == 1),
                ))
                stats["disc_standard"] += 1

            else:   # minor
                # Minor haplotype carries ALT; major keeps REF
                disc_sites.append(DiscriminatingSite(
                    pos=pos, chrom=chrom, ref_allele=v.ref,
                    major_allele=v.ref, minor_allele=v.alt,
                    af_major=1.0 - v.af, af_minor=v.af,
                    is_snp=(len(v.ref) == 1 and len(v.alt) == 1),
                ))
                stats["disc_standard"] += 1

        else:   # len(variants) == 2
            v1, v2 = variants
            cat1, cat2 = _af_category(v1.af), _af_category(v2.af)

            # Dual-ALT: one variant is "major" and the other is "minor"
            # (both haplotypes carry non-reference alleles at this position)
            if {cat1, cat2} == {"major", "minor"}:
                v_maj = v1 if cat1 == "major" else v2
                v_min = v1 if cat1 == "minor" else v2

                if v_maj.ref != v_min.ref:
                    print(f"  WARNING: REF mismatch at {chrom}:{pos + 1}"
                          f" ({v_maj.ref!r} vs {v_min.ref!r}), skipping",
                          file=sys.stderr)
                    stats["skipped"] += 2
                    continue

                is_snp = (len(v_maj.ref) == 1
                          and len(v_maj.alt) == 1
                          and len(v_min.alt) == 1)
                disc_sites.append(DiscriminatingSite(
                    pos=pos, chrom=chrom, ref_allele=v_maj.ref,
                    major_allele=v_maj.alt, minor_allele=v_min.alt,
                    af_major=v_maj.af, af_minor=v_min.af,
                    is_snp=is_snp,
                ))
                stats["disc_dual_alt"] += 1

            else:
                # Handle each variant individually with standard logic
                for v, cat in [(v1, cat1), (v2, cat2)]:
                    if cat == "shared":
                        stats["shared"] += 1
                    elif cat == "noise":
                        stats["noise"] += 1
                    elif cat == "ambiguous":
                        stats["ambiguous"] += 1
                    elif cat == "major":
                        disc_sites.append(DiscriminatingSite(
                            pos=pos, chrom=chrom, ref_allele=v.ref,
                            major_allele=v.alt, minor_allele=v.ref,
                            af_major=v.af, af_minor=1.0 - v.af,
                            is_snp=(len(v.ref) == 1 and len(v.alt) == 1),
                        ))
                        stats["disc_standard"] += 1
                    else:   # minor
                        disc_sites.append(DiscriminatingSite(
                            pos=pos, chrom=chrom, ref_allele=v.ref,
                            major_allele=v.ref, minor_allele=v.alt,
                            af_major=1.0 - v.af, af_minor=v.af,
                            is_snp=(len(v.ref) == 1 and len(v.alt) == 1),
                        ))
                        stats["disc_standard"] += 1

    return disc_sites, stats


# ─────────────────────────────────────────────────────────────────────────────
# Read allele extraction
# ─────────────────────────────────────────────────────────────────────────────

def extract_alleles(
    read:        pysam.AlignedSegment,
    disc_in_amp: Dict[int, DiscriminatingSite],   # key: 0-based ref_pos
    min_bq:      int,
) -> Dict[int, object]:
    """
    Extract the allele carried by a read at each discriminating position.

    Returns dict {ref_pos: value} where:
      True         — read carries the MAJOR allele
      False        — read carries the MINOR allele
      ALLELE_OTHER — read carries neither (third base, N, unexpected deletion)
    Positions not covered, low-quality, or N are absent from the dict.

    SNPs (is_snp=True):
      Compare the read base at ref_pos directly against site.major_allele
      and site.minor_allele.  This correctly handles all three scenarios:
        standard biallelic   REF=A major=A minor=T  (minor has ALT)
        standard biallelic   REF=A major=T minor=A  (major has ALT)
        dual-ALT triallelic  REF=A major=T minor=G  (both non-reference)
      In the dual-ALT case a read carrying the reference base (A) correctly
      returns ALLELE_OTHER.

    Deletions (is_snp=False, len(minor/major allele) < len(ref_allele)):
      The shorter allele represents the deletion.  We probe the first
      reference position that is absent in the deletion allele.  If that
      position is deleted in the read, the read carries the deletion allele;
      otherwise it carries the longer allele.
      True/False are assigned based on whether the deletion belongs to the
      major or minor haplotype.

    Insertions (len(alt) > len(ref)): not assessed — skipped.
    """
    if not disc_in_amp:
        return {}

    # Build the complete set of reference positions to inspect.
    # For deletions, add the probe position (first deleted ref base).
    needed: Set[int] = set(disc_in_amp.keys())

    for anchor, site in disc_in_amp.items():
        if not site.is_snp:
            # Identify which allele is the deletion (shorter than ref)
            del_allele: Optional[str] = None
            if len(site.major_allele) < len(site.ref_allele):
                del_allele = site.major_allele
            elif len(site.minor_allele) < len(site.ref_allele):
                del_allele = site.minor_allele
            if del_allele is not None:
                needed.add(anchor + len(del_allele))   # first deleted position

    max_needed = max(needed)

    # Single pass — sparse map for needed positions only; early exit
    sparse: Dict[int, Optional[int]] = {}

    for read_pos, ref_pos in read.get_aligned_pairs(matches_only=False):
        if ref_pos is None:
            continue               # insertion in read — no reference coordinate
        if ref_pos > max_needed:
            break                  # early exit
        if ref_pos in needed:
            sparse[ref_pos] = read_pos   # None means deletion in read

    # ── Translate sparse map to allele calls ─────────────────────────────
    alleles:    Dict[int, object] = {}
    query_seq   = read.query_sequence
    query_quals = read.query_qualities

    for ref_pos, site in disc_in_amp.items():

        if site.is_snp:
            if ref_pos not in sparse:
                continue                             # position not covered
            read_pos = sparse[ref_pos]
            if read_pos is None:
                alleles[ref_pos] = ALLELE_OTHER      # unexpected deletion at SNP site
                continue
            if query_quals is not None and query_quals[read_pos] < min_bq:
                continue                             # low-quality base
            base = query_seq[read_pos]
            if base == "N":
                continue
            if base == site.major_allele:
                alleles[ref_pos] = True
            elif base == site.minor_allele:
                alleles[ref_pos] = False
            else:
                alleles[ref_pos] = ALLELE_OTHER      # third allele or ref in dual-ALT

        elif not site.is_snp:
            # Determine the deletion allele and whether it belongs to major/minor
            if len(site.major_allele) < len(site.ref_allele):
                del_allele = site.major_allele
                deletion_is_major = True
            elif len(site.minor_allele) < len(site.ref_allele):
                del_allele = site.minor_allele
                deletion_is_major = False
            else:
                continue   # insertion variant — not assessed

            probe = ref_pos + len(del_allele)
            if probe not in sparse:
                continue   # read doesn't reach probe position

            deletion_present = (sparse[probe] is None)
            # True=major when: (deletion_present and deletion_is_major)
            #               or (no deletion present and deletion is NOT major)
            alleles[ref_pos] = (deletion_present == deletion_is_major)

    return alleles


def classify_read(alleles: Dict[int, object]) -> Optional[str]:
    """
    Classify a read based on alleles at discriminating positions.

    Values in alleles dict:
      True         — read carries the major allele at this position
      False        — read carries the minor allele at this position
      ALLELE_OTHER — read carries neither (third base, N, etc.)

    Returns READ_MAJOR, READ_MINOR, READ_CHIMERIC, READ_UNINFORMATIVE,
    or None if no alleles were assessable after quality filtering.

    Rules:
      Any ALLELE_OTHER                 → UNINFORMATIVE immediately
      All True  (all major alleles)    → MAJOR
      All False (all minor alleles)    → MINOR
      Mix of True and False            → CHIMERIC
    """
    if not alleles:
        return None

    major_votes = 0
    minor_votes = 0

    for allele_is_major in alleles.values():
        if allele_is_major is ALLELE_OTHER:
            return READ_UNINFORMATIVE
        if allele_is_major:
            major_votes += 1
        else:
            minor_votes += 1

    if major_votes > 0 and minor_votes == 0:  return READ_MAJOR
    if minor_votes > 0 and major_votes == 0:  return READ_MINOR
    if major_votes > 0 and minor_votes > 0:   return READ_CHIMERIC
    return None   # all positions quality-filtered after initial allele check


# ─────────────────────────────────────────────────────────────────────────────
# Per-amplicon analysis
# ─────────────────────────────────────────────────────────────────────────────

def analyse_amplicon(
    bam:            pysam.AlignmentFile,
    amplicon:       Amplicon,
    disc_in_amp:    Dict[int, DiscriminatingSite],
    min_bq:         int,
    amp_start_slop: int,
    per_read_rows:  Optional[List],
) -> AmpliconResult:
    """
    Classify all reads covering an amplicon insert.

    Filters applied (in order):
      1. Skip unmapped, secondary, supplementary, null-sequence reads
      2. Read reference_start must be within [amp_start - slop, amp_end)
         to reduce contamination from adjacent overlapping amplicons
      3. Paired-end deduplication: each query_name processed at most once
         per amplicon (prevents R1 and R2 counting twice)
    """
    result = AmpliconResult(
        amplicon=amplicon,
        disc_sites=sorted(disc_in_amp.values(), key=lambda s: s.pos),
    )

    try:
        reads_iter = bam.fetch(amplicon.chrom, amplicon.start, amplicon.end)
    except ValueError:
        return result   # chromosome absent from BAM — validated in main()

    seen_fragments: Set[str] = set()

    for read in reads_iter:

        # ── Filter 1: alignment quality ──────────────────────────────────
        if (read.is_unmapped
                or read.is_secondary
                or read.is_supplementary
                or read.query_sequence is None):
            result.n_filtered_align += 1
            continue

        # ── Filter 2: read-start position ───────────────────────────────
        if not (amplicon.start - amp_start_slop
                <= read.reference_start
                < amplicon.end):
            result.n_filtered_align += 1
            continue

        # ── Filter 3: paired-end deduplication ──────────────────────────
        qname = read.query_name
        if qname in seen_fragments:
            continue
        seen_fragments.add(qname)

        # ── Allele extraction ────────────────────────────────────────────
        alleles = extract_alleles(read, disc_in_amp, min_bq)

        if not alleles:
            result.n_no_disc += 1
            continue

        # ── Classification ───────────────────────────────────────────────
        classification = classify_read(alleles)

        if   classification == READ_MAJOR:    result.n_major        += 1
        elif classification == READ_MINOR:    result.n_minor        += 1
        elif classification == READ_CHIMERIC: result.n_chimeric     += 1
        else:                                 result.n_uninformative+= 1
        # None (all positions quality-filtered) → counts as UNINFORMATIVE

        if per_read_rows is not None:
            per_read_rows.append({
                "amplicon":       amplicon.name,
                "read_name":      qname,
                "classification": classification or READ_UNINFORMATIVE,
                "n_disc_covered": len(alleles),
                "alleles":        ";".join(
                    f"{p + 1}="
                    f"{'ALT' if v is True else 'REF' if v is False else 'OTHER'}"
                    for p, v in sorted(alleles.items())
                ),
            })

    result.ci_minor_low, result.ci_minor_high = wilson_ci(
        result.n_minor, result.n_total
    )

    return result


# ─────────────────────────────────────────────────────────────────────────────
# Statistics
# ─────────────────────────────────────────────────────────────────────────────

def wilson_ci(k: int, n: int, z: float = 1.96) -> Tuple[float, float]:
    """
    Wilson score 95% confidence interval for a proportion k/n.
    More accurate than the normal approximation for small n or
    extreme proportions (near 0 or 1).
    """
    if n == 0:
        return 0.0, 0.0
    p      = k / n
    denom  = 1.0 + z * z / n
    centre = (p + z * z / (2.0 * n)) / denom
    margin = z * math.sqrt(p * (1.0 - p) / n + z * z / (4.0 * n * n)) / denom
    return max(0.0, centre - margin), min(1.0, centre + margin)


def cluster_bootstrap_ci(
    usable:      List,          # List[AmpliconResult]
    n_bootstrap: int   = 10_000,
    seed:        int   = 42,
    confidence:  float = 0.95,
) -> Tuple[float, float, List[float]]:
    """
    Cluster bootstrap confidence interval for the global minor haplotype
    fraction, treating amplicons — not individual reads — as the sampling
    unit.

    WHY AMPLICON-LEVEL RESAMPLING
    Reads within the same amplicon share PCR amplification, primer pair,
    and library-prep batch, so they are not independent observations.
    Resampling amplicons with replacement correctly propagates this
    intra-amplicon correlation into the confidence interval, making it
    wider and more honest than the Wilson CI (which assumes read-level
    independence).

    DENOMINATOR
    Uses n_major + n_minor (reads unambiguously assigned to a haplotype)
    rather than n_total (which includes CHIMERIC and UNINFORMATIVE).
    This reports the fraction of clearly assignable reads that support
    the minor haplotype — the most interpretable quantity for dual
    infection detection.

    Returns (ci_low, ci_high, bootstrap_fractions).
    bootstrap_fractions is the full sorted list of replicate values and
    can be used for plotting or further analysis.
    """
    n_amps = len(usable)
    if n_amps < 2:
        return 0.0, 1.0, []

    rng = random.Random(seed)
    alpha = 1.0 - confidence

    bootstrap_fracs: List[float] = []
    for _ in range(n_bootstrap):
        # Resample amplicons with replacement
        sample = [usable[rng.randint(0, n_amps - 1)] for _ in range(n_amps)]
        total_minor    = sum(r.n_minor for r in sample)
        total_assigned = sum(r.n_major + r.n_minor for r in sample)
        if total_assigned > 0:
            bootstrap_fracs.append(total_minor / total_assigned)

    if not bootstrap_fracs:
        return 0.0, 1.0, []

    bootstrap_fracs.sort()
    n_valid = len(bootstrap_fracs)
    lo_idx  = max(0,         int(alpha / 2.0 * n_valid))
    hi_idx  = min(n_valid - 1, int((1.0 - alpha / 2.0) * n_valid))

    return bootstrap_fracs[lo_idx], bootstrap_fracs[hi_idx], bootstrap_fracs


def _simulate_binomial_normal(n: int, p: float, rng: random.Random) -> int:
    """
    Fast Binomial(n, p) simulation via normal approximation (CLT).
    Accurate when n >= 20 and 0.05 <= p <= 0.95.
    Falls back to exact Bernoulli sampling for small n.
    """
    if n == 0:
        return 0
    if n < 20:
        return sum(1 for _ in range(n) if rng.random() < p)
    mean  = n * p
    stdev = math.sqrt(n * p * (1.0 - p))
    if stdev == 0:
        return round(mean)
    return max(0, min(n, round(mean + rng.gauss(0.0, 1.0) * stdev)))


def permutation_test_consistency(
    usable:          List,     # List[AmpliconResult]
    n_permutations:  int  = 10_000,
    seed:            int  = 42,
) -> Tuple[float, float, float]:
    """
    Permutation test of whether the per-amplicon minor fraction is more
    consistent across amplicons than expected by chance.

    NULL HYPOTHESIS
    H0: MAJOR/MINOR read labels are randomly distributed across amplicons.
    Under H0, each amplicon draws its minor reads from a single shared
    binomial rate p_global = Σn_minor / Σ(n_major + n_minor).

    TEST STATISTIC
    Weighted variance of per-amplicon minor fractions, with weights
    proportional to each amplicon's assigned read count:

        V = Σ n_i · (f_i − p_global)² / Σ n_i

    where f_i = n_minor_i / n_assigned_i and p_global is the grand mean.

    Low V = high consistency across amplicons = evidence FOR dual infection.
    High V = amplicon-specific variability = evidence AGAINST uniform mixing.

    P-VALUE (one-sided, lower tail)
    p = fraction of permuted V values ≤ observed V.
    A small p (e.g. < 0.05) means the observed consistency is unlikely under
    random assignment, i.e., the genome-wide minor fraction is significantly
    more uniform than chance — the expected signature of a genuine minority
    haplotype present at a consistent fraction.

    IMPLEMENTATION NOTE
    Each permuted dataset is generated by drawing k_i ~ Binomial(n_i, p_global)
    for each amplicon independently.  This is algebraically equivalent to a
    global read-label shuffle and avoids iterating over individual reads
    (which would be prohibitively slow at high coverage).

    Returns (observed_variance, p_value, mean_null_variance).
    NaN is returned for all three if the test cannot be run (< 2 amplicons,
    or p_global is 0 or 1).
    """
    # Gather per-amplicon (n_minor, n_assigned) pairs
    amp_data = [
        (r.n_minor, r.n_major + r.n_minor)
        for r in usable
        if (r.n_major + r.n_minor) > 0
    ]

    if len(amp_data) < 2:
        return float("nan"), float("nan"), float("nan")

    total_minor    = sum(k for k, n in amp_data)
    total_assigned = sum(n for k, n in amp_data)

    if total_assigned == 0:
        return float("nan"), float("nan"), float("nan")

    p_global = total_minor / total_assigned

    # Edge cases: p = 0 or 1 → variance is identically 0, test uninformative
    if p_global <= 0.0 or p_global >= 1.0:
        return 0.0, float("nan"), float("nan")

    def _weighted_variance(counts: List[Tuple[int, int]]) -> float:
        """Weighted variance of (k/n) proportions with weights n."""
        total_n  = sum(n for _, n in counts)
        if total_n == 0:
            return 0.0
        w_mean = sum(k for k, _ in counts) / total_n
        return sum(n * ((k / n - w_mean) ** 2)
                   for k, n in counts if n > 0) / total_n

    obs_var = _weighted_variance(amp_data)

    rng      = random.Random(seed)
    n_sizes  = [n for _, n in amp_data]
    n_le_obs = 0
    sum_null = 0.0

    for _ in range(n_permutations):
        null_counts = [
            (_simulate_binomial_normal(n, p_global, rng), n)
            for n in n_sizes
        ]
        null_var = _weighted_variance(null_counts)
        sum_null += null_var
        if null_var <= obs_var:
            n_le_obs += 1

    p_value       = n_le_obs / n_permutations
    mean_null_var = sum_null / n_permutations

    return obs_var, p_value, mean_null_var


# ─────────────────────────────────────────────────────────────────────────────
# Output
# ─────────────────────────────────────────────────────────────────────────────

TSV_FIELDS = [
    "amplicon", "chrom", "start_1based", "end", "amp_length",
    "n_discriminating",
    "n_total", "n_no_disc", "n_filtered_align",
    "n_major", "n_minor", "n_chimeric", "n_uninformative",
    "frac_major", "frac_minor", "frac_chimeric", "frac_uninformative",
    "ci_minor_low_95", "ci_minor_high_95",
    "disc_positions",
]


def write_tsv(results: List[AmpliconResult], path: str) -> None:
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=TSV_FIELDS, delimiter="\t")
        writer.writeheader()
        for r in results:
            writer.writerow({
                "amplicon":          r.amplicon.name,
                "chrom":             r.amplicon.chrom,
                "start_1based":      r.amplicon.start + 1,
                "end":               r.amplicon.end,
                "amp_length":        r.amplicon.length,
                "n_discriminating":  r.n_discriminating,
                "n_total":           r.n_total,
                "n_no_disc":         r.n_no_disc,
                "n_filtered_align":  r.n_filtered_align,
                "n_major":           r.n_major,
                "n_minor":           r.n_minor,
                "n_chimeric":        r.n_chimeric,
                "n_uninformative":   r.n_uninformative,
                "frac_major":        f"{r.frac_major:.4f}",
                "frac_minor":        f"{r.frac_minor:.4f}",
                "frac_chimeric":     f"{r.frac_chimeric:.4f}",
                "frac_uninformative": f"{r.frac_uninformative:.4f}",
                "ci_minor_low_95":   f"{r.ci_minor_low:.4f}",
                "ci_minor_high_95":  f"{r.ci_minor_high:.4f}",
                "disc_positions":    ";".join(s.label for s in r.disc_sites),
            })


def write_per_read(rows: List[dict], path: str) -> None:
    if not rows:
        return
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=rows[0].keys(), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def print_summary(
    results:     List[AmpliconResult],
    min_reads:   int,
    n_bootstrap: int = 10_000,
    seed:        int = 42,
) -> None:
    with_disc = [r for r in results if r.n_discriminating > 0]
    usable    = [r for r in with_disc if r.n_total >= min_reads]

    print(f"\n{'='*72}")
    print("DUAL INFECTION VALIDATION SUMMARY")
    print(f"{'='*72}")
    print(f"  Total amplicons:                         {len(results)}")
    print(f"  Amplicons with ≥1 discriminating site:   {len(with_disc)}")
    print(f"  Usable amplicons (≥{min_reads} classified reads): {len(usable)}")

    if not usable:
        print("\n  No usable amplicons found. Possible causes:")
        print("  - VCF and BAM use different chromosome names")
        print("  - VCF has no PASS variants with AF= in INFO")
        print("  - Coverage after downsampling is too low")
        print("  - Thresholds exclude all variants (check --major-threshold)")
        return

    total_reads  = sum(r.n_total        for r in usable)
    total_major  = sum(r.n_major        for r in usable)
    total_minor  = sum(r.n_minor        for r in usable)
    total_chim   = sum(r.n_chimeric     for r in usable)
    total_uninf  = sum(r.n_uninformative for r in usable)
    total_nodisc = sum(r.n_no_disc      for r in usable)

    frac_major = total_major / total_reads if total_reads else 0.0
    frac_minor = total_minor / total_reads if total_reads else 0.0
    frac_chim  = total_chim  / total_reads if total_reads else 0.0
    frac_uninf = total_uninf / total_reads if total_reads else 0.0

    print(f"\n  Across {len(usable)} usable amplicons "
          f"({total_reads:,} reads covering ≥1 discriminating site):")
    print(f"  {'MAJOR:':<42} {total_major:>8,}  ({frac_major:.1%})")
    print(f"  {'MINOR:':<42} {total_minor:>8,}  ({frac_minor:.1%})")
    print(f"  {'CHIMERIC (PCR recombination evidence):':<42} {total_chim:>8,}  ({frac_chim:.1%})")
    print(f"  {'UNINFORMATIVE (third allele / low qual):':<42} {total_uninf:>8,}  ({frac_uninf:.1%})")
    print(f"  {'Reads covering no discriminating sites:':<42} {total_nodisc:>8,}")

    # ── Per-amplicon minor fractions ──────────────────────────────────────
    frac_minor_per_amp = [
        r.n_minor / (r.n_major + r.n_minor)
        for r in usable
        if (r.n_major + r.n_minor) > 0
    ]

    # Discriminating site statistics (needed in assessment below)
    disc_counts = [r.n_discriminating for r in usable]
    mean_disc   = statistics.mean(disc_counts)
    min_disc    = min(disc_counts)
    n_single    = sum(1 for d in disc_counts if d == 1)

    print(f"\n  Discriminating sites per usable amplicon: "
          f"mean={mean_disc:.1f}, min={min_disc}")
    if n_single:
        print(f"  NOTE: {n_single} amplicon(s) have exactly 1 discriminating site.")
        print(f"  Co-occurrence cannot be assessed for single-site amplicons;")
        print(f"  their MAJOR/MINOR calls are equivalent to allele frequency.")

    # ── Statistical analysis ──────────────────────────────────────────────
    print(f"\n{'─'*72}")
    print("STATISTICAL ANALYSIS")
    print(f"{'─'*72}")

    # Wilson CI (read-level, assumes independence — shown for reference)
    wilson_lo, wilson_hi = wilson_ci(total_minor, total_reads)
    total_assigned = total_major + total_minor
    if total_assigned > 0:
        frac_minor_assigned = total_minor / total_assigned
        wilson_lo_asgn, wilson_hi_asgn = wilson_ci(total_minor, total_assigned)
    else:
        frac_minor_assigned = 0.0
        wilson_lo_asgn = wilson_hi_asgn = 0.0

    print(f"\n  Minor fraction of assigned (MAJOR+MINOR) reads: "
          f"{frac_minor_assigned:.1%}")
    print(f"  Wilson 95% CI (assumes read independence):      "
          f"[{wilson_lo_asgn:.1%} – {wilson_hi_asgn:.1%}]")
    print(f"  Note: Wilson CI is overconfident — reads within an amplicon")
    print(f"  share PCR batch and are not fully independent.")

    # Cluster bootstrap CI (amplicon-level resampling)
    print(f"\n  Running cluster bootstrap "
          f"({n_bootstrap:,} resamples of {len(usable)} amplicons)...",
          end=" ", flush=True)
    bs_lo, bs_hi, bs_fracs = cluster_bootstrap_ci(usable, n_bootstrap, seed)
    print("done")
    print(f"  Cluster bootstrap 95% CI:                       "
          f"[{bs_lo:.1%} – {bs_hi:.1%}]")
    print(f"  (Accounts for intra-amplicon read correlation;")
    print(f"   this is the primary reported confidence interval.)")

    # Permutation test for consistency
    print(f"\n  Running permutation test "
          f"({n_bootstrap:,} permutations)...",
          end=" ", flush=True)
    obs_var, p_val, mean_null_var = permutation_test_consistency(
        usable, n_bootstrap, seed
    )
    print("done")

    if not math.isnan(obs_var):
        print(f"  Per-amplicon minor-fraction weighted variance:")
        print(f"    Observed:           {obs_var:.6f}")
        print(f"    Mean under H0:      {mean_null_var:.6f}")
        print(f"  Permutation p-value:  {p_val:.4f}")
        print(f"  H0: per-amplicon minor fractions are consistent with")
        print(f"      random assignment from a common binomial rate.")
        print(f"  Small p → observed consistency exceeds chance → "
              f"evidence for uniform genome-wide minor haplotype.")
        if p_val < 0.05:
            print(f"  Consistency significantly exceeds random (p < 0.05): YES")
        else:
            print(f"  Consistency significantly exceeds random (p < 0.05): NO")
            print(f"  — High between-amplicon variability may indicate")
            print(f"    misphasing, PCR hotspots, or a third variant.")
    else:
        print(f"  Permutation test could not be run "
              f"(insufficient amplicons or extreme minor fraction).")

    # Descriptive SD (retained for reference alongside formal test)
    if len(frac_minor_per_amp) >= 2:
        mean_fm  = statistics.mean(frac_minor_per_amp)
        stdev_fm = statistics.stdev(frac_minor_per_amp)
        print(f"\n  Descriptive — minor fraction per usable amplicon "
              f"(MINOR / (MAJOR+MINOR)):")
        print(f"    Mean={mean_fm:.3f}  SD={stdev_fm:.3f}")

    # Chimera warnings
    print()
    if frac_chim > 0.10:
        print(f"  WARNING: High chimeric fraction ({frac_chim:.1%} > 10%).")
        print(f"  PCR recombination artefacts are inflating the CHIMERIC count.")
        print(f"  Consider rerunning with a primer-trimmed BAM (ivar trim)")
        print(f"  or using the insert BED file in VILOCA to reduce chimeras upstream.")
    hotspots = [r for r in usable
                if r.n_total > 0 and r.frac_chimeric > 0.20]
    if hotspots:
        print(f"  WARNING: {len(hotspots)} amplicon(s) have >20% chimeric reads:")
        for r in hotspots:
            print(f"    {r.amplicon.name}: {r.frac_chimeric:.1%} chimeric "
                  f"({r.n_chimeric}/{r.n_total})")

    # ── Final dual infection assessment ───────────────────────────────────
    print(f"\n{'='*72}")
    print("DUAL INFECTION ASSESSMENT")
    print(f"{'='*72}")

    # Determine consistency verdict for use in assessment
    consistent = (not math.isnan(p_val)) and (p_val < 0.05)

    if len(usable) >= 5 and frac_minor_assigned >= 0.05 and total_major > 0:
        if consistent:
            verdict = "DUAL INFECTION SUPPORTED"
        else:
            verdict = "DUAL INFECTION POSSIBLE — consistency not significant"
        print(f"  {verdict}")
        print(f"  Minor haplotype fraction of assigned reads: "
              f"{frac_minor_assigned:.1%}")
        print(f"  Cluster bootstrap 95% CI: [{bs_lo:.1%} – {bs_hi:.1%}]  "
              f"({n_bootstrap:,} amplicon resamples)")
        if not math.isnan(p_val):
            print(f"  Permutation p-value: {p_val:.4f}")
        print(f"  Evidence across {len(usable)} amplicons, "
              f"mean {mean_disc:.1f} discriminating sites each.")
        print(f"  MINOR reads carry only minor alleles at ALL discriminating")
        print(f"  positions within their span — genuine co-occurrence evidence.")

    elif frac_minor_assigned < 0.02 or total_minor == 0:
        print(f"  DUAL INFECTION NOT SUPPORTED")
        print(f"  Minor reads < 2% of assigned reads — "
              f"consistent with single infection.")

    elif len(usable) < 5:
        print(f"  INCONCLUSIVE — only {len(usable)} usable amplicon(s).")
        print(f"  Insufficient discriminating coverage for a reliable call.")

    else:
        print(f"  INCONCLUSIVE — check per-amplicon TSV for inconsistencies.")
        if not math.isnan(p_val) and p_val >= 0.05:
            print(f"  Permutation p={p_val:.4f} ≥ 0.05: high between-amplicon")
            print(f"  variability; possible misphasing or amplicon artefacts.")
    print()


# ─────────────────────────────────────────────────────────────────────────────
# Argument parsing
# ─────────────────────────────────────────────────────────────────────────────

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("--bam",    required=True,
                   help="Sorted, indexed BAM file")
    p.add_argument("--vcf",    required=True,
                   help="LoFreq VCF with PASS variants and AF= in INFO field")
    p.add_argument("--bed",    required=True,
                   help="Amplicon insert BED (0-based, primer-trimmed). "
                        "Use the INSERT BED, not the primer BED.")
    p.add_argument("--output", required=True,
                   help="Output TSV (per-amplicon statistics)")
    p.add_argument(
        "--shared-threshold", type=float, default=0.95,
        help="AF >= this → shared (both haplotypes carry ALT; not discriminating). "
             "Default: 0.95",
    )
    p.add_argument(
        "--major-threshold", type=float, default=0.55,
        help="AF in [major-threshold, shared-threshold) → major haplotype carries ALT. "
             "AF in (noise-threshold, 1-major-threshold] → minor carries ALT. "
             "Default: 0.55",
    )
    p.add_argument(
        "--noise-threshold", type=float, default=0.05,
        help="AF <= this → noise, excluded. Default: 0.05",
    )
    p.add_argument(
        "--min-base-quality", type=int, default=20,
        help="Minimum Phred base quality for SNP allele calls. Default: 20",
    )
    p.add_argument(
        "--min-reads", type=int, default=20,
        help="Minimum classified reads per amplicon for inclusion in summary. "
             "Default: 20",
    )
    p.add_argument(
        "--amp-start-slop", type=int, default=50,
        help="Allow read reference_start up to this many bp upstream of the "
             "amplicon insert start (accommodates primer-length variation). "
             "Default: 50",
    )
    p.add_argument(
        "--per-read-output", default=None,
        help="Optional: write per-read classification TSV (can be large)",
    )
    p.add_argument(
        "--n-bootstrap", type=int, default=10_000,
        help="Number of resamples for cluster bootstrap CI and permutation "
             "test. Default: 10000. Use 1000 for quick exploratory runs.",
    )
    p.add_argument(
        "--seed", type=int, default=42,
        help="Random seed for bootstrap and permutation test (reproducibility). "
             "Default: 42",
    )
    return p.parse_args()


# ─────────────────────────────────────────────────────────────────────────────
# Main
# ─────────────────────────────────────────────────────────────────────────────

def main() -> None:
    args = parse_args()

    # ── Parse VCF ─────────────────────────────────────────────────────────
    print(f"Parsing VCF: {args.vcf}")
    disc_sites, vcf_stats = parse_lofreq_vcf(
        args.vcf,
        noise_threshold=args.noise_threshold,
        major_threshold=args.major_threshold,
        shared_threshold=args.shared_threshold,
    )

    n_snp   = sum(1 for s in disc_sites if s.is_snp)
    n_indel = len(disc_sites) - n_snp
    n_disc_std      = vcf_stats["disc_standard"]
    n_disc_dual_alt = vcf_stats["disc_dual_alt"]

    print(f"  Discriminating variants: {len(disc_sites)} "
          f"({n_snp} SNPs, {n_indel} indels — "
          f"{n_disc_std} standard biallelic, "
          f"{n_disc_dual_alt} dual-ALT merged)")
    print(f"  Shared  (AF >= {args.shared_threshold}): {vcf_stats['shared']}")
    print(f"  Noise   (AF <= {args.noise_threshold}): {vcf_stats['noise']}")
    print(f"  Ambiguous (0.45–0.55): {vcf_stats['ambiguous']}")
    print(f"  Skipped (multi-allelic/no AF/incompatible): {vcf_stats['skipped']}")

    if not disc_sites:
        sys.exit(
            "ERROR: No discriminating variants found.\n"
            "Check that the VCF has PASS variants with AF= in INFO and that "
            "the thresholds match the expected mixture fractions."
        )

    # Build lookup: chrom → {0-based-pos: DiscriminatingSite}
    disc_by_chrom: Dict[str, Dict[int, DiscriminatingSite]] = {}
    for site in disc_sites:
        disc_by_chrom.setdefault(site.chrom, {})[site.pos] = site

    # ── Load amplicons ────────────────────────────────────────────────────
    print(f"\nLoading amplicons: {args.bed}")
    amplicons = read_bed(args.bed)
    if not amplicons:
        sys.exit(f"ERROR: No amplicons loaded from {args.bed}")
    print(f"  {len(amplicons)} amplicons loaded")

    # ── Open BAM ──────────────────────────────────────────────────────────
    print(f"\nOpening BAM: {args.bam}")
    try:
        bam = pysam.AlignmentFile(args.bam, "rb")
    except Exception as exc:
        sys.exit(f"ERROR opening BAM: {exc}")
    try:
        bam.check_index()
    except Exception:
        sys.exit(
            f"ERROR: BAM file is not indexed.\n"
            f"Run: samtools index {args.bam}"
        )

    # ── Validate chromosome name consistency ──────────────────────────────
    bam_chroms  = set(bam.references)
    bed_chroms  = {a.chrom for a in amplicons}
    vcf_chroms  = set(disc_by_chrom.keys())

    missing_bed = bed_chroms - bam_chroms
    if missing_bed:
        bam.close()
        print(f"\nERROR: Chromosome name(s) in BED not found in BAM header:")
        print(f"  Missing: {sorted(missing_bed)}")
        print(f"  BAM contains: {sorted(bam_chroms)[:8]} ...")
        print(f"  Common cause: BED uses 'NC_045512.2' but BAM uses 'MN908947.3'")
        sys.exit(1)

    missing_vcf = vcf_chroms - bam_chroms
    if missing_vcf:
        print(f"  WARNING: VCF chromosome(s) not in BAM — variants ignored: "
              f"{sorted(missing_vcf)}")

    # ── Analyse each amplicon ─────────────────────────────────────────────
    print(f"\nAnalysing {len(amplicons)} amplicons...")
    print(f"  shared>={args.shared_threshold}  "
          f"major>={args.major_threshold}  "
          f"noise<={args.noise_threshold}  "
          f"min_bq={args.min_base_quality}  "
          f"slop={args.amp_start_slop}")

    results:      List[AmpliconResult] = []
    per_read_rows: Optional[List]      = [] if args.per_read_output else None

    for i, amp in enumerate(amplicons):
        # Identify discriminating sites within this amplicon's insert
        chrom_disc  = disc_by_chrom.get(amp.chrom, {})
        disc_in_amp = {
            pos: site
            for pos, site in chrom_disc.items()
            if amp.start <= pos < amp.end
        }

        result = analyse_amplicon(
            bam            = bam,
            amplicon       = amp,
            disc_in_amp    = disc_in_amp,
            min_bq         = args.min_base_quality,
            amp_start_slop = args.amp_start_slop,
            per_read_rows  = per_read_rows,
        )
        results.append(result)

        end_char = "\n" if (i + 1) == len(amplicons) else "\r"
        print(f"  {i + 1}/{len(amplicons)} amplicons processed",
              end=end_char, flush=True)

    bam.close()

    # ── Write outputs ─────────────────────────────────────────────────────
    write_tsv(results, args.output)
    print(f"\nPer-amplicon TSV written to:  {args.output}")

    if per_read_rows and args.per_read_output:
        write_per_read(per_read_rows, args.per_read_output)
        print(f"Per-read detail written to:   {args.per_read_output}")

    print_summary(results, args.min_reads, args.n_bootstrap, args.seed)


if __name__ == "__main__":
    main()
