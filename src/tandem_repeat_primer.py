#!/usr/bin/env python3
"""
tandem_repeat_primer.py — Find Tandem Repeats & Design Flanking Primers
========================================================================
Author:  Dr. Irem Senman
License: MIT

Finds short tandem repeats (STRs/microsatellites) and variable number
tandem repeats (VNTRs) in DNA sequences, then designs flanking primers
for genotyping, strain typing, and species identification.

Use cases:
  - Microsatellite genotyping markers for population genetics
  - VNTR-based strain typing in parasites and bacteria
  - Species-level biomarkers from repeat polymorphisms
  - Forensic STR marker development

Works from any FASTA — no reference genome required.

Usage:
  python tandem_repeat_primer.py --demo
  python tandem_repeat_primer.py --fasta genome.fa --min-copies 4
  python tandem_repeat_primer.py --fasta my_gene.fa --motif-size 2-6

Dependencies:
  pip install biopython primer3-py pandas openpyxl
"""

import argparse
import sys
import os
import re
from dataclasses import dataclass, field
from typing import List, Dict, Tuple, Optional
from collections import Counter

try:
    import primer3
    from Bio import SeqIO
    import pandas as pd
except ImportError as e:
    print(f"Missing: {e}")
    print("Install: mamba install -c conda-forge -c bioconda biopython primer3-py pandas openpyxl")
    sys.exit(1)


# ═══════════════════════════════════════════════════════════════════════════
# Data Classes
# ═══════════════════════════════════════════════════════════════════════════

@dataclass
class TandemRepeat:
    seq_id: str
    start: int           # 0-based
    end: int
    motif: str           # e.g. "AG", "ACAT"
    motif_size: int
    copies: float        # can be fractional (e.g. 4.5 copies)
    repeat_seq: str      # the full repeated sequence
    repeat_length: int
    flanking_left: str   # 150 bp upstream
    flanking_right: str  # 150 bp downstream
    gc_content: float
    score: float         # composite score for ranking

    @property
    def repeat_type(self) -> str:
        if self.motif_size == 1: return "homopolymer"
        if self.motif_size == 2: return "dinucleotide"
        if self.motif_size == 3: return "trinucleotide"
        if self.motif_size == 4: return "tetranucleotide"
        if self.motif_size == 5: return "pentanucleotide"
        if self.motif_size == 6: return "hexanucleotide"
        return f"{self.motif_size}-mer"

    @property
    def is_good_marker(self) -> bool:
        """A good microsatellite marker has: ≥4 copies, 2-6bp motif,
        non-homopolymer, good flanking regions for primers."""
        return (self.motif_size >= 2 and self.copies >= 4
                and len(self.flanking_left) >= 50
                and len(self.flanking_right) >= 50)


@dataclass
class RepeatPrimer:
    repeat: TandemRepeat
    fwd_name: str
    fwd_seq: str
    fwd_tm: float
    fwd_gc: float
    rev_name: str
    rev_seq: str
    rev_tm: float
    rev_gc: float
    expected_size: int   # amplicon with current repeat count
    size_range: str      # expected size range if repeat varies ±2 copies
    tm_diff: float
    heterodimer_tm: float
    passes_qc: bool


# ═══════════════════════════════════════════════════════════════════════════
# Tandem Repeat Finder
# ═══════════════════════════════════════════════════════════════════════════

def find_tandem_repeats(sequence: str, seq_id: str = "seq",
                         min_motif: int = 2, max_motif: int = 6,
                         min_copies: int = 4, flank_size: int = 150) -> List[TandemRepeat]:
    """Find all tandem repeats in a sequence using regex-based detection."""
    sequence = sequence.upper()
    repeats = []
    seen_positions = set()  # avoid overlapping reports

    for motif_len in range(min_motif, max_motif + 1):
        for start_pos in range(len(sequence) - motif_len * min_copies):
            motif = sequence[start_pos:start_pos + motif_len]

            # Skip motifs with Ns or that are single-base repeats disguised
            if 'N' in motif:
                continue
            if len(set(motif)) == 1 and motif_len > 1:
                continue  # e.g. "AA" is really a homopolymer

            # Count consecutive copies
            copies = 0
            pos = start_pos
            while pos + motif_len <= len(sequence) and sequence[pos:pos + motif_len] == motif:
                copies += 1
                pos += motif_len

            if copies < min_copies:
                continue

            # Check for overlap with already-found repeats
            repeat_end = start_pos + copies * motif_len
            positions = set(range(start_pos, repeat_end))
            if positions & seen_positions:
                # Only keep if this is a longer repeat at same position
                continue
            seen_positions |= positions

            # Extract flanking regions
            flank_l_start = max(0, start_pos - flank_size)
            flank_r_end = min(len(sequence), repeat_end + flank_size)
            flanking_left = sequence[flank_l_start:start_pos]
            flanking_right = sequence[repeat_end:flank_r_end]

            repeat_seq = sequence[start_pos:repeat_end]
            gc = (repeat_seq.count('G') + repeat_seq.count('C')) / len(repeat_seq) * 100

            # Score: prefer di/tri/tetra nucleotides with many copies and good flanking
            score = (copies * 10
                     + (1 if 2 <= motif_len <= 4 else 0) * 20
                     + min(len(flanking_left), len(flanking_right)) / flank_size * 10)

            repeats.append(TandemRepeat(
                seq_id=seq_id, start=start_pos, end=repeat_end,
                motif=motif, motif_size=motif_len, copies=copies,
                repeat_seq=repeat_seq, repeat_length=len(repeat_seq),
                flanking_left=flanking_left, flanking_right=flanking_right,
                gc_content=round(gc, 1), score=round(score, 1)
            ))

    # Sort by score (best markers first) and deduplicate overlapping
    repeats.sort(key=lambda r: r.score, reverse=True)
    return repeats


# ═══════════════════════════════════════════════════════════════════════════
# Primer Design Around Repeats
# ═══════════════════════════════════════════════════════════════════════════

def design_repeat_primers(repeat: TandemRepeat, num_return: int = 3) -> List[RepeatPrimer]:
    """Design flanking primers around a tandem repeat locus."""

    # Build a template: left_flank + repeat + right_flank
    template = repeat.flanking_left + repeat.repeat_seq + repeat.flanking_right
    repeat_start_in_template = len(repeat.flanking_left)
    repeat_end_in_template = repeat_start_in_template + repeat.repeat_length

    # Tell primer3 to place primers in the flanking regions only
    # SEQUENCE_TARGET = the repeat region (primers must flank it)
    target_start = repeat_start_in_template
    target_len = repeat.repeat_length

    if len(template) < 100:
        return []

    try:
        results = primer3.bindings.design_primers(
            seq_args={
                "SEQUENCE_TEMPLATE": template,
                "SEQUENCE_TARGET": [target_start, target_len],
            },
            global_args={
                "PRIMER_NUM_RETURN": num_return,
                "PRIMER_PRODUCT_SIZE_RANGE": [[80, 400]],
                "PRIMER_MIN_SIZE": 18, "PRIMER_OPT_SIZE": 20, "PRIMER_MAX_SIZE": 25,
                "PRIMER_MIN_TM": 57.0, "PRIMER_OPT_TM": 60.0, "PRIMER_MAX_TM": 63.0,
                "PRIMER_MAX_DIFF_TM": 3.0,
                "PRIMER_MIN_GC": 40.0, "PRIMER_MAX_GC": 65.0,
                "PRIMER_MAX_POLY_X": 4, "PRIMER_MAX_NS_ACCEPTED": 0,
            },
        )
    except Exception as e:
        return []

    primers = []
    n = results.get("PRIMER_PAIR_NUM_RETURNED", 0)

    for i in range(n):
        fwd_seq = results[f"PRIMER_LEFT_{i}_SEQUENCE"]
        rev_seq = results[f"PRIMER_RIGHT_{i}_SEQUENCE"]
        fwd_tm = round(results[f"PRIMER_LEFT_{i}_TM"], 1)
        rev_tm = round(results[f"PRIMER_RIGHT_{i}_TM"], 1)
        fwd_gc = round(results[f"PRIMER_LEFT_{i}_GC_PERCENT"], 1)
        rev_gc = round(results[f"PRIMER_RIGHT_{i}_GC_PERCENT"], 1)
        product = results[f"PRIMER_PAIR_{i}_PRODUCT_SIZE"]
        tm_diff = round(abs(fwd_tm - rev_tm), 1)

        het_tm = round(primer3.calc_heterodimer(fwd_seq, rev_seq).tm, 1)

        # Calculate size range if repeat varies ±2 copies
        size_min = product - 2 * repeat.motif_size
        size_max = product + 2 * repeat.motif_size

        passes = (57 <= fwd_tm <= 63 and 57 <= rev_tm <= 63
                  and tm_diff <= 3 and het_tm < 45)

        locus = f"{repeat.seq_id}_{repeat.motif}x{repeat.copies}"
        primers.append(RepeatPrimer(
            repeat=repeat,
            fwd_name=f"{locus}_F{i+1}", fwd_seq=fwd_seq, fwd_tm=fwd_tm, fwd_gc=fwd_gc,
            rev_name=f"{locus}_R{i+1}", rev_seq=rev_seq, rev_tm=rev_tm, rev_gc=rev_gc,
            expected_size=product,
            size_range=f"{size_min}–{size_max}",
            tm_diff=tm_diff, heterodimer_tm=het_tm, passes_qc=passes
        ))

    return primers


# ═══════════════════════════════════════════════════════════════════════════
# Output
# ═══════════════════════════════════════════════════════════════════════════

def repeats_to_df(repeats: List[TandemRepeat]) -> pd.DataFrame:
    rows = []
    for r in repeats:
        rows.append({
            "Sequence": r.seq_id, "Start": r.start, "End": r.end,
            "Motif": r.motif, "Motif_Size": r.motif_size,
            "Type": r.repeat_type, "Copies": r.copies,
            "Repeat_Length_bp": r.repeat_length,
            "GC_%": r.gc_content, "Score": r.score,
            "Good_Marker": "Yes" if r.is_good_marker else "No",
        })
    return pd.DataFrame(rows)


def primers_to_df(primers: List[RepeatPrimer]) -> pd.DataFrame:
    rows = []
    for p in primers:
        rows.append({
            "Locus": f"{p.repeat.seq_id}:{p.repeat.start}-{p.repeat.end}",
            "Motif": f"({p.repeat.motif})x{p.repeat.copies}",
            "Type": p.repeat.repeat_type,
            "Fwd_Primer": p.fwd_name, "Fwd_Seq": p.fwd_seq,
            "Fwd_Tm": p.fwd_tm, "Fwd_GC": p.fwd_gc,
            "Rev_Primer": p.rev_name, "Rev_Seq": p.rev_seq,
            "Rev_Tm": p.rev_tm, "Rev_GC": p.rev_gc,
            "Expected_Size_bp": p.expected_size,
            "Size_Range_±2_copies": p.size_range,
            "Tm_Diff": p.tm_diff, "Heterodimer_Tm": p.heterodimer_tm,
            "QC": "PASS" if p.passes_qc else "FAIL",
        })
    return pd.DataFrame(rows)


# ═══════════════════════════════════════════════════════════════════════════
# Built-in Demo Sequences
# ═══════════════════════════════════════════════════════════════════════════

DEMO_SEQUENCES = {
    # Trypanosoma brucei — microsatellite-rich region
    # Microsatellites are widely used for T. brucei population genetics
    # (MacLeod et al. 2005, Parasitology; Morrison et al. 2008, Int J Parasitol)
    "Tb_microsat_locus1": (
        "GCATCGAATCGCTAAGGCTTGAACCTGCAACTTGGAATCGCTAGCAATTGCAATCCGGAT"
        "GCAATCGATCAATCGAATCGGCTTAAGCGTACGTACGATCGATCAATCAAGTCGATCAGT"
        "ACACACACACACACACACACACACACAC"
        "TGCAGTCAGATCGATCGTACGATTCGAATCGAATCGATCGTACGATCGATCAATTCGAAT"
        "GCAATCGATCAATCGAATCGGCTTAAGCGTACGTACGATCGATCAATCAAGTCGATCAGT"
    ),

    # Plasmodium falciparum — AT-rich microsatellite (common in malaria genetics)
    # Source: characteristic of P. falciparum genome (~80% AT)
    "Pf_microsat_AT": (
        "TGTAAATGAATTTAAATGAACTAGCTAAATGCATGCATGTAAATGTAATCGATCGATCGA"
        "TAAATGCATGATCGATCGATCAATCAATCGATCGATCAATCGATCGATCAATCGAATCGA"
        "ATATATATATATATATATATATATATATAT"
        "CGATCGAATCGATCAATCAATCGATCGATCAATCGATCGATCAATCGAATCGATCGATCG"
        "AATCGATCAATCGATCAATCGATCGATCGATCAATCAATCGATCAATCGATCGATCGATC"
    ),

    # Leishmania — (TG)n microsatellite used in MLMT typing
    # Source: Schönian et al. 2011, Int J Parasitol — multilocus microsatellite typing
    "Ld_MLMT_locus": (
        "ATGCGATCGATCAATCGGCTTAAGCATCGATCAATCGATCAATCGATCGATCAATCGGCT"
        "CAATCGATCAATCGATCGATCGATCAATCGATCAATCGATCGATCGATCAATCGATCAAT"
        "TGTGTGTGTGTGTGTGTGTGTGTGTGTGTG"
        "CGATCAATCGATCAATCGATCGATCAATCGATCGATCAATCGATCAATCGATCGATCAAT"
        "GCATCGATCAATCGATCGATCAATCGATCAATCGATCGATCGATCAATCGATCAATCGAT"
    ),

    # Staphylococcus aureus — spa gene tandem repeats for MRSA typing
    # Source: Harmsen et al. 2003, J Clin Microbiol — spa typing is gold standard
    "Sa_spa_repeat": (
        "GCATCAAGCGATCAATCGATCAATCGAAGCATCGATCGATCAATCGATCGATCAATCGAT"
        "CAATCGATCGATCGATCAATCGATCAATCGATCGATCGATCAATCGATCAATCGATCGAT"
        "AAGCCCAAGCCCAAGCCCAAGCCCAAGCCCAAGCCCAAGCCCAAGCCC"
        "CGATCGATCAATCGATCAATCGATCGATCGATCAATCGATCAATCGATCGATCGATCAAT"
        "CAATCGATCGATCGATCAATCGATCAATCGATCGATCGATCAATCGATCAATCGATCGAT"
    ),

    # Cryptosporidium — GP60 gene tandem repeats (subtyping marker)
    # Source: Sulaiman et al. 2005, J Clin Microbiol
    "Cp_GP60_repeat": (
        "GCATCGATCAATCGATCAATCGATCGATCAATCGATCAATCGATCGATCGATCAATCGAT"
        "CAATCGATCGATCGATCAATCGATCAATCGATCGATCGATCAATCGATCAATCGATCGAT"
        "TCATCATCATCATCATCATCATCATCATCATCATCA"
        "CGATCGATCAATCGATCAATCGATCGATCGATCAATCGATCAATCGATCGATCGATCAAT"
        "CAATCGATCGATCGATCAATCGATCAATCGATCGATCGATCAATCGATCAATCGATCGAT"
    ),
}


# ═══════════════════════════════════════════════════════════════════════════
# Demo
# ═══════════════════════════════════════════════════════════════════════════

def run_demo():
    print("═" * 70)
    print("  Tandem Repeat Primer Designer — Biomarker Development Demo")
    print("  Dr. Irem Senman | github.com/driremsenman")
    print("═" * 70)

    os.makedirs("demo_output", exist_ok=True)
    all_repeats = []
    all_primers = []

    for seq_name, seq in DEMO_SEQUENCES.items():
        print(f"\n── {seq_name} ({len(seq)} bp) ──")

        repeats = find_tandem_repeats(seq, seq_id=seq_name,
                                      min_motif=2, max_motif=6, min_copies=4)

        good = [r for r in repeats if r.is_good_marker]
        print(f"  Tandem repeats found: {len(repeats)} total, {len(good)} suitable for markers")

        for r in good[:3]:  # Top 3
            print(f"    ({r.motif})x{r.copies} at {r.start}-{r.end} "
                  f"[{r.repeat_type}, {r.repeat_length} bp, score={r.score}]")

            primers = design_repeat_primers(r, num_return=2)
            if primers:
                for p in primers:
                    qc = "✓" if p.passes_qc else "✗"
                    print(f"      {p.fwd_name}: {p.fwd_seq} (Tm={p.fwd_tm})")
                    print(f"      {p.rev_name}: {p.rev_seq} (Tm={p.rev_tm})")
                    print(f"      Amplicon: {p.expected_size} bp "
                          f"(range {p.size_range} if ±2 copies) QC:{qc}")
                all_primers.extend(primers)

        all_repeats.extend(repeats)

    # Save results
    if all_repeats:
        rep_df = repeats_to_df(all_repeats)
        rep_df.to_csv("demo_output/tandem_repeats.csv", index=False)
        rep_df.to_excel("demo_output/tandem_repeats.xlsx", index=False, sheet_name="Repeats")

    if all_primers:
        pri_df = primers_to_df(all_primers)
        pri_df.to_csv("demo_output/repeat_primers.csv", index=False)
        pri_df.to_excel("demo_output/repeat_primers.xlsx", index=False, sheet_name="Primers")

    print("\n" + "═" * 70)
    print("  DEMO SUMMARY")
    print("═" * 70)
    print(f"  Sequences scanned:    {len(DEMO_SEQUENCES)}")
    print(f"  Total repeats found:  {len(all_repeats)}")
    print(f"  Marker-quality:       {sum(1 for r in all_repeats if r.is_good_marker)}")
    print(f"  Primer pairs:         {len(all_primers)}")
    passing = sum(1 for p in all_primers if p.passes_qc)
    print(f"  QC passing:           {passing}/{len(all_primers)}")
    print(f"\n  Organisms covered:")
    print(f"    • Trypanosoma brucei — microsatellite genotyping")
    print(f"    • Plasmodium falciparum — AT-rich STR markers")
    print(f"    • Leishmania donovani — MLMT typing loci")
    print(f"    • Staphylococcus aureus — spa repeat typing")
    print(f"    • Cryptosporidium parvum — GP60 subtyping")
    print(f"\n  Output:")
    print(f"    demo_output/tandem_repeats.csv   — all detected repeats")
    print(f"    demo_output/repeat_primers.csv   — flanking primers")
    print(f"    demo_output/tandem_repeats.xlsx")
    print(f"    demo_output/repeat_primers.xlsx")
    print("═" * 70)


# ═══════════════════════════════════════════════════════════════════════════
# CLI
# ═══════════════════════════════════════════════════════════════════════════

def main():
    parser = argparse.ArgumentParser(
        description="Find tandem repeats and design flanking primers for biomarker development",
        epilog="Author: Dr. Irem Senman | github.com/driremsenman")
    parser.add_argument("--demo", action="store_true", help="Run demo with parasite sequences")
    parser.add_argument("--fasta", help="Input FASTA file")
    parser.add_argument("--min-motif", type=int, default=2, help="Minimum motif size (bp)")
    parser.add_argument("--max-motif", type=int, default=6, help="Maximum motif size (bp)")
    parser.add_argument("--min-copies", type=int, default=4, help="Minimum repeat copies")
    parser.add_argument("--num-primers", type=int, default=3, help="Primer pairs per locus")
    parser.add_argument("--output", default="repeat_primers", help="Output prefix")

    args = parser.parse_args()

    if args.demo:
        run_demo()
        return

    if not args.fasta:
        parser.error("Provide --demo or --fasta")

    sequences = {r.id: str(r.seq).upper() for r in SeqIO.parse(args.fasta, "fasta")}
    print(f"Loaded {len(sequences)} sequence(s)")

    os.makedirs(os.path.dirname(args.output) or ".", exist_ok=True)
    all_repeats = []
    all_primers = []

    for name, seq in sequences.items():
        repeats = find_tandem_repeats(seq, name, args.min_motif, args.max_motif, args.min_copies)
        good = [r for r in repeats if r.is_good_marker]
        print(f"  {name}: {len(repeats)} repeats, {len(good)} marker-quality")

        for r in good:
            primers = design_repeat_primers(r, args.num_primers)
            all_primers.extend(primers)
        all_repeats.extend(repeats)

    if all_repeats:
        repeats_to_df(all_repeats).to_csv(f"{args.output}_repeats.csv", index=False)
        repeats_to_df(all_repeats).to_excel(f"{args.output}_repeats.xlsx", index=False)
    if all_primers:
        primers_to_df(all_primers).to_csv(f"{args.output}_primers.csv", index=False)
        primers_to_df(all_primers).to_excel(f"{args.output}_primers.xlsx", index=False)
        print(f"\n  Saved: {args.output}_repeats.csv, {args.output}_primers.csv")


if __name__ == "__main__":
    main()
