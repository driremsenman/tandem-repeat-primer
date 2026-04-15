# tandem-repeat-primer

**Find tandem repeats and design flanking primers for biomarker development — no reference assembly required.**

[![Python](https://img.shields.io/badge/Python-3.8+-3776AB?logo=python)](https://python.org)
[![License: MIT](https://img.shields.io/badge/License-MIT-f5c542)](LICENSE)

Developed by **[Dr. Irem Senman](https://github.com/driremsenman)** — Freelance Bioinformatics Consultant

---

## The Problem

Microsatellites (STRs) and variable number tandem repeats (VNTRs) are among the most powerful markers for population genetics, strain typing, and species identification. But finding them and designing reliable flanking primers — especially in non-model organisms without reference genomes — requires manual work and multiple disconnected tools.

## What It Does

Scans any DNA sequence for tandem repeats, ranks them by suitability as genotyping markers, and automatically designs flanking primers with full QC validation. One command from FASTA to order-ready primers.

```
FASTA → Scan for repeats → Rank by marker quality → Design flanking primers →
CSV/Excel with primer specs + expected amplicon size ranges
```

**Key feature:** Reports the expected amplicon **size range** if the repeat varies by ±2 copies — essential for interpreting fragment analysis or gel results across populations/strains.

## Demo — Parasite & Pathogen Typing Markers

```bash
python src/tandem_repeat_primer.py --demo
```

Scans 5 organisms and designs genotyping primers for each:

| Organism | Repeat Use Case | Typing Method | Reference |
|----------|----------------|---------------|-----------|
| *Trypanosoma brucei* | Microsatellite genotyping | Population genetics of sleeping sickness | MacLeod et al. 2005, *Parasitology* |
| *Plasmodium falciparum* | AT-rich STR markers | Malaria parasite diversity | Anderson et al. 1999, *Mol Ecol* |
| *Leishmania donovani* | TG-repeat MLMT loci | Multilocus microsatellite typing | Schönian et al. 2011, *Int J Parasitol* |
| *Staphylococcus aureus* | *spa* gene repeats | MRSA strain typing (gold standard) | Harmsen et al. 2003, *J Clin Microbiol* |
| *Cryptosporidium parvum* | GP60 trinucleotide repeats | Outbreak subtyping | Sulaiman et al. 2005, *J Clin Microbiol* |

### Example Output

```
── Tb_microsat_locus1 (297 bp) ──
  Tandem repeats found: 3 total, 1 suitable for markers
    (AC)x14 at 120-148 [dinucleotide, 28 bp, score=170.0]
      Tb_microsat_locus1_ACx14_F1: GCTTAAGCGTACGTACGATCG (Tm=59.8)
      Tb_microsat_locus1_ACx14_R1: TCGTACGATCGATTCGAATCG (Tm=60.1)
      Amplicon: 186 bp (range 182–190 if ±2 copies) QC:✓
```

## Quick Start

```bash
# Install
mamba install -c conda-forge -c bioconda biopython primer3-py pandas openpyxl

# Run demo
python src/tandem_repeat_primer.py --demo

# Scan your own sequence
python src/tandem_repeat_primer.py --fasta my_genome.fa --min-copies 4

# Only look for di- and trinucleotide repeats
python src/tandem_repeat_primer.py --fasta my_genome.fa --min-motif 2 --max-motif 3
```

## Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--fasta` | — | Input FASTA (genome, contigs, or single gene) |
| `--min-motif` | 2 | Minimum motif size in bp |
| `--max-motif` | 6 | Maximum motif size in bp |
| `--min-copies` | 4 | Minimum number of consecutive copies |
| `--num-primers` | 3 | Primer pairs to design per locus |
| `--output` | repeat_primers | Output file prefix |
| `--demo` | — | Run cross-taxa demo |

## Output Files

| File | Contents |
|------|----------|
| `*_repeats.csv` | All detected tandem repeats with position, motif, copies, score |
| `*_primers.csv` | Flanking primer pairs with Tm, GC%, amplicon size, size range |
| `*_repeats.xlsx` | Excel workbook of repeats |
| `*_primers.xlsx` | Excel workbook of primers |

## Marker Quality Scoring

Repeats are ranked by a composite score:

| Factor | Points | Rationale |
|--------|--------|-----------|
| Number of copies | ×10 per copy | More copies = more polymorphism potential |
| Motif size 2–4 bp | +20 | Di/tri/tetranucleotides are the most useful markers |
| Flanking region quality | up to +10 | Good flanking = reliable primer design |

Markers labelled "Good" have: ≥4 copies, 2–6 bp motif, ≥50 bp flanking on each side.

## Use Cases

- **Parasitology**: microsatellite panels for *Trypanosoma*, *Leishmania*, *Plasmodium* population studies
- **Clinical microbiology**: VNTR/MLVA typing for bacterial outbreak investigation
- **Epidemiology**: *spa* typing for MRSA, GP60 subtyping for *Cryptosporidium*
- **Ecology/conservation**: STR marker development for wildlife population genetics
- **Forensics**: novel STR locus discovery in understudied species

## About the Author

**Dr. Irem Senman** (née Denizli) — PhD in Evolutionary Biology (University of Glasgow), Postdoc at the Wellcome Centre for Integrative Parasitology. Experienced in population genomics, microsatellite-based genotyping, and primer design for non-model organisms across protozoan parasites and mammals.

### Selected Publications

- **Denizli, I.** & Stevenson, T.J. (2025). Photoperiod-driven testicular DNA methylation in Siberian hamsters. [*J Comp Physiol A*, 211(3), 327–337](https://doi.org/10.1007/s00359-025-01733-w).
- **Denizli, I.** & Stevenson, T.J. (2026). Circadian-metabolic network reprogramming underlies photoperiodic polyphenisms. *Nature Ecology & Evolution* (in preparation).

## Contact

📧 iremsenman@gmail.com
🔗 [GitHub](https://github.com/driremsenman)

## License

[MIT](LICENSE)
